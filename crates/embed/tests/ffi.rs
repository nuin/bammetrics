//! The C exports of `crates/embed`, called as a C host calls them: NUL
//! terminated texts in, a text out freed with `bm_free`. The tests that
//! watch standard error run in a child process of this test binary.

mod common;

use std::ffi::{CStr, CString, c_char};
use std::io::Read as _;
use std::process::{Command, Stdio};

use bammetrics_embed::{
    BM_ABI_VERSION, bm_cancel, bm_chain, bm_free, bm_job_free, bm_run_tool, bm_start, bm_version,
    bm_wait,
};
use bammetrics_formats::json::Json;
use common::{data, error, fresh_dir, int, ok, parse, quoted, valid};

/// The child switch: the name of the test body the child runs.
const CHILD: &str = "BAMMETRICS_EMBED_TEST_CHILD";

fn text(value: &str) -> CString {
    CString::new(value).expect("no NUL")
}

/// The reply behind `pointer` as JSON, the pointer freed.
fn take(pointer: *mut c_char) -> Json {
    assert!(!pointer.is_null());
    // SAFETY: a reply of the library, NUL terminated, freed once below.
    let reply = unsafe { CStr::from_ptr(pointer) }
        .to_str()
        .expect("UTF-8")
        .to_owned();
    // SAFETY: the pointer came from the library and is freed once.
    unsafe { bm_free(pointer) };
    let json = parse(&reply);
    valid(&json, &reply);
    json
}

fn run_tool(name: &str, options: &str) -> Json {
    let (name, options) = (text(name), text(options));
    // SAFETY: two NUL-terminated texts that outlive the call.
    take(unsafe { bm_run_tool(name.as_ptr(), options.as_ptr()) })
}

fn version() -> Json {
    take(bm_version())
}

/// Runs the test `name` of this binary in a child process with the
/// switch set; `closed_stderr` gives the child a standard error whose
/// reading end is closed before the child writes.
fn child(name: &str, closed_stderr: bool) -> (std::process::ExitStatus, String, String) {
    let mut command = Command::new(std::env::current_exe().expect("test binary"));
    command
        .args([name, "--exact", "--nocapture", "--test-threads=1", "-q"])
        .env(CHILD, name)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    let mut process = command.spawn().expect("spawn the child");
    let mut stderr = String::new();
    if closed_stderr {
        drop(process.stderr.take());
    } else if let Some(mut pipe) = process.stderr.take() {
        pipe.read_to_string(&mut stderr).expect("read stderr");
    }
    let output = process.wait_with_output().expect("the child ends");
    let stdout = String::from_utf8(output.stdout).expect("UTF-8");
    (output.status, stdout, stderr)
}

fn in_child(name: &str) -> bool {
    std::env::var(CHILD).is_ok_and(|value| value == name)
}

#[test]
fn abi_version_is_1() {
    assert_eq!(BM_ABI_VERSION, 1);
    assert_eq!(int(&version(), "abi"), 1);
}

#[test]
fn bad_json_is_usage() {
    let (source, steps, options) = (text(&data("insert_size.bam")), text("["), text("{}"));
    // SAFETY: NUL-terminated texts that outlive the call.
    let reply = take(unsafe { bm_chain(source.as_ptr(), steps.as_ptr(), options.as_ptr()) });
    assert!(!ok(&reply));
    assert_eq!(error(&reply).0, "usage");
    assert_eq!(int(&reply, "exit_code"), 2);
    // SAFETY: a null text is refused, not read.
    let reply = take(unsafe { bm_chain(std::ptr::null(), steps.as_ptr(), options.as_ptr()) });
    assert_eq!(error(&reply).0, "usage");
    let bytes = CString::new(vec![b'"', 0xff, b'"']).expect("no NUL");
    // SAFETY: a NUL-terminated text that is not UTF-8.
    let reply = take(unsafe { bm_run_tool(bytes.as_ptr(), options.as_ptr()) });
    assert_eq!(error(&reply).0, "usage");
}

/// The reply of `bm_start` on `call`, then `bm_wait` and `bm_job_free`.
fn job(call: &str) -> Json {
    let call = text(call);
    // SAFETY: a NUL-terminated text that outlives the call.
    let job = unsafe { bm_start(call.as_ptr()) };
    assert!(!job.is_null());
    // SAFETY: the job of bm_start, freed once after the wait.
    unsafe {
        let reply = take(bm_wait(job));
        bm_job_free(job);
        reply
    }
}

#[test]
fn start_takes_every_call() {
    let dir = fresh_dir("start");
    assert!(ok(&job("{\"call\": \"version\"}")));
    assert!(ok(&job("{\"call\": \"tools\", \"args\": []}")));
    let tool = job(&format!(
        "{{\"call\": \"run_tool\", \"args\": [\"CollectInsertSizeMetrics\", \
         {{\"INPUT\": {}, \"OUTPUT\": {}}}]}}",
        quoted(&data("insert_size.bam")),
        quoted(&dir.join("is.txt").display().to_string())
    ));
    assert!(ok(&tool), "{tool:?}");
    let table = job(&format!(
        "{{\"call\": \"read_table\", \"args\": [{}]}}",
        quoted(&dir.join("is.txt").display().to_string())
    ));
    assert!(ok(&table), "{table:?}");
    for bad in [
        "{\"call\": \"nope\"}",
        "{\"call\": \"version\", \"args\": [1]}",
        "{\"call\": \"chain\", \"args\": [\"x.bam\"]}",
        "{\"call\": \"run_tool\", \"args\": [7]}",
        "{\"args\": []}",
        "[",
    ] {
        let reply = job(bad);
        assert_eq!(error(&reply).0, "usage", "{bad}: {reply:?}");
        assert_eq!(int(&reply, "exit_code"), 2);
    }
    // SAFETY: null jobs are refused, not read.
    unsafe {
        assert_eq!(bm_cancel(std::ptr::null_mut()), -1);
        assert_eq!(error(&take(bm_wait(std::ptr::null_mut()))).0, "usage");
        bm_job_free(std::ptr::null_mut());
    }
    let _ = std::fs::remove_dir_all(&dir);
}

const HOST: &str = "a_host_panic_prints";

/// The library's hook stays installed after a call: a panic on a host
/// thread, while a job runs and after it, reaches the hook the host had.
#[test]
fn a_host_panic_prints() {
    if in_child(HOST) {
        let call = text("{\"call\": \"version\"}");
        // SAFETY: a NUL-terminated text that outlives the call; the job is
        // freed once after its wait.
        let job = unsafe { bm_start(call.as_ptr()) };
        let _ = std::thread::spawn(|| panic!("a panic of the host during a job")).join();
        // SAFETY: as above.
        unsafe {
            println!("reply {}", take(bm_wait(job)).render_line());
            bm_job_free(job);
        }
        let _ = std::thread::spawn(|| panic!("a panic of the host after a call")).join();
        return;
    }
    let (status, stdout, stderr) = child(HOST, false);
    assert!(status.success(), "{stdout}\n{stderr}");
    assert!(
        stderr.contains("a panic of the host after a call"),
        "{stderr}"
    );
}

const PANIC: &str = "panic_is_internal";

#[test]
fn panic_is_internal() {
    if in_child(PANIC) {
        let reply = run_tool("__panic", "{}");
        println!("first {}", reply.render_line());
        let again = version();
        println!("second {}", again.render_line());
        return;
    }
    let (status, stdout, stderr) = child(PANIC, false);
    assert!(status.success(), "{stdout}\n{stderr}");
    assert_eq!(stderr, "", "the panic printed on standard error");
    let line = |tag: &str| {
        let line = stdout
            .lines()
            .find_map(|l| l.strip_prefix(tag))
            .unwrap_or_else(|| panic!("no {tag} line in {stdout}"));
        parse(line)
    };
    let first = line("first ");
    assert!(!ok(&first));
    assert_eq!(int(&first, "exit_code"), 1);
    let (kind, message) = error(&first);
    assert_eq!(kind, "internal");
    assert!(message.contains("a test panic from __panic"), "{message}");
    assert!(ok(&line("second ")));
}

const WORKER: &str = "panic_on_a_worker";

/// A panic on a step thread with the call's sink lands in the call's
/// `log`; a panic on a thread with no sink goes to the hook the process
/// had (Rust's default prints it on standard error), as a host thread's
/// panic does with no library.
#[test]
fn panic_on_a_worker() {
    if in_child(WORKER) {
        let reply = run_tool("__panic_worker", "{}");
        println!("reply {}", reply.render_line());
        return;
    }
    let (status, stdout, stderr) = child(WORKER, false);
    assert!(status.success(), "{stdout}\n{stderr}");
    assert!(
        stderr.contains("a test panic on a thread with no sink"),
        "the panic with no sink did not reach the host's hook: {stderr}"
    );
    assert!(
        !stderr.contains("with the sink"),
        "a panic with the sink printed on standard error: {stderr}"
    );
    let reply = parse(
        stdout
            .lines()
            .find_map(|l| l.strip_prefix("reply "))
            .unwrap_or_else(|| panic!("no reply in {stdout}")),
    );
    assert!(ok(&reply), "{reply:?}");
    let log: Vec<&str> = reply
        .get("log")
        .and_then(Json::as_array)
        .expect("log")
        .iter()
        .filter_map(Json::as_str)
        .collect();
    assert_eq!(log.len(), 1, "{log:?}");
    assert!(
        log[0].starts_with("bammetrics: a step panicked: a test panic on a thread with the sink"),
        "{log:?}"
    );
}

const CLOSED: &str = "closed_stderr";

#[test]
fn closed_stderr() {
    if in_child(CLOSED) {
        let dir = fresh_dir("closed");
        let out = |name: &str| quoted(&dir.join(name).display().to_string());
        let reply = run_tool(
            "CollectInsertSizeMetrics",
            &format!(
                "{{\"INPUT\": {}, \"OUTPUT\": {}, \"HISTOGRAM_FILE\": {}}}",
                quoted(&data("insert_size.bam")),
                out("is.txt"),
                out("is.pdf")
            ),
        );
        println!("reply {}", reply.render_line());
        let _ = std::fs::remove_dir_all(&dir);
        return;
    }
    let (status, stdout, _) = child(CLOSED, true);
    assert!(status.success(), "{status:?}: {stdout}");
    let reply = parse(
        stdout
            .lines()
            .find_map(|l| l.strip_prefix("reply "))
            .unwrap_or_else(|| panic!("no reply in {stdout}")),
    );
    assert!(ok(&reply), "{reply:?}");
    let log = reply.get("log").and_then(Json::as_array).expect("log");
    assert!(!log.is_empty(), "{reply:?}");
}

#[test]
fn thread_reused_after_cancel() {
    let dir = fresh_dir("reused");
    let prefix = dir.join("cancelled").display().to_string();
    let call = format!(
        "{{\"call\": \"chain\", \"args\": [{}, [\"mark_duplicates\", \"insert_size\", \
         {{\"verb\": \"write\", \"options\": {{\"output\": {}}}}}], {{\"output\": {}}}]}}",
        quoted(&data("markdup.bam")),
        quoted(&dir.join("cancelled.bam").display().to_string()),
        quoted(&prefix)
    );
    let call = text(&call);
    // SAFETY: a NUL-terminated text that outlives the call.
    let job = unsafe { bm_start(call.as_ptr()) };
    assert!(!job.is_null());
    // SAFETY: the job of bm_start, not yet waited on.
    assert_eq!(unsafe { bm_cancel(job) }, 0);
    // SAFETY: the job of bm_start, freed once after the wait.
    let reply = unsafe {
        let reply = take(bm_wait(job));
        bm_job_free(job);
        reply
    };
    assert_eq!(int(&reply, "exit_code"), 130, "{reply:?}");
    assert_eq!(error(&reply).0, "cancelled");
    let left: Vec<_> = std::fs::read_dir(&dir).expect("dir").collect();
    assert!(left.is_empty(), "{left:?}");

    let (source, steps) = (text(&data("insert_size.bam")), text("[\"insert_size\"]"));
    let options = text(&format!(
        "{{\"output\": {}}}",
        quoted(&dir.join("after").display().to_string())
    ));
    // SAFETY: NUL-terminated texts that outlive the call.
    let reply = take(unsafe { bm_chain(source.as_ptr(), steps.as_ptr(), options.as_ptr()) });
    assert!(ok(&reply), "{reply:?}");
    assert_eq!(int(&reply, "exit_code"), 0);
    let _ = std::fs::remove_dir_all(&dir);
}

/// A chain with the prefix `s` cancelled again and again while a chain
/// with the prefix `s.x` runs: every `s.x` file stays.
#[test]
fn a_cancel_leaves_a_concurrent_longer_prefix_alone() {
    let dir = fresh_dir("prefixes");
    let longer = dir.join("s.x");
    let theirs = {
        let longer = longer.display().to_string();
        std::thread::spawn(move || {
            let (source, steps) = (text(&data("insert_size.bam")), text("[\"insert_size\"]"));
            (0..5)
                .map(|_| {
                    let options = text(&format!("{{\"output\": {}}}", quoted(&longer)));
                    // SAFETY: NUL-terminated texts that outlive the call.
                    take(unsafe { bm_chain(source.as_ptr(), steps.as_ptr(), options.as_ptr()) })
                })
                .all(|reply| ok(&reply))
        })
    };
    let call = text(&format!(
        "{{\"call\": \"chain\", \"args\": [{}, [\"mark_duplicates\", \"insert_size\"], \
         {{\"output\": {}}}]}}",
        quoted(&data("markdup.bam")),
        quoted(&dir.join("s").display().to_string())
    ));
    while !theirs.is_finished() {
        // SAFETY: a NUL-terminated text that outlives the call.
        let job = unsafe { bm_start(call.as_ptr()) };
        // SAFETY: the job of bm_start, cancelled, waited on, freed once.
        let reply = unsafe {
            bm_cancel(job);
            let reply = take(bm_wait(job));
            bm_job_free(job);
            reply
        };
        let code = int(&reply, "exit_code");
        assert!(code == 130 || code == 0, "{reply:?}");
    }
    assert!(
        theirs.join().expect("the s.x thread"),
        "an s.x chain failed"
    );
    assert!(
        dir.join("s.x.insert_size_metrics").is_file(),
        "s.x.insert_size_metrics is gone"
    );
    let _ = std::fs::remove_dir_all(&dir);
}
