//! A cancel through the C exports: it stops the read, leaves no file
//! behind, and does nothing to a call that already finished (ER1).

mod common;

use std::sync::Arc;
use std::time::{Duration, Instant};

use bammetrics_embed::api::{Call, Job};
use bammetrics_embed::reply::Kind;

use common::{
    big_sam, cancel_job, data, error, finish_job, fresh_dir, int, listing, ok, quoted, root,
    start_job, wait_job, wait_until,
};

/// Reads of the big SAM: about 7 s of `CollectWgsMetrics` and 0.5 s of
/// `qc` in a release build, so a cancel 100 ms (30 ms for `qc`) after the
/// start lands in the read.
const READS: usize = 600_000;

/// Review Focus 1: a cancel after the first file of the second segment of
/// `mark-duplicates + quality-yield + write` appeared; the directory
/// reads as before the call.
#[test]
fn a_cancelled_chain_leaves_the_directory_as_it_was() {
    let dir = fresh_dir("cancel-chain");
    let input = fresh_dir("cancel-chain-input");
    let sam = big_sam(&input, READS);
    std::fs::write(dir.join("keep.txt"), "mine").expect("a file of the host");
    let before = listing(&dir);
    let prefix = dir.join("s").display().to_string();
    let job = start_job(&format!(
        "{{\"call\": \"chain\", \"args\": [{}, [\"mark-duplicates\", \"quality-yield\", \
         {{\"verb\": \"write\", \"options\": {{\"output\": {}, \"index\": true}}}}], \
         {{\"output\": {}}}]}}",
        quoted(&sam.display().to_string()),
        quoted(&dir.join("s.marked.bam").display().to_string()),
        quoted(&prefix)
    ));
    wait_until(60, "the chain writes its first file", || {
        listing(&dir).len() > before.len()
    });
    cancel_job(job);
    let reply = finish_job(job);
    assert!(!ok(&reply), "{reply:?}");
    assert_eq!(int(&reply, "exit_code"), 130, "{reply:?}");
    assert_eq!(error(&reply).0, "cancelled");
    assert_eq!(listing(&dir), before, "the directory after the cancel");
    assert!(
        !listing(&dir).iter().any(|name| name.contains(".tmp")),
        "a temporary file is left"
    );
    let _ = std::fs::remove_dir_all(&dir);
    let _ = std::fs::remove_dir_all(&input);
}

/// A cancel during the read of a tool that writes at the end.
#[test]
fn a_cancelled_tool_writes_no_file() {
    let dir = fresh_dir("cancel-tool");
    let input = fresh_dir("cancel-tool-input");
    let sam = big_sam(&input, READS);
    let out = dir.join("wgs.txt");
    let job = start_job(&format!(
        "{{\"call\": \"run_tool\", \"args\": [\"CollectWgsMetrics\", {{\"I\": {}, \"O\": {}, \
         \"R\": {}}}]}}",
        quoted(&sam.display().to_string()),
        quoted(&out.display().to_string()),
        quoted(&root().join("tests/data/ref_100k.fa").display().to_string())
    ));
    std::thread::sleep(std::time::Duration::from_millis(100));
    cancel_job(job);
    let reply = finish_job(job);
    assert_eq!(int(&reply, "exit_code"), 130, "{reply:?}");
    assert_eq!(error(&reply).0, "cancelled");
    assert_eq!(listing(&dir), Vec::<String>::new());
    let _ = std::fs::remove_dir_all(&dir);
    let _ = std::fs::remove_dir_all(&input);
}

/// A host thread blocks in `bm_wait` while another thread cancels: the
/// waiter gets exit 130, a second wait the same reply, and the job is
/// freed after both.
#[test]
fn a_cancel_from_one_thread_stops_a_wait_on_another() {
    let dir = fresh_dir("cancel-waiting");
    let input = fresh_dir("cancel-waiting-input");
    let sam = big_sam(&input, READS);
    let out = dir.join("wgs.txt");
    let job = start_job(&format!(
        "{{\"call\": \"run_tool\", \"args\": [\"CollectWgsMetrics\", {{\"I\": {}, \"O\": {}, \
         \"R\": {}}}]}}",
        quoted(&sam.display().to_string()),
        quoted(&out.display().to_string()),
        quoted(&root().join("tests/data/ref_100k.fa").display().to_string())
    ));
    let address = job as usize;
    let waiter = std::thread::spawn(move || wait_job(address as *mut bammetrics_embed::bm_job));
    std::thread::sleep(std::time::Duration::from_millis(100));
    assert!(!waiter.is_finished(), "the call ended before the cancel");
    cancel_job(job);
    let reply = waiter.join().expect("the waiting thread");
    assert_eq!(int(&reply, "exit_code"), 130, "{reply:?}");
    assert_eq!(error(&reply).0, "cancelled");
    assert_eq!(finish_job(job), reply, "a second wait");
    assert_eq!(listing(&dir), Vec::<String>::new());
    let _ = std::fs::remove_dir_all(&dir);
    let _ = std::fs::remove_dir_all(&input);
}

/// A cancel during the one read of `qc`: no metrics file, no manifest.
#[test]
fn a_cancelled_qc_writes_no_file() {
    let dir = fresh_dir("cancel-qc");
    let input = fresh_dir("cancel-qc-input");
    let sam = big_sam(&input, READS);
    let prefix = dir.join("s").display().to_string();
    let job = start_job(&format!(
        "{{\"call\": \"qc\", \"args\": [[{}, \"-o\", {}]]}}",
        quoted(&sam.display().to_string()),
        quoted(&prefix)
    ));
    std::thread::sleep(std::time::Duration::from_millis(30));
    cancel_job(job);
    let reply = finish_job(job);
    assert_eq!(int(&reply, "exit_code"), 130, "{reply:?}");
    assert_eq!(error(&reply).0, "cancelled");
    assert_eq!(listing(&dir), Vec::<String>::new());
    let _ = std::fs::remove_dir_all(&dir);
    let _ = std::fs::remove_dir_all(&input);
}

/// ER1: a cancel during the own read of `CollectWgsMetrics` (the `wgs`
/// preset), after the shared pass wrote its metrics files: exit 130, kind
/// `cancelled`, and no file of the run left, the pass's files included.
#[test]
fn a_qc_cancelled_in_its_own_read_writes_no_file() {
    let dir = fresh_dir("cancel-qc-own-read");
    let input = fresh_dir("cancel-qc-own-read-input");
    let sam = paired_sam(&input, READS);
    let prefix = dir.join("s").display().to_string();
    let job = start_job(&format!(
        "{{\"call\": \"qc\", \"args\": [[{}, \"-o\", {}, \"--preset\", \"wgs\", \"-R\", {}]]}}",
        quoted(&sam.display().to_string()),
        quoted(&prefix),
        quoted(&root().join("tests/data/ref_100k.fa").display().to_string())
    ));
    wait_until(60, "a metrics file of the shared pass", || {
        listing(&dir).iter().any(|name| name.ends_with("_metrics"))
    });
    cancel_job(job);
    let reply = finish_job(job);
    assert_eq!(int(&reply, "exit_code"), 130, "{reply:?}");
    assert_eq!(error(&reply).0, "cancelled");
    assert_eq!(listing(&dir), Vec::<String>::new());
    let _ = std::fs::remove_dir_all(&dir);
    let _ = std::fs::remove_dir_all(&input);
}

/// A coordinate-sorted SAM of `reads / 2` proper pairs of 50 bases on
/// chr1 of `ref_100k.fa`. `CollectWgsMetrics` drops unpaired reads, so its
/// own read of `big_sam` ends at once; on this file it takes seconds.
fn paired_sam(dir: &std::path::Path, reads: usize) -> std::path::PathBuf {
    use std::fmt::Write as _;
    let pairs = reads / 2;
    let quality = "I".repeat(50);
    let bases: String = (0..50).map(|b| b"ACGT"[b % 4] as char).collect();
    let mut records: Vec<(usize, String)> = Vec::with_capacity(reads);
    for i in 0..pairs {
        let first = 1 + i * 49_000 / pairs;
        let second = first + 200;
        let mut line = String::new();
        writeln!(
            line,
            "p{i}\t99\tchr1\t{first}\t60\t50M\t=\t{second}\t250\t{bases}\t{quality}\tRG:Z:rg1"
        )
        .expect("format a line");
        records.push((first, line));
        let mut line = String::new();
        writeln!(
            line,
            "p{i}\t147\tchr1\t{second}\t60\t50M\t=\t{first}\t-250\t{bases}\t{quality}\tRG:Z:rg1"
        )
        .expect("format a line");
        records.push((second, line));
    }
    records.sort_by_key(|(position, _)| *position);
    let mut text = String::from(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n\
         @RG\tID:rg1\tSM:s1\tLB:lib1\tPU:fc1.1\n",
    );
    for (_, line) in records {
        text.push_str(&line);
    }
    let path = dir.join("paired.sam");
    std::fs::write(&path, text).expect("write the SAM");
    path
}

/// ER1: a flag set after the call returned `Ok` changes nothing. The job
/// is cancelled once its file is there and the call has had time to end;
/// `bm_wait` then reports exit 0 and the files stay.
#[test]
fn a_late_cancel_keeps_the_files() {
    let dir = fresh_dir("cancel-late");
    let prefix = dir.join("s").display().to_string();
    let job = start_job(&format!(
        "{{\"call\": \"chain\", \"args\": [{}, [\"quality-yield\"], {{\"output\": {}}}]}}",
        quoted(&data("insert_size.bam")),
        quoted(&prefix)
    ));
    wait_until(60, "the metrics file", || {
        dir.join("s.quality_yield_metrics").is_file()
    });
    std::thread::sleep(std::time::Duration::from_millis(300));
    cancel_job(job);
    let reply = finish_job(job);
    assert!(ok(&reply), "{reply:?}");
    assert_eq!(int(&reply, "exit_code"), 0);
    assert!(dir.join("s.quality_yield_metrics").is_file());
    let _ = std::fs::remove_dir_all(&dir);
}

/// The fixture chain of the bindings' cancel check on `sam`:
/// `mark-duplicates` then `quality-yield`, under the prefix `dir/s`.
fn cancel_chain(sam: &std::path::Path, dir: &std::path::Path) -> Call {
    Call::Chain {
        source: sam.display().to_string(),
        steps: "[\"mark-duplicates\", \"quality-yield\"]".to_owned(),
        options: format!(
            "{{\"output\": {}}}",
            quoted(&dir.join("s").display().to_string())
        ),
    }
}

/// The Rust job: one thread blocks in `wait`, another cancels; both see
/// exit 130 and the job is dropped after both are done.
#[test]
fn cancel_from_a_second_thread_while_one_waits() {
    let dir = fresh_dir("api-cancel-waiting");
    let input = fresh_dir("api-cancel-waiting-input");
    let sam = big_sam(&input, READS);
    let job = Arc::new(Job::start(cancel_chain(&sam, &dir)));
    let waiting = Arc::clone(&job);
    let waiter = std::thread::spawn(move || waiting.wait());
    std::thread::sleep(Duration::from_millis(100));
    assert!(!waiter.is_finished(), "the call ended before the cancel");
    let cancelling = Arc::clone(&job);
    std::thread::spawn(move || cancelling.cancel())
        .join()
        .expect("the cancelling thread");
    let reply = waiter.join().expect("the waiting thread");
    assert_eq!(reply.exit_code, 130, "{}", reply.to_json());
    assert_eq!(reply.error.as_ref().map(|e| e.kind), Some(Kind::Cancelled));
    assert_eq!(job.wait(), reply, "a second wait");
    assert_eq!(Arc::strong_count(&job), 1);
    drop(job);
    assert_eq!(listing(&dir), Vec::<String>::new());
    let _ = std::fs::remove_dir_all(&dir);
    let _ = std::fs::remove_dir_all(&input);
}

/// Dropping a running job cancels it and joins its thread: no file is
/// there after the drop, and none appears later.
#[test]
fn dropping_a_running_job_leaves_no_thread_and_no_file() {
    let dir = fresh_dir("api-cancel-drop");
    let input = fresh_dir("api-cancel-drop-input");
    let sam = big_sam(&input, READS);
    let job = Job::start(cancel_chain(&sam, &dir));
    std::thread::sleep(Duration::from_millis(100));
    assert!(!job.is_finished(), "the call ended before the drop");
    let started = Instant::now();
    drop(job);
    assert!(
        started.elapsed() < Duration::from_secs(5),
        "the drop waited for the whole read"
    );
    assert_eq!(listing(&dir), Vec::<String>::new());
    std::thread::sleep(Duration::from_millis(500));
    assert_eq!(listing(&dir), Vec::<String>::new(), "a file after the drop");
    let _ = std::fs::remove_dir_all(&dir);
    let _ = std::fs::remove_dir_all(&input);
}

/// `release` of a running job returns at once and hands the drop to a
/// thread of its own; that thread joins the cancelled call, which leaves
/// no file. `release` of a finished job drops it in place.
#[test]
fn releasing_a_running_job_hands_the_drop_to_a_thread() {
    let dir = fresh_dir("api-cancel-release");
    let input = fresh_dir("api-cancel-release-input");
    let sam = big_sam(&input, READS);
    let job = Job::start(cancel_chain(&sam, &dir));
    std::thread::sleep(Duration::from_millis(100));
    assert!(!job.is_finished(), "the call ended before the release");
    let started = Instant::now();
    let dropping = job.release().expect("a running job drops on a thread");
    assert!(
        started.elapsed() < Duration::from_millis(50),
        "release blocked for {:?}",
        started.elapsed()
    );
    dropping.join().expect("the dropping thread");
    assert_eq!(listing(&dir), Vec::<String>::new());

    let done = Job::start(Call::Version);
    assert!(done.wait().ok());
    assert!(done.release().is_none(), "a finished job drops in place");
    let _ = std::fs::remove_dir_all(&dir);
    let _ = std::fs::remove_dir_all(&input);
}

/// A cancel after the call finished keeps the finished reply and its
/// files.
#[test]
fn a_cancel_after_the_call_finished_keeps_the_reply() {
    let dir = fresh_dir("api-cancel-after");
    let job = Job::start(Call::Chain {
        source: data("insert_size.bam"),
        steps: "[\"quality-yield\"]".to_owned(),
        options: format!(
            "{{\"output\": {}}}",
            quoted(&dir.join("s").display().to_string())
        ),
    });
    let reply = job.wait();
    assert!(reply.ok(), "{}", reply.to_json());
    job.cancel();
    assert_eq!(job.wait(), reply);
    assert!(job.wait().ok());
    drop(job);
    assert_eq!(listing(&dir), ["s.quality_yield_metrics"]);
    let _ = std::fs::remove_dir_all(&dir);
}

/// ER1, M2: a metrics file plans no `.bai` beside it, so a cancelled
/// chain with the prefix `s` leaves the `s.bai` another writer made.
#[test]
fn a_metrics_path_plans_no_bai() {
    let dir = fresh_dir("api-cancel-bai");
    let input = fresh_dir("api-cancel-bai-input");
    let sam = big_sam(&input, READS);
    let job = Job::start(Call::Chain {
        source: sam.display().to_string(),
        steps: "[\"quality-yield\", \"insert-size\"]".to_owned(),
        options: format!(
            "{{\"output\": {}}}",
            quoted(&dir.join("s").display().to_string())
        ),
    });
    std::thread::sleep(Duration::from_millis(100));
    std::fs::write(dir.join("s.bai"), "another writer's index").expect("write s.bai");
    job.cancel();
    let reply = job.wait();
    assert_eq!(reply.exit_code, 130, "{}", reply.to_json());
    assert_eq!(listing(&dir), ["s.bai"]);
    let _ = std::fs::remove_dir_all(&dir);
    let _ = std::fs::remove_dir_all(&input);
}

/// M4: a chain whose tap failed (exit 1, kind input) keeps that reply
/// and its files when the cancel comes after it returned.
#[test]
fn a_late_cancel_does_not_relabel_a_step_failure() {
    let dir = fresh_dir("api-cancel-failure");
    let job = Job::start(Call::Chain {
        source: data("duplicate_marking.bam"),
        steps: "[\"insert-size\", {\"verb\": \"quality-yield\", \"options\": \
                {\"assume_sorted\": false}}]"
            .to_owned(),
        options: format!(
            "{{\"output\": {}}}",
            quoted(&dir.join("s").display().to_string())
        ),
    });
    let reply = job.wait();
    assert_eq!(reply.exit_code, 1, "{}", reply.to_json());
    assert_eq!(reply.error.as_ref().map(|e| e.kind), Some(Kind::Input));
    assert_eq!(reply.files.len(), 1, "{}", reply.to_json());
    job.cancel();
    assert_eq!(job.wait(), reply);
    assert_eq!(listing(&dir), ["s.insert_size_metrics"]);
    let _ = std::fs::remove_dir_all(&dir);
}

/// M4: a call that fails on its own while its flag is set keeps its kind:
/// only a reply built from the cancel is relabelled.
#[test]
fn a_cancel_does_not_relabel_a_failure_of_its_own() {
    let dir = fresh_dir("api-cancel-own-failure");
    let job = Job::start(Call::RunTool {
        tool: "CollectInsertSizeMetrics".to_owned(),
        args: format!(
            "{{\"I\": \"/no/such.bam\", \"O\": {}}}",
            quoted(&dir.join("is.txt").display().to_string())
        ),
    });
    job.cancel();
    let reply = job.wait();
    assert_eq!(reply.exit_code, 1, "{}", reply.to_json());
    assert_eq!(reply.error.as_ref().map(|e| e.kind), Some(Kind::Input));
    let _ = std::fs::remove_dir_all(&dir);
}
