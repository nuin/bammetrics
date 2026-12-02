//! What the tests of `crates/embed` share: the repository root, a fresh
//! directory, the reply as JSON, the `embed-1` schema and its validator.

#![allow(dead_code)]

use std::fs;
use std::path::{Path, PathBuf};

use bammetrics_formats::json::Json;

#[path = "../../../formats/tests/validator/mod.rs"]
mod validator;

pub fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("repository root")
}

/// `tests/data/NAME` as an absolute path.
pub fn data(name: &str) -> String {
    root().join("tests/data").join(name).display().to_string()
}

/// An empty directory of its own for one test.
pub fn fresh_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("bammetrics-embed-{}-{name}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch dir");
    dir
}

pub fn parse(reply: &str) -> Json {
    Json::parse(reply).unwrap_or_else(|e| panic!("the reply is no JSON ({e}): {reply}"))
}

pub fn int(reply: &Json, key: &str) -> i64 {
    match reply.get(key) {
        Some(Json::Number(text)) => text.parse().expect("an integer"),
        other => panic!("{key}: {other:?}"),
    }
}

pub fn ok(reply: &Json) -> bool {
    reply.get("ok") == Some(&Json::Bool(true))
}

/// `error.kind` and `error.message`, or empty texts for no error.
pub fn error(reply: &Json) -> (String, String) {
    match reply.get("error") {
        Some(Json::Object(_)) => {
            let error = reply.get("error").expect("error");
            let text = |key| {
                error
                    .get(key)
                    .and_then(Json::as_str)
                    .unwrap_or_default()
                    .to_owned()
            };
            (text("kind"), text("message"))
        }
        _ => (String::new(), String::new()),
    }
}

/// `docs/schema/embed-1.json`.
pub fn schema() -> Json {
    let text = fs::read_to_string(root().join("docs/schema/embed-1.json")).expect("the schema");
    Json::parse(&text).expect("the schema is JSON")
}

/// Panics with the first way `reply` breaks `embed-1`.
pub fn valid(reply: &Json, what: &str) {
    let schema = schema();
    validator::validate(&schema, reply, &schema, "$").unwrap_or_else(|e| panic!("{what}: {e}"));
}

/// A JSON text for a string.
pub fn quoted(text: &str) -> String {
    Json::text(text).render_line()
}

/// A coordinate-sorted SAM text of `reads` unpaired reads on `chr1` of
/// `tests/data/ref_100k.fa`, one read group, written under `dir`: an input
/// whose read takes long enough for a cancel to land in it.
pub fn big_sam(dir: &Path, reads: usize) -> PathBuf {
    use std::fmt::Write as _;
    use std::io::Write as _;
    let path = dir.join("big.sam");
    let mut file = std::io::BufWriter::new(fs::File::create(&path).expect("create the SAM"));
    file.write_all(
        b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n\
          @RG\tID:rg1\tSM:s1\tLB:lib1\tPU:fc1.1\n",
    )
    .expect("write the header");
    let quality = "I".repeat(50);
    let mut line = String::new();
    for i in 0..reads {
        let position = 1 + i * 49_950 / reads;
        let bases: String = (0..50).map(|b| b"ACGT"[(i + b) % 4] as char).collect();
        line.clear();
        writeln!(
            line,
            "r{i}\t0\tchr1\t{position}\t60\t50M\t*\t0\t0\t{bases}\t{quality}\tRG:Z:rg1"
        )
        .expect("format a line");
        file.write_all(line.as_bytes()).expect("write a line");
    }
    file.flush().expect("flush the SAM");
    path
}

/// The names in `dir`, sorted; empty for a directory that is not there.
pub fn listing(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = fs::read_dir(dir)
        .map(|entries| {
            entries
                .filter_map(Result::ok)
                .map(|e| e.file_name().to_string_lossy().into_owned())
                .collect()
        })
        .unwrap_or_default();
    names.sort();
    names
}

/// A NUL-terminated copy of `value`.
pub fn c_text(value: &str) -> std::ffi::CString {
    std::ffi::CString::new(value).expect("no NUL")
}

/// Starts the job `call_json` describes.
pub fn start_job(call_json: &str) -> *mut bammetrics_embed::bm_job {
    let call = c_text(call_json);
    // SAFETY: a NUL-terminated text that outlives the call.
    let job = unsafe { bammetrics_embed::bm_start(call.as_ptr()) };
    assert!(!job.is_null());
    job
}

/// Waits for `job`, frees it and returns its reply as JSON, checked
/// against `embed-1`.
pub fn finish_job(job: *mut bammetrics_embed::bm_job) -> Json {
    let reply = wait_job(job);
    // SAFETY: a job of bm_start, freed once, with no call on it running.
    unsafe { bammetrics_embed::bm_job_free(job) };
    reply
}

/// Waits for `job` and returns its reply as JSON, checked against
/// `embed-1`; the job stays valid.
pub fn wait_job(job: *mut bammetrics_embed::bm_job) -> Json {
    // SAFETY: a job of bm_start, not yet freed.
    let pointer = unsafe { bammetrics_embed::bm_wait(job) };
    assert!(!pointer.is_null());
    // SAFETY: a reply of the library, NUL terminated, freed once below.
    let reply = unsafe { std::ffi::CStr::from_ptr(pointer) }
        .to_str()
        .expect("UTF-8")
        .to_owned();
    // SAFETY: the pointer came from the library and is freed once.
    unsafe { bammetrics_embed::bm_free(pointer) };
    let json = parse(&reply);
    valid(&json, &reply);
    json
}

/// Sets the flag of `job`.
pub fn cancel_job(job: *mut bammetrics_embed::bm_job) {
    // SAFETY: a job of bm_start, not yet freed.
    assert_eq!(unsafe { bammetrics_embed::bm_cancel(job) }, 0);
}

/// Calls `done` every millisecond until it returns true, at most `seconds`.
pub fn wait_until(seconds: u64, what: &str, mut done: impl FnMut() -> bool) {
    let end = std::time::Instant::now() + std::time::Duration::from_secs(seconds);
    while !done() {
        assert!(std::time::Instant::now() < end, "timed out: {what}");
        std::thread::sleep(std::time::Duration::from_millis(1));
    }
}
