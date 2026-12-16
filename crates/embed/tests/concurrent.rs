//! Eight chains at once through `bm_chain`, with a ninth job cancelled
//! while they run: the eight equal their solo runs, the ninth leaves no
//! file, no temporary file is left anywhere.

mod common;

#[path = "../../cli/tests/common/golden_cases.rs"]
mod golden_cases;

use std::ffi::CStr;
use std::sync::{Arc, Barrier};

use bammetrics_embed::{bm_chain, bm_free};
use common::{
    big_sam, cancel_job, data, error, finish_job, fresh_dir, int, listing, ok, parse, quoted,
    start_job, valid, wait_until,
};

const STEPS: &str = "[\"insert-size\", \"quality-yield\", \"alignment-summary\"]";

/// `bm_chain` on `tests/data/insert_size.bam` with the three taps into
/// `prefix`; the reply as JSON.
fn chain(prefix: &str) -> bammetrics_formats::json::Json {
    let (source, steps) = (
        common::c_text(&data("insert_size.bam")),
        common::c_text(STEPS),
    );
    let options = common::c_text(&format!("{{\"output\": {}}}", quoted(prefix)));
    // SAFETY: NUL-terminated texts that outlive the call.
    let pointer = unsafe { bm_chain(source.as_ptr(), steps.as_ptr(), options.as_ptr()) };
    // SAFETY: a reply of the library, NUL terminated, freed once below.
    let text = unsafe { CStr::from_ptr(pointer) }
        .to_str()
        .expect("UTF-8")
        .to_owned();
    // SAFETY: the pointer came from the library and is freed once.
    unsafe { bm_free(pointer) };
    let reply = parse(&text);
    valid(&reply, &text);
    reply
}

/// The files of prefix `s` in `dir` as `(name, normalized text)`.
fn files_of(dir: &std::path::Path, prefix: &str) -> Vec<(String, String)> {
    let out = dir.to_str().expect("utf-8 dir");
    listing(dir)
        .into_iter()
        .filter(|name| name.starts_with(&format!("{prefix}.")))
        .map(|name| {
            let bytes = std::fs::read(dir.join(&name)).expect("read a file");
            let text = golden_cases::normalize(&String::from_utf8_lossy(&bytes), out);
            (name, text)
        })
        .collect()
}

#[test]
fn eight_concurrent_chains_equal_their_solo_runs_beside_a_cancelled_job() {
    let shared = fresh_dir("concurrent");
    let input = fresh_dir("concurrent-input");
    let sam = big_sam(&input, 300_000);

    // The ninth job: mark-duplicates, a tap and a write on a big input.
    let ninth = start_job(&format!(
        "{{\"call\": \"chain\", \"args\": [{}, [\"mark-duplicates\", \"quality-yield\", \
         {{\"verb\": \"write\", \"options\": {{\"output\": {}}}}}], {{\"output\": {}}}]}}",
        quoted(&sam.display().to_string()),
        quoted(&shared.join("ninth.bam").display().to_string()),
        quoted(&shared.join("ninth").display().to_string())
    ));
    // The eight start together once the ninth has written its first file.
    let barrier = Arc::new(Barrier::new(9));
    let threads: Vec<_> = (0..8)
        .map(|k| {
            let barrier = barrier.clone();
            let prefix = shared.join(format!("s{k}")).display().to_string();
            std::thread::spawn(move || {
                barrier.wait();
                chain(&prefix)
            })
        })
        .collect();
    wait_until(60, "the ninth job writes its first file", || {
        listing(&shared).iter().any(|n| n.contains("ninth"))
    });
    barrier.wait();
    cancel_job(ninth);
    for thread in threads {
        let reply = thread.join().expect("a chain thread");
        assert!(ok(&reply), "{reply:?}");
        assert_eq!(int(&reply, "exit_code"), 0);
    }
    let reply = finish_job(ninth);
    assert_eq!(int(&reply, "exit_code"), 130, "{reply:?}");
    assert_eq!(error(&reply).0, "cancelled");

    let names = listing(&shared);
    assert!(
        !names.iter().any(|n| n.contains("ninth")),
        "the cancelled prefix left {names:?}"
    );
    assert!(
        !names.iter().any(|n| n.contains(".tmp")),
        "a temporary file is left: {names:?}"
    );
    for k in 0..8 {
        let solo = fresh_dir(&format!("concurrent-solo-{k}"));
        let prefix = format!("s{k}");
        let reply = chain(&solo.join(&prefix).display().to_string());
        assert!(ok(&reply), "{reply:?}");
        let (theirs, mine) = (files_of(&shared, &prefix), files_of(&solo, &prefix));
        assert_eq!(theirs.len(), 3, "{prefix}: {theirs:?}");
        assert_eq!(theirs, mine, "{prefix} equals its solo run");
        let _ = std::fs::remove_dir_all(&solo);
    }
    let _ = std::fs::remove_dir_all(&shared);
    let _ = std::fs::remove_dir_all(&input);
}
