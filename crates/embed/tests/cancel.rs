//! A cancel through the C exports: it stops the read, leaves no file
//! behind, and does nothing to a call that already finished (ER1).

mod common;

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
