//! The call thread of `crates/py`, compiled into this test binary from
//! `src/spawn.rs`. The crate's lib has `test = false`: its unit-test binary
//! would be the cdylib with pyo3's `extension-module` feature, whose Python
//! symbols (`_PyBaseObject_Type`) resolve only inside a Python process, so
//! dyld aborted it at load. `spawn.rs` uses no pyo3 item, so this binary
//! links none. `fresh_thread::run` is `run_on` with this builder and the
//! error raised as `OSError`.

#[path = "../src/spawn.rs"]
mod spawn;

use spawn::run_on;

fn call_thread() -> std::thread::Builder {
    std::thread::Builder::new()
        .name("bammetrics-call".to_owned())
        .stack_size(16 << 20)
}

#[test]
fn returns_the_value() {
    assert_eq!(run_on(call_thread(), || 7).ok(), Some(7));
}

#[test]
fn runs_on_the_named_thread() {
    let name = run_on(call_thread(), || {
        std::thread::current().name().map(str::to_owned)
    })
    .ok();
    assert_eq!(name.flatten().as_deref(), Some("bammetrics-call"));
}

#[test]
#[should_panic(expected = "boom")]
fn a_panic_resumes_on_the_caller() {
    let _ = run_on(call_thread(), || panic!("boom"));
}

/// A stack the OS cannot give is an error with the reason, not a panic.
#[test]
fn a_refused_thread_is_an_error() {
    // 4 EiB, page aligned: no OS maps that much stack.
    let builder = std::thread::Builder::new().stack_size(1 << 62);
    let error = run_on(builder, || 7).expect_err("a thread with 4 EiB of stack");
    assert!(error.contains("refused a thread"), "{error}");
}
