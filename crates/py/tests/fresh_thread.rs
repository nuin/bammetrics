//! `fresh_thread::run`, compiled into this test binary from its source file.
//! The crate's lib has `test = false`: its unit-test binary would be the
//! cdylib with pyo3's `extension-module` feature, whose Python symbols
//! (`_PyBaseObject_Type`) resolve only inside a Python process, so dyld
//! aborted it at load. This binary uses no pyo3 item, so it links none.

#[path = "../src/fresh_thread.rs"]
mod fresh_thread;

use fresh_thread::run;

#[test]
fn returns_the_value() {
    assert_eq!(run(|| 7), 7);
}

#[test]
fn runs_on_the_named_thread() {
    let name = run(|| std::thread::current().name().map(str::to_owned));
    assert_eq!(name.as_deref(), Some("bammetrics-call"));
}

#[test]
#[should_panic(expected = "boom")]
fn a_panic_resumes_on_the_caller() {
    run(|| panic!("boom"));
}
