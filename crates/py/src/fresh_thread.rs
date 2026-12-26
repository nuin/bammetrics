//! One call, one thread: the body of every call that releases the GIL runs on a
//! thread made for it and joined before the call returns.
//!
//! `JoinHandle::join` is `pthread_join`. The calling thread never parks, so it
//! allocates no `std` thread parker. On macOS a parker that a call used before
//! `fork` makes the child trap in libdispatch ("crashed on child side of fork
//! pre-exec"). A call that parked on the calling thread (a `thread::scope`, a
//! channel receive) left such a parker behind. A panic in the body resumes on
//! the caller, so PyO3 still raises `PanicException`. A thread the OS refuses
//! is an `OSError`, as `crates/embed/src/fresh_thread.rs` returns an
//! `internal` reply.

use std::thread;

use pyo3::PyResult;
use pyo3::exceptions::PyOSError;

const STACK_BYTES: usize = 16 << 20;

/// Runs `f` on a new thread named `bammetrics-call` and returns its result;
/// `OSError` when the OS refuses the thread.
pub fn run<T: Send + 'static>(f: impl FnOnce() -> T + Send + 'static) -> PyResult<T> {
    let builder = thread::Builder::new()
        .name("bammetrics-call".to_owned())
        .stack_size(STACK_BYTES);
    run_on(builder, f).map_err(PyOSError::new_err)
}

/// `f` on a thread of `builder`, or why the OS gave none.
fn run_on<T: Send + 'static>(
    builder: thread::Builder,
    f: impl FnOnce() -> T + Send + 'static,
) -> Result<T, String> {
    let handle = builder
        .spawn(f)
        .map_err(|e| format!("the OS refused a thread for the call: {e}"))?;
    match handle.join() {
        Ok(value) => Ok(value),
        Err(panic) => std::panic::resume_unwind(panic),
    }
}

#[cfg(test)]
mod tests {
    use super::{run, run_on};

    #[test]
    fn returns_the_value() {
        assert_eq!(run(|| 7).ok(), Some(7));
    }

    #[test]
    fn runs_on_the_named_thread() {
        let name = run(|| std::thread::current().name().map(str::to_owned)).ok();
        assert_eq!(name.flatten().as_deref(), Some("bammetrics-call"));
    }

    #[test]
    #[should_panic(expected = "boom")]
    fn a_panic_resumes_on_the_caller() {
        let _ = run(|| panic!("boom"));
    }

    /// A stack the OS cannot give is an error with the reason, not a panic.
    #[test]
    fn a_refused_thread_is_an_error() {
        // 4 EiB, page aligned: no OS maps that much stack.
        let builder = std::thread::Builder::new().stack_size(1 << 62);
        let error = run_on(builder, || 7).expect_err("a thread with 4 EiB of stack");
        assert!(error.contains("refused a thread"), "{error}");
    }
}
