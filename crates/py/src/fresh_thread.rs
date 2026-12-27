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

use crate::spawn::run_on;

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
