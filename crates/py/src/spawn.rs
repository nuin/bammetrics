//! The thread of one call, with no pyo3 item, so `tests/fresh_thread.rs` can
//! compile it into a test binary that links no Python symbol.

use std::thread;

/// Runs `f` on a thread of `builder` and returns its value, or why the OS gave
/// no thread. A panic in `f` resumes on the caller.
pub fn run_on<T: Send + 'static>(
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
