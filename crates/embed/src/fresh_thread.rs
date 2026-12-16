//! One call, one thread: the body of every call runs on a thread made for
//! it and joined before the call returns (copied from
//! `crates/py/src/fresh_thread.rs`).
//!
//! `JoinHandle::join` is `pthread_join`. The calling thread never parks, so it
//! allocates no `std` thread parker. On macOS a parker that a call used before
//! `fork` makes the child trap in libdispatch ("crashed on child side of fork
//! pre-exec"). A host that forks (R, Python) keeps working.
//!
//! The library returns where the Python module resumes: a thread the OS
//! refuses and a panic that reaches the join are an `Err` with the reason,
//! which the caller turns into an `internal` reply.

use std::thread;

pub const STACK_BYTES: usize = 16 << 20;

/// The builder of a call's thread: named `bammetrics-call`, 16 MiB of stack.
pub fn builder() -> thread::Builder {
    thread::Builder::new()
        .name("bammetrics-call".to_owned())
        .stack_size(STACK_BYTES)
}

/// Runs `f` on a new thread and returns its result, or why there is none.
pub fn run<T: Send + 'static>(f: impl FnOnce() -> T + Send + 'static) -> Result<T, String> {
    let handle = builder()
        .spawn(f)
        .map_err(|e| format!("the OS refused a thread for the call: {e}"))?;
    handle
        .join()
        .map_err(|panic| crate::job::panic_text(panic.as_ref()))
}

#[cfg(test)]
mod tests {
    use super::run;

    #[test]
    fn returns_the_value() {
        assert_eq!(run(|| 7), Ok(7));
    }

    #[test]
    fn runs_on_the_named_thread() {
        let name = run(|| std::thread::current().name().map(str::to_owned));
        assert_eq!(name, Ok(Some("bammetrics-call".to_owned())));
    }
}
