//! One call, one thread: the body of every call that releases the GIL runs on a
//! thread made for it and joined before the call returns.
//!
//! `JoinHandle::join` is `pthread_join`. The calling thread never parks, so it
//! allocates no `std` thread parker. On macOS a parker that a call used before
//! `fork` makes the child trap in libdispatch ("crashed on child side of fork
//! pre-exec"). A call that parked on the calling thread (a `thread::scope`, a
//! channel receive) left such a parker behind. A panic in the body resumes on
//! the caller, so PyO3 still raises `PanicException`.

use std::thread;

const STACK_BYTES: usize = 16 << 20;

/// Runs `f` on a new thread named `bammetrics-call` and returns its result.
pub fn run<T: Send + 'static>(f: impl FnOnce() -> T + Send + 'static) -> T {
    let handle = thread::Builder::new()
        .name("bammetrics-call".to_owned())
        .stack_size(STACK_BYTES)
        .spawn(f)
        .expect("the OS refused a thread for the call");
    match handle.join() {
        Ok(value) => value,
        Err(panic) => std::panic::resume_unwind(panic),
    }
}

#[cfg(test)]
mod tests {
    use super::run;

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
}
