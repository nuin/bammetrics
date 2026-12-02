//! The cancel flag of one call. A caller that runs a tool on behalf of a
//! host (the C library of `crates/embed`) sets a [`Flag`] for the call with
//! [`enter`]; the read loops ask [`check`] every batch, and the file a pass
//! reads ([`crate::pass`]) asks the flag it took at open on every read. A
//! thread a step spawns takes the caller's flag with [`current`] and
//! [`enter`]. The command line sets no flag, so nothing changes there.

use std::cell::RefCell;
use std::fmt;
use std::io;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};

use crate::error::{Error, Result};

/// The flag of one call: set once, read by every thread of the call.
pub type Flag = Arc<AtomicBool>;

thread_local! {
    static FLAG: RefCell<Option<Flag>> = const { RefCell::new(None) };
}

/// The flag this thread runs under until the scope drops; the drop puts
/// back the flag the thread had before.
#[must_use = "the flag applies only while the scope is alive"]
pub struct Scope {
    previous: Option<Flag>,
}

impl Drop for Scope {
    fn drop(&mut self) {
        let previous = self.previous.take();
        FLAG.with(|flag| *flag.borrow_mut() = previous);
    }
}

/// Run this thread under `flag` (`None`: no flag) until the scope drops.
pub fn enter(flag: Option<Flag>) -> Scope {
    let previous = FLAG.with(|current| current.replace(flag));
    Scope { previous }
}

/// The flag this thread runs under, for a thread it spawns.
pub fn current() -> Option<Flag> {
    FLAG.with(|flag| flag.borrow().clone())
}

/// True when this thread's flag is set.
pub fn is_set() -> bool {
    FLAG.with(|flag| flag.borrow().as_ref().is_some_and(set))
}

/// `Err(Error::Cancelled)` when this thread's flag is set.
pub fn check() -> Result<()> {
    if is_set() {
        Err(Error::Cancelled)
    } else {
        Ok(())
    }
}

pub(crate) fn set(flag: &Flag) -> bool {
    flag.load(Ordering::Relaxed)
}

/// The inner error of the `io::Error` a read returns once its flag is set.
#[derive(Debug)]
pub(crate) struct CancelledMarker;

impl fmt::Display for CancelledMarker {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("cancelled")
    }
}

impl std::error::Error for CancelledMarker {}

/// The error of a read whose flag is set. Its kind is `Other`: a reader
/// retries `Interrupted` (`read_exact`, `BufReader`), which would spin.
pub(crate) fn read_cancelled() -> io::Error {
    io::Error::other(CancelledMarker)
}

/// The error of opening or reading `path`: [`Error::Cancelled`] when the
/// read stopped at the flag, else [`Error::Input`].
pub(crate) fn input_error(path: &std::path::Path, source: io::Error) -> Error {
    if is_cancelled(&source) {
        Error::Cancelled
    } else {
        Error::Input {
            path: path.to_path_buf(),
            source,
        }
    }
}

/// True when `error`, or an error it wraps, is [`read_cancelled`].
pub(crate) fn is_cancelled(error: &io::Error) -> bool {
    let mut inner: Option<&(dyn std::error::Error + 'static)> = error
        .get_ref()
        .map(|e| e as &(dyn std::error::Error + 'static));
    while let Some(e) = inner {
        if e.is::<CancelledMarker>() {
            return true;
        }
        inner = match e.downcast_ref::<io::Error>() {
            Some(io) => io
                .get_ref()
                .map(|e| e as &(dyn std::error::Error + 'static)),
            None => e.source(),
        };
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn flag_reaches_a_spawned_worker() {
        let f: Flag = Arc::default();
        let _scope = enter(Some(Arc::clone(&f)));
        let handed = current();
        std::thread::scope(|scope| {
            let worker = scope.spawn(move || {
                let _inner = enter(handed);
                while !is_set() {
                    std::thread::yield_now();
                }
                check()
            });
            f.store(true, Ordering::Relaxed);
            assert!(matches!(
                worker.join().expect("joins"),
                Err(Error::Cancelled)
            ));
        });
    }

    #[test]
    fn scope_restores_previous() {
        let outer: Flag = Arc::default();
        let inner: Flag = Arc::default();
        {
            let _a = enter(Some(Arc::clone(&outer)));
            {
                let _b = enter(Some(Arc::clone(&inner)));
                assert!(current().is_some_and(|f| Arc::ptr_eq(&f, &inner)));
            }
            assert!(current().is_some_and(|f| Arc::ptr_eq(&f, &outer)));
        }
        assert!(current().is_none());
        assert!(check().is_ok());
    }

    #[test]
    fn a_wrapped_marker_is_found() {
        assert!(is_cancelled(&read_cancelled()));
        let wrapped = io::Error::new(io::ErrorKind::InvalidData, read_cancelled());
        assert!(is_cancelled(&wrapped));
        assert!(!is_cancelled(&io::Error::other("no")));
    }
}
