//! Where the notes of a call go. A note is a line the tools print on
//! standard error ([`note!`]). With no sink a note is written to standard
//! error as `eprintln!` writes it, a write error ignored. Under
//! [`capture`] the lines of this thread, and of the threads that took the
//! sink with [`current`] and [`enter`], go to a list in place of standard
//! error.

use std::cell::RefCell;
use std::fmt;
use std::io::{self, Write as _};
use std::sync::{Arc, Mutex};

/// The lines one call collects.
pub type Sink = Arc<Mutex<Vec<String>>>;

thread_local! {
    static SINK: RefCell<Option<Sink>> = const { RefCell::new(None) };
}

/// Write one note: to this thread's sink, else to standard error.
pub fn note(args: fmt::Arguments<'_>) {
    match current() {
        Some(sink) => sink
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .push(args.to_string()),
        None => {
            let _ = writeln!(io::stderr(), "{args}");
        }
    }
}

/// `eprintln!` through [`note`].
#[macro_export]
macro_rules! note {
    ($($arg:tt)*) => {
        $crate::log::note(::std::format_args!($($arg)*))
    };
}

/// The sink this thread writes to until the scope drops; the drop puts
/// back the sink the thread had before.
#[must_use = "the sink applies only while the scope is alive"]
pub struct SinkScope {
    previous: Option<Sink>,
}

impl Drop for SinkScope {
    fn drop(&mut self) {
        let previous = self.previous.take();
        SINK.with(|sink| *sink.borrow_mut() = previous);
    }
}

/// Write this thread's notes to `sink` (`None`: standard error) until the
/// scope drops.
pub fn enter(sink: Option<Sink>) -> SinkScope {
    let previous = SINK.with(|current| current.replace(sink));
    SinkScope { previous }
}

/// This thread's sink, for a thread it spawns.
pub fn current() -> Option<Sink> {
    SINK.with(|sink| sink.borrow().clone())
}

/// A new sink for this thread while the capture is alive.
#[must_use = "notes are captured only while the capture is alive"]
pub struct Capture {
    sink: Sink,
    _scope: SinkScope,
}

impl Capture {
    /// The lines noted so far.
    pub fn lines(&self) -> Vec<String> {
        self.sink
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .clone()
    }
}

/// Collect this thread's notes until the capture drops.
pub fn capture() -> Capture {
    let sink = Sink::default();
    let scope = enter(Some(Arc::clone(&sink)));
    Capture {
        sink,
        _scope: scope,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn note_goes_to_capture() {
        let capture = capture();
        crate::note!("one {}", 1);
        let handed = current();
        std::thread::scope(|scope| {
            scope.spawn(move || {
                let _scope = enter(handed);
                crate::note!("two");
            });
        });
        assert_eq!(capture.lines(), ["one 1", "two"]);
        drop(capture);
        assert!(current().is_none());
    }

    #[test]
    fn note_without_capture_writes_stderr() {
        const SWITCH: &str = "BAMMETRICS_LOG_TEST_CHILD";
        if std::env::var_os(SWITCH).is_some() {
            crate::note!("to stderr {}", 7);
            return;
        }
        let exe = std::env::current_exe().expect("test binary");
        let out = std::process::Command::new(exe)
            .args([
                "--exact",
                "log::tests::note_without_capture_writes_stderr",
                "--nocapture",
                "--test-threads=1",
            ])
            .env(SWITCH, "1")
            .output()
            .expect("child runs");
        assert!(out.status.success());
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(stderr.contains("to stderr 7\n"), "stderr: {stderr}");
    }
}
