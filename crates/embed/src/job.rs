//! The frame every call runs in, and the jobs of `bm_start`.
//!
//! A call runs on a thread of its own (`fresh_thread`), under its cancel
//! flag (`bammetrics_core::cancel`), with its notes captured
//! (`bammetrics_core::log`), the config file ignored unless the call asks
//! for it (`bammetrics_cli::config::Mode`), and a panic caught. The panic
//! hook the library installs keeps a call's panic message for its reply
//! and prints nothing; a panic outside a call goes to the hook the host
//! had.

use std::any::Any;
use std::cell::{Cell, RefCell};
use std::panic::{self, AssertUnwindSafe, PanicHookInfo};
use std::sync::Once;
use std::sync::atomic::{AtomicBool, Ordering};
use std::thread::JoinHandle;

use bammetrics_cli::config::{self, Mode};
use bammetrics_core::cancel::{self, Flag};
use bammetrics_core::log;

use crate::api::Call;
use crate::fresh_thread;
use crate::reply::{Kind, Reply};

thread_local! {
    /// True while this thread runs the body of a call.
    static IN_CALL: Cell<bool> = const { Cell::new(false) };
    /// The message of the last panic of a call on this thread.
    static MESSAGE: RefCell<Option<String>> = const { RefCell::new(None) };
}

static HOOK: Once = Once::new();

/// The text of a panic payload: a `&str` or `String` message.
pub(crate) fn panic_text(payload: &(dyn Any + Send)) -> String {
    payload
        .downcast_ref::<&str>()
        .map(|text| (*text).to_owned())
        .or_else(|| payload.downcast_ref::<String>().cloned())
        .unwrap_or_else(|| "a panic with no message".to_owned())
}

fn hook_text(info: &PanicHookInfo<'_>) -> String {
    let text = panic_text(info.payload());
    match info.location() {
        Some(at) => format!("{text} (at {}:{})", at.file(), at.line()),
        None => text,
    }
}

/// Install the hook once per process: inside a call it keeps the message,
/// outside one it calls the hook that was there.
fn install_hook() {
    HOOK.call_once(|| {
        let previous = panic::take_hook();
        panic::set_hook(Box::new(move |info| {
            if IN_CALL.with(Cell::get) {
                MESSAGE.with(|message| *message.borrow_mut() = Some(hook_text(info)));
            } else {
                previous(info);
            }
        }));
    });
}

/// Marks this thread as running a call until it drops.
struct InCall;

impl InCall {
    fn enter() -> Self {
        IN_CALL.with(|flag| flag.set(true));
        MESSAGE.with(|message| message.borrow_mut().take());
        Self
    }
}

impl Drop for InCall {
    fn drop(&mut self) {
        IN_CALL.with(|flag| flag.set(false));
    }
}

/// `call` on this thread under `flag`: the frame of every call.
pub(crate) fn run_here(call: Call, flag: Option<Flag>) -> Reply {
    install_hook();
    let watched = flag.clone();
    let _cancel = cancel::enter(flag);
    let capture = log::capture();
    let _config = config::enter(Mode::Ignore);
    let result = {
        let _in_call = InCall::enter();
        panic::catch_unwind(AssertUnwindSafe(|| call.body()))
    };
    let mut reply = result.unwrap_or_else(|payload| {
        let message = MESSAGE
            .with(|message| message.borrow_mut().take())
            .unwrap_or_else(|| panic_text(payload.as_ref()));
        Reply::internal(format!("bammetrics: internal error: {message}"))
    });
    let cancelled = watched.is_some_and(|flag| flag.load(Ordering::Relaxed));
    if cancelled
        && let Some(failure) = reply.error.as_mut()
        && failure.kind != Kind::Internal
    {
        failure.kind = Kind::Cancelled;
        failure.message = "bammetrics: cancelled".to_owned();
        reply.exit_code = bammetrics_cli::error::CANCELLED;
        reply.files.clear();
    }
    reply.log = capture.lines();
    reply
}

/// `call` on a thread of its own, with no cancel flag: the synchronous
/// exports.
pub(crate) fn run(call: Call) -> Reply {
    fresh_thread::run(move || run_here(call, None)).unwrap_or_else(Reply::internal)
}

/// The job of `bm_start`: the call's flag and its thread, or the reply of
/// a call that never started.
#[allow(non_camel_case_types)]
pub struct bm_job {
    flag: Flag,
    state: State,
}

enum State {
    Running(JoinHandle<Reply>),
    Done(Box<Reply>),
}

impl bm_job {
    /// Start `call` on its own thread; a refused thread is a job that is
    /// done with an `internal` reply.
    pub(crate) fn start(call: Call) -> Self {
        let flag: Flag = std::sync::Arc::new(AtomicBool::new(false));
        let handed = flag.clone();
        let state = match fresh_thread::builder().spawn(move || run_here(call, Some(handed))) {
            Ok(handle) => State::Running(handle),
            Err(e) => State::Done(Box::new(Reply::internal(format!(
                "the OS refused a thread for the call: {e}"
            )))),
        };
        Self { flag, state }
    }

    /// A job that holds `reply` (a call that could not be decoded).
    pub(crate) fn done(reply: Reply) -> Self {
        Self {
            flag: Flag::default(),
            state: State::Done(Box::new(reply)),
        }
    }

    /// Set the cancel flag; never blocks.
    pub(crate) fn cancel(&self) {
        self.flag.store(true, Ordering::Relaxed);
    }

    /// The reply, once the job's thread has ended.
    pub(crate) fn wait(self) -> Reply {
        match self.state {
            State::Done(reply) => *reply,
            State::Running(handle) => handle
                .join()
                .unwrap_or_else(|panic| Reply::internal(panic_text(panic.as_ref()))),
        }
    }
}
