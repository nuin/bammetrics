//! The frame every call runs in, and the jobs of `bm_start`.
//!
//! A call runs on a thread of its own (`fresh_thread`), under its cancel
//! flag (`bammetrics_core::cancel`), with its notes captured
//! (`bammetrics_core::log`), the config file ignored unless the call asks
//! for it (`bammetrics_cli::config::Mode`), and a panic caught. The panic
//! hook the library installs prints nothing for a panic of a call:
//!
//! - on the call's own thread it keeps the message for the reply;
//! - on a thread that carries a call's log sink (`log::current`: the
//!   step threads of a chain, the tap threads of a pass, the CRAM
//!   decoders, the CRAM encoders, the split writers) it adds the message
//!   to that call's `log`;
//! - on a thread with no sink while a call runs (the BGZF workers of
//!   noodles, which no code of ours spawns) it drops the message, since
//!   such a thread is taken to be a call's.
//!
//! With no call running, a panic goes to the hook the host had. A Rust
//! host whose own thread panics while a call runs gets no message printed.

use std::any::Any;
use std::cell::{Cell, RefCell};
use std::panic::{self, AssertUnwindSafe, PanicHookInfo};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Mutex, Once, PoisonError};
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

/// The calls running in the process, on any thread.
static ACTIVE: AtomicUsize = AtomicUsize::new(0);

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

/// Install the hook once per process (the module doc says where each
/// panic's message goes).
fn install_hook() {
    HOOK.call_once(|| {
        let previous = panic::take_hook();
        panic::set_hook(Box::new(move |info| {
            if IN_CALL.with(Cell::get) {
                MESSAGE.with(|message| *message.borrow_mut() = Some(hook_text(info)));
            } else if log::current().is_some() {
                let thread = std::thread::current();
                let name = thread.name().unwrap_or("a worker thread");
                bammetrics_core::note!("bammetrics: {name} panicked: {}", hook_text(info));
            } else if ACTIVE.load(Ordering::SeqCst) == 0 {
                previous(info);
            }
        }));
    });
}

/// Marks this thread as running a call, and counts the call, until it
/// drops.
struct InCall;

impl InCall {
    fn enter() -> Self {
        ACTIVE.fetch_add(1, Ordering::SeqCst);
        IN_CALL.with(|flag| flag.set(true));
        MESSAGE.with(|message| message.borrow_mut().take());
        Self
    }
}

impl Drop for InCall {
    fn drop(&mut self) {
        IN_CALL.with(|flag| flag.set(false));
        ACTIVE.fetch_sub(1, Ordering::SeqCst);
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

/// The job of `bm_start`: the call's flag and its thread, or its reply.
///
/// The flag is read without the lock, so `bm_cancel` on one thread never
/// waits for a `bm_wait` that holds the lock on another.
#[allow(non_camel_case_types)]
pub struct bm_job {
    flag: Flag,
    state: Mutex<State>,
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
        Self {
            flag,
            state: Mutex::new(state),
        }
    }

    /// A job that holds `reply` (a call that could not be decoded).
    pub(crate) fn done(reply: Reply) -> Self {
        Self {
            flag: Flag::default(),
            state: Mutex::new(State::Done(Box::new(reply))),
        }
    }

    /// Set the cancel flag; never blocks.
    pub(crate) fn cancel(&self) {
        self.flag.store(true, Ordering::Relaxed);
    }

    /// The reply, once the job's thread has ended. The first wait joins
    /// the thread and keeps the reply; a later wait, on any thread, gets a
    /// copy of it.
    pub(crate) fn wait(&self) -> Reply {
        let mut state = self.state.lock().unwrap_or_else(PoisonError::into_inner);
        if matches!(*state, State::Running(_)) {
            let joining = Reply::internal("bammetrics: the job's thread was lost");
            if let State::Running(handle) =
                std::mem::replace(&mut *state, State::Done(Box::new(joining)))
            {
                let reply = handle
                    .join()
                    .unwrap_or_else(|panic| Reply::internal(panic_text(panic.as_ref())));
                *state = State::Done(Box::new(reply));
            }
        }
        match &*state {
            State::Done(reply) => (**reply).clone(),
            State::Running(_) => Reply::internal("bammetrics: the job's thread was lost"),
        }
    }

    /// Cancel the call and wait for its thread, so nothing of the job runs
    /// once it is freed.
    pub(crate) fn stop(&self) {
        self.cancel();
        drop(self.wait());
    }
}
