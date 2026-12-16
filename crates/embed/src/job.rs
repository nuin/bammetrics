//! The frame every call runs in, and the jobs of `bm_start` ([`Job`]).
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
use std::sync::{Arc, Condvar, Mutex, MutexGuard, Once, PoisonError};
use std::thread::JoinHandle;
use std::time::Duration;

use bammetrics_cli::config::{self, Mode};
use bammetrics_core::cancel::{self, Flag};
use bammetrics_core::log;

use crate::api::{Call, Work};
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
///
/// A reply of kind `cancelled` (built from `Error::Cancelled`, exit code
/// 130) gets the one cancel message and no files. Any other reply stays as
/// the call built it, whatever the flag says by then: a failure of the
/// call's own, or a cancel that came after the call returned, keeps its
/// kind and its files.
pub(crate) fn run_here(call: Work, flag: Option<Flag>) -> Reply {
    install_hook();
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
    if let Some(failure) = reply.error.as_mut()
        && failure.kind == Kind::Cancelled
    {
        failure.message = "bammetrics: cancelled".to_owned();
        reply.exit_code = bammetrics_cli::error::CANCELLED;
        reply.files.clear();
    }
    reply.log = capture.lines();
    reply
}

/// `call` on a thread of its own, with no cancel flag: the synchronous
/// exports.
pub(crate) fn run(call: Work) -> Reply {
    fresh_thread::run(move || run_here(call, None)).unwrap_or_else(Reply::internal)
}

/// One call running on a thread of its own, with a cancel flag: the Rust
/// form of `bm_start`, `bm_cancel`, `bm_wait` and `bm_job_free`.
///
/// Every method takes `&self` and may run on any thread: share the job
/// through an `Arc` to wait on one thread and cancel on another. The flag
/// is read without a lock, so [`Job::cancel`] never waits. The call's
/// thread stores its reply and wakes the waiters; a waiter then joins the
/// thread. Dropping the job cancels the call and joins its thread, so
/// nothing of the call runs, and no file of a cancelled call is left, once
/// the drop returns.
pub struct Job {
    flag: Flag,
    ended: Arc<Ended>,
    thread: Mutex<Option<JoinHandle<()>>>,
}

/// The reply of a job's call, once the call returned, and the waiters'
/// wake-up.
#[derive(Default)]
struct Ended {
    reply: Mutex<Option<Reply>>,
    signal: Condvar,
}

impl Ended {
    fn holding(reply: Reply) -> Self {
        Self {
            reply: Mutex::new(Some(reply)),
            signal: Condvar::new(),
        }
    }

    fn lock(&self) -> MutexGuard<'_, Option<Reply>> {
        self.reply.lock().unwrap_or_else(PoisonError::into_inner)
    }

    fn put(&self, reply: Reply) {
        *self.lock() = Some(reply);
        self.signal.notify_all();
    }
}

impl Job {
    /// Start `call` on its own thread. A thread the OS refuses gives a job
    /// whose reply is an `internal` error.
    pub fn start(call: Call) -> Self {
        Self::start_work(call.into())
    }

    /// Start `work` on its own thread (the decoded call of `bm_start`).
    pub(crate) fn start_work(work: Work) -> Self {
        let flag: Flag = Arc::new(AtomicBool::new(false));
        let handed = flag.clone();
        let ended = Arc::new(Ended::default());
        let filled = Arc::clone(&ended);
        let spawned = fresh_thread::builder().spawn(move || {
            let reply = panic::catch_unwind(AssertUnwindSafe(|| run_here(work, Some(handed))))
                .unwrap_or_else(|payload| Reply::internal(panic_text(payload.as_ref())));
            filled.put(reply);
        });
        match spawned {
            Ok(handle) => Self {
                flag,
                ended,
                thread: Mutex::new(Some(handle)),
            },
            Err(e) => Self::done(Reply::internal(format!(
                "the OS refused a thread for the call: {e}"
            ))),
        }
    }

    /// A job that holds `reply` (a call that could not be decoded).
    pub(crate) fn done(reply: Reply) -> Self {
        Self {
            flag: Flag::default(),
            ended: Arc::new(Ended::holding(reply)),
            thread: Mutex::new(None),
        }
    }

    /// Set the cancel flag; never blocks. The call stops at its next read
    /// of a block or batch and replies with exit code 130; a call that
    /// already returned keeps its reply.
    pub fn cancel(&self) {
        self.flag.store(true, Ordering::Relaxed);
    }

    /// True once the call returned: [`Job::wait`] then does not block.
    pub fn is_finished(&self) -> bool {
        self.ended.lock().is_some()
    }

    /// The reply, once the call returned. The first wait joins the call's
    /// thread; every wait, on any thread, returns a copy of the one reply.
    pub fn wait(&self) -> Reply {
        let reply = {
            let held = self
                .ended
                .signal
                .wait_while(self.ended.lock(), |reply| reply.is_none())
                .unwrap_or_else(PoisonError::into_inner);
            held.clone().unwrap_or_else(lost)
        };
        self.join();
        reply
    }

    /// The reply when the call returns within `timeout`, else `None` (the
    /// call goes on). A host that polls for its own interrupt waits with
    /// this.
    pub fn wait_timeout(&self, timeout: Duration) -> Option<Reply> {
        let reply = {
            let (held, _) = self
                .ended
                .signal
                .wait_timeout_while(self.ended.lock(), timeout, |reply| reply.is_none())
                .unwrap_or_else(PoisonError::into_inner);
            held.clone()?
        };
        self.join();
        Some(reply)
    }

    /// Cancel the call and drop the job without blocking the caller. A
    /// cancel takes hold at the next read of a block or batch, so a call in
    /// a phase with no read (the `MarkDuplicates` write, a sort merge, the
    /// CRAM encoders) runs that phase to its end first. A job whose call
    /// still runs is dropped on a thread of its own, which joins the call.
    /// A host whose free must not block (a BEAM scheduler, R's finalizer)
    /// frees a job with this. Returns that thread, or `None` when the call
    /// had returned and the job dropped here; when the OS refuses the
    /// thread, the job drops here too.
    pub fn release(self) -> Option<JoinHandle<()>> {
        self.cancel();
        if self.is_finished() {
            return None;
        }
        std::thread::Builder::new()
            .name("bammetrics-release".to_owned())
            .spawn(move || drop(self))
            .ok()
    }

    /// Join the call's thread, once; a later call finds no thread.
    fn join(&self) {
        let handle = self
            .thread
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .take();
        if let Some(handle) = handle {
            // The thread catches the call's panic, so its join is Ok.
            drop(handle.join());
        }
    }
}

impl Drop for Job {
    fn drop(&mut self) {
        self.cancel();
        drop(self.wait());
    }
}

/// The reply of a job whose thread ended without one.
fn lost() -> Reply {
    Reply::internal("bammetrics: the job's thread was lost")
}
