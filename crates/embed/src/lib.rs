//! The BAMmetrics C library: JSON in, JSON out.
//!
//! Every text is NUL-terminated UTF-8. Every returned `char *` is one reply
//! of schema `bammetrics.embed/1` (`docs/schema/embed-1.json`) and is freed
//! with [`bm_free`]. A call runs on a thread of its own, joined before the
//! call returns; it writes nothing to standard output or standard error
//! (the command's notes come back in `log`, its standard output text in
//! `stdout`) and installs no signal handler. [`bm_start`] runs a call as a
//! job whose cancel flag [`bm_cancel`] sets; [`bm_wait`] joins it and
//! [`bm_job_free`] frees it, so a host may cancel from one thread while
//! another waits.
//!
//! [`api`] is the same calls for Rust.

pub mod api;
mod fresh_thread;
mod job;
pub mod reply;

use std::ffi::{CStr, CString, c_char, c_int};
use std::panic::{self, AssertUnwindSafe};

pub use reply::Reply;

/// The version of the C interface: the exports and the `embed-1` members.
/// A new member in a reply keeps it.
pub const BM_ABI_VERSION: u32 = 1;

/// The job of `bm_start`: the call's flag and its thread, or its reply.
///
/// The flag is read without the lock, so `bm_cancel` on one thread never
/// waits for a `bm_wait` that holds the lock on another.
#[allow(non_camel_case_types)]
pub struct bm_job(api::Job);

/// The reply of a reply that cannot be a C text (it held a NUL byte).
const NUL_REPLY: &CStr = c"{\"schema\":\"bammetrics.embed/1\",\"abi\":1,\"ok\":false,\"exit_code\":1,\"error\":{\"kind\":\"internal\",\"message\":\"bammetrics: a reply held a NUL byte\"},\"files\":[],\"rows\":null,\"stdout\":null,\"log\":[]}";

/// A reply as a C text the caller frees with [`bm_free`].
fn into_c(reply: &Reply) -> *mut c_char {
    // JSON escapes every control character, so the text has no NUL.
    CString::new(reply.to_json())
        .unwrap_or_else(|_| NUL_REPLY.to_owned())
        .into_raw()
}

/// The text at `pointer`, or the usage reply that names `what`.
///
/// # Safety
/// `pointer` is null or points to a NUL-terminated text that lives for the
/// call.
unsafe fn text_arg(pointer: *const c_char, what: &str) -> Result<String, reply::Refused> {
    if pointer.is_null() {
        return Err(reply::refused(format!("bammetrics: {what} is NULL")));
    }
    // SAFETY: the caller's contract above.
    let text = unsafe { CStr::from_ptr(pointer) };
    text.to_str()
        .map(str::to_owned)
        .map_err(|e| reply::refused(format!("bammetrics: {what} is not UTF-8: {e}")))
}

/// `body` with a panic outside the call's frame (decoding the arguments)
/// as an `internal` reply.
fn guarded(body: impl FnOnce() -> Reply) -> *mut c_char {
    let reply = panic::catch_unwind(AssertUnwindSafe(body))
        .unwrap_or_else(|_| Reply::internal("bammetrics: internal error"));
    into_c(&reply)
}

/// The `--version --json` object of the command in `rows`.
#[unsafe(no_mangle)]
pub extern "C" fn bm_version() -> *mut c_char {
    guarded(api::version)
}

/// The `tools-1` listing (`bammetrics tools --format json`) in `rows`.
#[unsafe(no_mangle)]
pub extern "C" fn bm_tools() -> *mut c_char {
    guarded(api::tools)
}

/// `bammetrics NAME KEY=VALUE ...`: `options_json` an object of Picard keys
/// to a string, number, boolean or array (the key repeated).
///
/// # Safety
/// Each pointer is null or a NUL-terminated text that lives for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn bm_run_tool(
    name: *const c_char,
    options_json: *const c_char,
) -> *mut c_char {
    guarded(|| {
        // SAFETY: the caller's contract above.
        let name = unsafe { text_arg(name, "name") };
        // SAFETY: the caller's contract above.
        let options = unsafe { text_arg(options_json, "options_json") };
        match (name, options) {
            (Ok(name), Ok(options)) => api::run_tool(&name, &options),
            (Err(reply), _) | (_, Err(reply)) => *reply,
        }
    })
}

/// `bammetrics chain SOURCE [options] + VERB ...`: `steps_json` an array
/// of `{"verb": ..., "options": {...}}`, `options_json` the keywords of the
/// Python `chain`. A null `source` leaves the source to a plan file.
///
/// # Safety
/// Each pointer is null or a NUL-terminated text that lives for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn bm_chain(
    source: *const c_char,
    steps_json: *const c_char,
    options_json: *const c_char,
) -> *mut c_char {
    guarded(|| {
        let source = if source.is_null() {
            Ok(None)
        } else {
            // SAFETY: the caller's contract above.
            unsafe { text_arg(source, "source") }.map(Some)
        };
        // SAFETY: the caller's contract above.
        let steps = unsafe { text_arg(steps_json, "steps_json") };
        // SAFETY: the caller's contract above.
        let options = unsafe { text_arg(options_json, "options_json") };
        match (source, steps, options) {
            (Ok(source), Ok(steps), Ok(options)) => {
                api::chain_from(source.as_deref(), &steps, &options)
            }
            (Err(reply), _, _) | (_, Err(reply), _) | (_, _, Err(reply)) => *reply,
        }
    })
}

/// One argv-taking export: the array of strings after the verb.
///
/// # Safety
/// `argv_json` is null or a NUL-terminated text that lives for the call.
unsafe fn argv_call(argv_json: *const c_char, call: fn(&str) -> Reply) -> *mut c_char {
    guarded(|| {
        // SAFETY: the caller's contract above.
        match unsafe { text_arg(argv_json, "argv_json") } {
            Ok(argv) => call(&argv),
            Err(reply) => *reply,
        }
    })
}

/// `bammetrics qc ARGV`, `argv_json` an array of strings, or
/// `{"args": [...], "config": true}` to read the config file (ER5).
///
/// # Safety
/// `argv_json` is null or a NUL-terminated text that lives for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn bm_qc(argv_json: *const c_char) -> *mut c_char {
    // SAFETY: the caller's contract above.
    unsafe { argv_call(argv_json, api::qc) }
}

/// `bammetrics check ARGV`, `argv_json` an array of strings, or
/// `{"args": [...], "config": true}` to read the config file (ER5).
///
/// # Safety
/// `argv_json` is null or a NUL-terminated text that lives for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn bm_check(argv_json: *const c_char) -> *mut c_char {
    // SAFETY: the caller's contract above.
    unsafe { argv_call(argv_json, api::check) }
}

/// `bammetrics report ARGV`, `argv_json` an array of strings, or
/// `{"args": [...], "config": true}` to read the config file (ER5).
///
/// # Safety
/// `argv_json` is null or a NUL-terminated text that lives for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn bm_report(argv_json: *const c_char) -> *mut c_char {
    // SAFETY: the caller's contract above.
    unsafe { argv_call(argv_json, api::report) }
}

/// The `metrics-1` document of a metrics file (Picard text, JSON or
/// Parquet) in `rows`.
///
/// # Safety
/// `path` is null or a NUL-terminated text that lives for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn bm_read_table(path: *const c_char) -> *mut c_char {
    guarded(|| {
        // SAFETY: the caller's contract above.
        match unsafe { text_arg(path, "path") } {
            Ok(path) => api::read_table(&path),
            Err(reply) => *reply,
        }
    })
}

/// Start a call as a job: `{"call": "chain", "args": [source, steps,
/// options]}`, and the same for `version`, `tools`, `run_tool`, `qc`,
/// `check`, `report` and `read_table`. Never null: a call that cannot be
/// decoded is a job whose reply is its usage error. Pass the job to
/// [`bm_job_free`] exactly once.
///
/// # Safety
/// `call_json` is null or a NUL-terminated text that lives for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn bm_start(call_json: *const c_char) -> *mut bm_job {
    let job = panic::catch_unwind(AssertUnwindSafe(|| {
        // SAFETY: the caller's contract above.
        let call =
            unsafe { text_arg(call_json, "call_json") }.and_then(|text| api::Work::decode(&text));
        match call {
            Ok(work) => api::Job::start_work(work),
            Err(reply) => api::Job::done(*reply),
        }
    }))
    .unwrap_or_else(|_| api::Job::done(Reply::internal("bammetrics: internal error")));
    Box::into_raw(Box::new(bm_job(job)))
}

/// Wait for the job to end and return its reply, a new text each call. The
/// job stays valid: [`bm_cancel`] from another thread during the wait is
/// allowed, and a later `bm_wait` returns the same reply. A null job is a
/// usage error.
///
/// # Safety
/// `job` is null or a job of [`bm_start`] not yet passed to
/// [`bm_job_free`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn bm_wait(job: *mut bm_job) -> *mut c_char {
    // SAFETY: the caller's contract above.
    match unsafe { job.as_ref() } {
        Some(job) => guarded(|| job.0.wait()),
        None => into_c(&Reply::usage("bammetrics: job is NULL")),
    }
}

/// Free the job. A job still running is cancelled and waited for first,
/// so nothing of it runs after the free. Null is ignored.
///
/// # Safety
/// `job` is null or a job of [`bm_start`] not yet passed to `bm_job_free`,
/// with no [`bm_wait`] or [`bm_cancel`] on it running or to come.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn bm_job_free(job: *mut bm_job) {
    if job.is_null() {
        return;
    }
    // SAFETY: the caller's contract above: the box of bm_start, taken once.
    let job = unsafe { Box::from_raw(job) };
    drop(panic::catch_unwind(AssertUnwindSafe(|| drop(job))));
}

/// Set the job's cancel flag and return 0 at once; -1 for a null job. The
/// call stops at its next read of a block or batch and replies with exit
/// code 130; a call that already finished keeps its reply. Safe during a
/// [`bm_wait`] on another thread.
///
/// # Safety
/// `job` is null or a job of [`bm_start`] not yet passed to
/// [`bm_job_free`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn bm_cancel(job: *mut bm_job) -> c_int {
    // SAFETY: the caller's contract above.
    match unsafe { job.as_ref() } {
        Some(job) => {
            job.0.cancel();
            0
        }
        None => -1,
    }
}

/// Free a reply of this library. Null is ignored.
///
/// # Safety
/// `text` is null or a reply of this library not yet freed.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn bm_free(text: *mut c_char) {
    if !text.is_null() {
        // SAFETY: the caller's contract above: a CString of into_c.
        drop(unsafe { CString::from_raw(text) });
    }
}
