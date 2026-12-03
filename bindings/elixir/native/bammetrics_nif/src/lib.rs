//! The Rustler NIF of the Elixir binding: one job resource over
//! `bammetrics_embed::api::Job`. `start` builds an `api::Call` from a call
//! name and its texts and starts it on the job's own thread, `await` blocks
//! a dirty CPU scheduler until the reply, `cancel` and `finished` return at
//! once on a normal scheduler. The BEAM drops the resource when the last
//! process holding it lets go; its destructor cancels the call and hands
//! the job to `Job::release`, which joins the call on a thread of its own,
//! so the scheduler that frees the resource never waits for a write phase
//! with no cancel point. An `await` holds the resource, so a job is never
//! dropped under a waiter.

use bammetrics_embed::api::{Call, Job};
use rustler::{Atom, Error, NifResult, Resource, ResourceArc};

mod atoms {
    rustler::atoms! { ok }
}

/// A job as a BEAM resource. `Job` is `Send + Sync`: `await` and `cancel`
/// may run on two schedulers at once. The job is `None` only inside the
/// destructor, after the last holder let go.
pub struct JobResource(Option<Job>);

impl JobResource {
    fn job(&self) -> NifResult<&Job> {
        self.0.as_ref().ok_or(Error::BadArg)
    }
}

impl Drop for JobResource {
    fn drop(&mut self) {
        if let Some(job) = self.0.take() {
            drop(job.release());
        }
    }
}

#[rustler::resource_impl]
impl Resource for JobResource {}

/// The call of `name` with `args`, the texts of the C export of the same
/// name; `None` for an unknown name or a wrong number of texts.
fn call_of(name: &str, args: Vec<String>) -> Option<Call> {
    let mut texts = args.into_iter();
    let mut next = || texts.next();
    let call = match name {
        "version" => Call::Version,
        "tools" => Call::Tools,
        "run_tool" => Call::RunTool {
            tool: next()?,
            args: next()?,
        },
        "chain" => Call::Chain {
            source: next()?,
            steps: next()?,
            options: next()?,
        },
        "qc" => Call::Qc { args: next()? },
        "check" => Call::Check { args: next()? },
        "report" => Call::Report { args: next()? },
        "read_table" => Call::ReadTable { path: next()? },
        _ => return None,
    };
    next().is_none().then_some(call)
}

/// Start a call; a name or arity the library has no call for raises
/// `ArgumentError` in the caller.
#[rustler::nif]
fn start(name: String, args: Vec<String>) -> NifResult<ResourceArc<JobResource>> {
    let call = call_of(&name, args).ok_or(Error::BadArg)?;
    Ok(ResourceArc::new(JobResource(Some(Job::start(call)))))
}

/// The reply as one line of `embed-1` JSON. Every await returns the same
/// reply.
#[rustler::nif(schedule = "DirtyCpu")]
fn await_reply(job: ResourceArc<JobResource>) -> NifResult<String> {
    Ok(job.job()?.wait().to_json())
}

/// Set the job's cancel flag; never blocks.
#[rustler::nif]
fn cancel(job: ResourceArc<JobResource>) -> NifResult<Atom> {
    job.job()?.cancel();
    Ok(atoms::ok())
}

/// True once the call returned.
#[rustler::nif]
fn finished(job: ResourceArc<JobResource>) -> NifResult<bool> {
    Ok(job.job()?.is_finished())
}

rustler::init!("Elixir.Bammetrics.Native");
