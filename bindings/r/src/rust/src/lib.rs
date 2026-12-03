//! BAMmetrics for R: extendr over the Rust job API of `bammetrics-embed`.
//!
//! Every call runs as an [`api::Job`] on the library's own thread. The R
//! thread waits with [`Job::wait_timeout`] in steps of 50 ms and, between
//! steps, asks R for a pending interrupt inside `R_ToplevelExec`, so R's
//! longjmp never crosses a Rust frame. On an interrupt the job is
//! cancelled and the wait goes on, so the library removes its files before
//! R sees the interrupt. No R API is called off the R thread.
//!
//! A job handle is an external pointer holding an `Arc<Job>`. R's
//! finalizer drops its `Arc`; a thread that still holds one (the canceller
//! of `.bm_cancel_after`) keeps the job alive, and the last drop cancels
//! the call and joins its thread. When R's finalizer holds the last share,
//! it hands the job to `Job::release`, which joins the call on a thread of
//! its own, so a collection never waits for a write phase with no cancel
//! point.

use std::ffi::c_void;
use std::mem::ManuallyDrop;
use std::sync::Arc;
use std::time::Duration;

use bammetrics_embed::api::{Call, Job};
use bammetrics_embed::reply::Reply;
use bammetrics_formats::json::Json;
use extendr_api::prelude::*;

/// How long the R thread waits before it looks for an interrupt.
const POLL: Duration = Duration::from_millis(50);

// ---- JSON to R ------------------------------------------------------------

fn real(text: &str) -> f64 {
    text.parse().unwrap_or(f64::NAN)
}

/// An R integer of a JSON number: R's integers are 32 bit and the lowest
/// one is `NA`, so a value outside `-(2^31-1)..=2^31-1` has none.
fn r_int(text: &str) -> Option<i32> {
    text.parse::<i32>().ok().filter(|v| *v != i32::MIN)
}

/// A JSON value as an R value: an object a named list, a non-empty array
/// of strings a character vector, any other array a list.
fn json_to_robj(value: &Json) -> Robj {
    match value {
        Json::Null => r!(NULL),
        Json::Bool(b) => r!(*b),
        Json::Number(t) => match r_int(t) {
            Some(i) => r!(i),
            None => r!(real(t)),
        },
        Json::Str(s) => r!(s.as_str()),
        Json::Array(items) => {
            if !items.is_empty() && items.iter().all(|i| matches!(i, Json::Str(_))) {
                let v: Vec<&str> = items.iter().filter_map(Json::as_str).collect();
                return r!(v);
            }
            List::from_values(items.iter().map(json_to_robj)).into()
        }
        Json::Object(members) => named_list(
            members.iter().map(|(k, _)| k.as_str()),
            members.iter().map(|(_, v)| json_to_robj(v)),
        ),
    }
}

fn named_list<'a>(
    names: impl IntoIterator<Item = &'a str>,
    values: impl IntoIterator<Item = Robj>,
) -> Robj {
    let names: Vec<&str> = names.into_iter().collect();
    let values: Vec<Robj> = values.into_iter().collect();
    List::from_names_and_values(names, values)
        .map(Robj::from)
        .unwrap_or_else(|_| r!(NULL))
}

fn strings(value: Option<&Json>) -> Vec<&str> {
    value
        .and_then(Json::as_array)
        .unwrap_or(&[])
        .iter()
        .filter_map(Json::as_str)
        .collect()
}

/// The `non_finite` cells of a table: row, column key and value.
fn non_finite(value: Option<&Json>) -> Vec<(usize, &str, f64)> {
    let mut cells = Vec::new();
    for cell in value.and_then(Json::as_array).unwrap_or(&[]) {
        let row = match cell.get("row") {
            Some(Json::Number(t)) => t.parse::<usize>().ok(),
            _ => None,
        };
        let value = match cell.get("value").and_then(Json::as_str) {
            Some("Infinity") => f64::INFINITY,
            Some("-Infinity") => f64::NEG_INFINITY,
            _ => f64::NAN,
        };
        if let (Some(row), Some(column)) = (row, cell.get("column").and_then(Json::as_str)) {
            cells.push((row, column, value));
        }
    }
    cells
}

/// One column of a table typed by its `types` entry: `int` an integer
/// vector, or a double vector when a cell has no R integer (past 2^31-1);
/// `float` a double vector with the `non_finite` cells as NaN, Inf or
/// -Inf; `string` a character vector. `null` is NA.
fn column(cells: &[Option<&Json>], kind: &str, special: &[(usize, f64)]) -> Robj {
    fn number<'a>(c: &Option<&'a Json>) -> Option<&'a str> {
        match c {
            Some(Json::Number(t)) => Some(t.as_str()),
            _ => None,
        }
    }
    let doubles = || -> Robj {
        let mut v: Vec<Rfloat> = cells
            .iter()
            .map(|c| number(c).map_or(Rfloat::na(), |t| Rfloat::from(real(t))))
            .collect();
        for (row, value) in special {
            if let Some(cell) = v.get_mut(*row) {
                *cell = Rfloat::from(*value);
            }
        }
        v.into_robj()
    };
    let texts = || -> Robj {
        let v: Vec<Rstr> = cells
            .iter()
            .map(|c| match c {
                Some(Json::Str(s)) => Rstr::from(s.as_str()),
                Some(Json::Number(t)) => Rstr::from(t.as_str()),
                Some(Json::Bool(b)) => Rstr::from(if *b { "true" } else { "false" }),
                _ => Rstr::na(),
            })
            .collect();
        v.into_robj()
    };
    let has_text = cells.iter().any(|c| matches!(c, Some(Json::Str(_))));
    match kind {
        _ if has_text => texts(),
        "int" => {
            let ints: Option<Vec<Rint>> = cells
                .iter()
                .map(|c| match number(c) {
                    Some(t) => r_int(t).map(Rint::from),
                    None => Some(Rint::na()),
                })
                .collect();
            match ints {
                Some(v) => v.into_robj(),
                None => doubles(),
            }
        }
        "float" => doubles(),
        _ => texts(),
    }
}

/// A `metrics-1` table (`columns`, `types`, the rows under `rows_key`,
/// `non_finite`) as a data.frame with one column per key; attribute
/// `types` holds the table's `types`.
fn table_df(table: &Json, rows_key: &str) -> Robj {
    let names = strings(table.get("columns"));
    let kinds = strings(table.get("types"));
    let rows = table.get(rows_key).and_then(Json::as_array).unwrap_or(&[]);
    let special = non_finite(table.get("non_finite"));
    let values = names.iter().enumerate().map(|(i, name)| {
        let cells: Vec<Option<&Json>> = rows
            .iter()
            .map(|r| match r.get(name) {
                Some(Json::Null) | None => None,
                Some(v) => Some(v),
            })
            .collect();
        let cells_special: Vec<(usize, f64)> = special
            .iter()
            .filter(|(_, c, _)| c == name)
            .map(|(r, _, v)| (*r, *v))
            .collect();
        column(
            &cells,
            kinds.get(i).copied().unwrap_or("string"),
            &cells_special,
        )
    });
    let mut df = named_list(names.iter().copied(), values);
    let row_names: Vec<i32> = (1..=rows.len() as i32).collect();
    df.set_attrib("row.names", row_names).ok();
    df.set_class(["data.frame"]).ok();
    df.set_attrib("types", kinds).ok();
    df
}

/// A `metrics-1` document as a named list in the document's member order:
/// `metrics` a data.frame, `histogram` a data.frame with attribute
/// `key_class` (NULL without one), `more_classes` a list of documents,
/// every other member as [`json_to_robj`] gives it.
fn document(doc: &Json) -> Robj {
    let Json::Object(members) = doc else {
        return json_to_robj(doc);
    };
    let values = members
        .iter()
        .map(|(key, value)| match (key.as_str(), value) {
            ("metrics", Json::Array(_)) => table_df(doc, "metrics"),
            ("histogram", Json::Object(_)) => {
                let mut df = table_df(value, "rows");
                if let Some(class) = value.get("key_class").and_then(Json::as_str) {
                    df.set_attrib("key_class", class).ok();
                }
                df
            }
            ("more_classes", Json::Array(items)) => {
                List::from_values(items.iter().map(document)).into()
            }
            _ => json_to_robj(value),
        });
    named_list(members.iter().map(|(k, _)| k.as_str()), values)
}

fn is_document(value: &Json) -> bool {
    value.get("schema").and_then(Json::as_str) == Some("bammetrics.metrics/1")
}

/// `rows` of a reply: a document as [`document`]; the `[{path, metrics}]`
/// of `run_tool` a list of documents named by path; anything else as JSON.
fn rows_to_robj(rows: &Json) -> Robj {
    if is_document(rows) {
        return document(rows);
    }
    match rows {
        Json::Array(items)
            if !items.is_empty() && items.iter().all(|i| i.get("metrics").is_some()) =>
        {
            let names: Vec<&str> = items
                .iter()
                .map(|i| i.get("path").and_then(Json::as_str).unwrap_or(""))
                .collect();
            let docs = items.iter().map(|i| match i.get("metrics") {
                Some(m) if is_document(m) => document(m),
                Some(other) => json_to_robj(other),
                None => r!(NULL),
            });
            named_list(names, docs)
        }
        other => json_to_robj(other),
    }
}

/// A reply as `list(ok, exit_code, error, files, rows, stdout, log)`:
/// `files` a data.frame of `path` and `kind`, `error` NULL or
/// `list(kind, message)`. Attribute `json` holds the reply's JSON text.
fn reply_to_robj(reply: &Reply) -> Robj {
    let text = reply.to_json();
    let paths: Vec<&str> = reply.files.iter().map(|f| f.path.as_str()).collect();
    let kinds: Vec<&str> = reply.files.iter().map(|f| f.kind.as_str()).collect();
    let mut files = named_list(["path", "kind"], [r!(paths), r!(kinds)]);
    let row_names: Vec<i32> = (1..=reply.files.len() as i32).collect();
    files.set_attrib("row.names", row_names).ok();
    files.set_class(["data.frame"]).ok();
    let error = reply.error.as_ref().map_or(r!(NULL), |e| {
        named_list(
            ["kind", "message"],
            [r!(e.kind.name()), r!(e.message.as_str())],
        )
    });
    let rows = reply
        .rows
        .as_deref()
        .and_then(|t| Json::parse(t).ok())
        .map_or(r!(NULL), |rows| rows_to_robj(&rows));
    let stdout = reply.stdout.as_deref().map_or(r!(NULL), |s| r!(s));
    let log: Vec<&str> = reply.log.iter().map(String::as_str).collect();
    let mut out = named_list(
        ["ok", "exit_code", "error", "files", "rows", "stdout", "log"],
        [
            r!(reply.ok()),
            r!(i32::from(reply.exit_code)),
            error,
            files,
            rows,
            stdout,
            r!(log),
        ],
    );
    out.set_attrib("json", text.as_str()).ok();
    out
}

// ---- R to JSON ------------------------------------------------------------

fn quote(s: &str) -> String {
    Json::text(s).render_line()
}

/// A double as JSON: an integral value below 2^53 without a fraction.
fn double_text(v: f64) -> std::result::Result<String, String> {
    if !v.is_finite() {
        return Err(format!("{v} has no JSON form"));
    }
    Ok(if v.fract() == 0.0 && v.abs() < 9_007_199_254_740_992.0 {
        format!("{}", v as i64)
    } else {
        format!("{v}")
    })
}

/// Element `i` of an atomic vector as JSON; NA is `null`.
fn scalar(v: &Robj, i: usize) -> std::result::Result<String, String> {
    if let Some(mut s) = v.as_str_iter() {
        return Ok(s
            .nth(i)
            .filter(|t| !t.is_na())
            .map_or("null".to_owned(), quote));
    }
    if let Some(l) = v.as_logical_slice() {
        return Ok(if l[i].is_na() {
            "null".into()
        } else if l[i].is_true() {
            "true".into()
        } else {
            "false".into()
        });
    }
    if let Some(n) = v.as_integer_slice() {
        return Ok(if n[i] == i32::MIN {
            "null".into()
        } else {
            n[i].to_string()
        });
    }
    if let Some(n) = v.as_real_slice() {
        return if Rfloat::from(n[i]).is_na() {
            Ok("null".into())
        } else {
            double_text(n[i])
        };
    }
    Err(format!(
        "a value of R type {:?} has no JSON form",
        v.rtype()
    ))
}

/// An R value as JSON: a named list an object, an unnamed list an array,
/// a vector of length 1 a scalar, a longer one an array, `NULL` null. A
/// value wrapped in `I()` is an array whatever its length.
fn json_text(value: &Robj) -> std::result::Result<String, String> {
    if value.is_null() {
        return Ok("null".into());
    }
    let as_is = value.inherits("AsIs");
    if let Some(list) = value.as_list() {
        let named = list.names().is_some_and(|mut n| n.any(|n| !n.is_empty()));
        if named && !as_is {
            let mut members = Vec::new();
            for (k, v) in list.iter() {
                if k.is_empty() {
                    return Err("a list mixes named and unnamed members".into());
                }
                members.push(format!("{}:{}", quote(k), json_text(&v)?));
            }
            return Ok(format!("{{{}}}", members.join(",")));
        }
        // `setNames(list(), character(0))`: an empty object.
        if list.is_empty() && value.get_attrib("names").is_some() && !as_is {
            return Ok("{}".into());
        }
        let items: std::result::Result<Vec<String>, String> =
            list.iter().map(|(_, v)| json_text(&v)).collect();
        return Ok(format!("[{}]", items?.join(",")));
    }
    let n = value.len();
    if n == 1 && !as_is {
        scalar(value, 0)
    } else {
        let items: std::result::Result<Vec<String>, String> =
            (0..n).map(|i| scalar(value, i)).collect();
        Ok(format!("[{}]", items?.join(",")))
    }
}

// ---- jobs -----------------------------------------------------------------

/// The value of a job's external pointer: a share of the job.
struct Handle(ManuallyDrop<Arc<Job>>);

impl Drop for Handle {
    fn drop(&mut self) {
        // SAFETY: `drop` runs once and nothing reads the field after it.
        let share = unsafe { ManuallyDrop::take(&mut self.0) };
        // The last share releases the job: R's finalizer never joins the
        // call. Another holder (a canceller) drops its share on its own
        // thread.
        if let Some(job) = Arc::into_inner(share) {
            drop(job.release());
        }
    }
}

fn job_of(handle: &ExternalPtr<Handle>) -> Arc<Job> {
    Arc::clone(&handle.0)
}

/// The [`Call`] of a call name and its texts: `run_tool` takes the tool
/// and the options object, `chain` the source, the steps array and the
/// options object, `qc`, `check` and `report` the argument array,
/// `read_table` the path.
fn call_of(name: &str, texts: &[String]) -> std::result::Result<Call, String> {
    let text = |at: usize| {
        texts
            .get(at)
            .cloned()
            .ok_or_else(|| format!("{name} takes argument {} as a text", at + 1))
    };
    Ok(match name {
        "version" => Call::Version,
        "tools" => Call::Tools,
        "run_tool" => Call::RunTool {
            tool: text(0)?,
            args: text(1).unwrap_or_else(|_| "{}".into()),
        },
        "chain" => Call::Chain {
            source: text(0)?,
            steps: text(1)?,
            options: text(2).unwrap_or_else(|_| "{}".into()),
        },
        "qc" => Call::Qc { args: text(0)? },
        "check" => Call::Check { args: text(0)? },
        "report" => Call::Report { args: text(0)? },
        "read_table" => Call::ReadTable { path: text(0)? },
        other => {
            return Err(format!(
                "{other} is not a call (version, tools, run_tool, chain, qc, check, report, \
                 read_table)"
            ));
        }
    })
}

/// Start a call; the job handle, class `bm_job`.
#[extendr]
fn bm_start_(name: &str, texts: Vec<String>) -> extendr_api::Result<Robj> {
    let call = call_of(name, &texts).map_err(|e| Error::Other(format!("bammetrics: {e}")))?;
    let mut ptr = ExternalPtr::new(Handle(ManuallyDrop::new(Arc::new(Job::start(call)))));
    ptr.set_attrib("class", "bm_job")?;
    Ok(ptr.into())
}

/// Set the job's cancel flag; never blocks.
#[extendr]
fn bm_cancel_(job: ExternalPtr<Handle>) {
    job.0.cancel();
}

/// Cancel the job from a thread of its own after `millis`: the second
/// thread of the cancel tests. The thread holds a share of the job, so the
/// job outlives R's handle until the thread ends.
#[extendr]
fn bm_cancel_after_(job: ExternalPtr<Handle>, millis: i32) {
    let job = job_of(&job);
    let millis = u64::try_from(millis).unwrap_or(0);
    std::thread::spawn(move || {
        std::thread::sleep(Duration::from_millis(millis));
        job.cancel();
    });
}

/// The number of shares of the job (R's handle and any canceller).
#[extendr]
fn bm_holders_(job: ExternalPtr<Handle>) -> i32 {
    i32::try_from(Arc::strong_count(&job.0)).unwrap_or(i32::MAX)
}

/// True once the call returned.
#[extendr]
fn bm_finished_(job: ExternalPtr<Handle>) -> bool {
    job.0.is_finished()
}

unsafe extern "C" {
    fn R_ToplevelExec(fun: extern "C" fn(*mut c_void), data: *mut c_void) -> i32;
    fn R_CheckUserInterrupt();
}

extern "C" fn check_interrupt(_: *mut c_void) {
    // SAFETY: runs inside R_ToplevelExec on the R thread; an interrupt
    // jumps to the end of that call, past no Rust frame.
    unsafe { R_CheckUserInterrupt() };
}

/// True when R has an interrupt pending; the interrupt is taken.
fn interrupted() -> bool {
    // SAFETY: on the R thread (extendr calls run there); R_ToplevelExec
    // returns FALSE (0) when the callback jumped.
    let completed = unsafe { R_ToplevelExec(check_interrupt, std::ptr::null_mut()) };
    completed == 0
}

/// Wait for the job's reply on the R thread, 50 ms at a time. With
/// `interruptible`, an R interrupt cancels the job and the wait goes on.
/// Attribute `interrupted` says whether one came.
#[extendr]
fn bm_wait_(job: ExternalPtr<Handle>, interruptible: bool) -> Robj {
    let job = job_of(&job);
    let mut seen = false;
    let reply = loop {
        if let Some(reply) = job.wait_timeout(POLL) {
            break reply;
        }
        if interruptible && !seen && interrupted() {
            seen = true;
            job.cancel();
        }
    };
    let mut out = reply_to_robj(&reply);
    out.set_attrib("interrupted", seen).ok();
    out
}

// ---- helpers for the R code and the tests ---------------------------------

/// An R value as JSON text; on a value with no JSON form, NA with
/// attribute `error`.
#[extendr]
fn bm_json_(x: Robj) -> Robj {
    match json_text(&x) {
        Ok(text) => r!(text),
        Err(e) => {
            let mut out = r!(Rstr::na());
            out.set_attrib("error", e).ok();
            out
        }
    }
}

/// A `metrics-1` JSON text as the list `bm_read_table` returns.
#[extendr]
fn bm_document_(text: &str) -> extendr_api::Result<Robj> {
    let json = Json::parse(text).map_err(|e| Error::Other(format!("bammetrics: not JSON: {e}")))?;
    Ok(rows_to_robj(&json))
}

/// True when the `rows` of a reply's JSON text equal `text` as parsed JSON.
#[extendr]
fn bm_rows_equal_(reply_json: &str, text: &str) -> bool {
    let rows = Json::parse(reply_json)
        .ok()
        .and_then(|r| r.get("rows").cloned());
    rows.is_some() && rows == Json::parse(text).ok()
}

extendr_module! {
    mod bammetrics;
    fn bm_start_;
    fn bm_cancel_;
    fn bm_cancel_after_;
    fn bm_holders_;
    fn bm_finished_;
    fn bm_wait_;
    fn bm_json_;
    fn bm_document_;
    fn bm_rows_equal_;
}
