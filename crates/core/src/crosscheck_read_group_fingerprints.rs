//! Picard 3.5.0 `CrosscheckReadGroupFingerprints`, the deprecated subclass
//! of `CrosscheckFingerprints`: the same option table plus
//! `CROSSCHECK_SAMPLES`, `CROSSCHECK_LIBRARIES` and
//! `EXPECT_ALL_READ_GROUPS_TO_MATCH`.
//!
//! The parser checks the subclass's mutex first (its options come first in
//! Picard's list), then the parent's. `customCommandLineValidation`
//! collects three sentences (a `CROSSCHECK_BY` other than `READGROUP`, a
//! `MATRIX_OUTPUT`, a `SECOND_INPUT`), printed one after the other; when it
//! finds none the parent's checks run. `doWork` copies
//! `EXPECT_ALL_READ_GROUPS_TO_MATCH` into `EXPECT_ALL_GROUPS_TO_MATCH`, and
//! with `CROSSCHECK_LIBRARIES` (which wins) or `CROSSCHECK_SAMPLES` groups by
//! `LIBRARY` or `SAMPLE` and writes the matrix as `OUTPUT`. Picard then
//! writes its metrics to `/dev/null`; bammetrics writes no metrics file and
//! never opens `/dev/null`. Without `OUTPUT` nothing is written.

use noodles::sam;

use crate::crosscheck_fingerprints::{self as parent, Hooks, OPTIONS, Options};
use crate::error::{Error, Result};
use crate::fingerprint::CrosscheckBy;
use crate::metric::ToolOutput;
use crate::pass::{self, Collector};
use crate::registry::{Invocation, Opt, Tool};

/// The verb, as a chain step names it.
const VERB: &str = "crosscheck-read-group-fingerprints";

/// The three rows of the subclass, in its declaration order.
const OWN: [Opt; 3] = [
    Opt::bool(
        &["CROSSCHECK_SAMPLES"],
        "Group by sample and write the sample by sample LOD matrix as OUTPUT, with no metrics \
         file (default false).",
    ),
    Opt::bool(
        &["CROSSCHECK_LIBRARIES"],
        "Group by library and write the library by library LOD matrix as OUTPUT, with no \
         metrics file; wins over CROSSCHECK_SAMPLES (default false).",
    ),
    Opt::bool(
        &["EXPECT_ALL_READ_GROUPS_TO_MATCH"],
        "Expect every pair of read groups to match, whatever their samples (default false). \
         Not with EXPECT_ALL_GROUPS_TO_MATCH.",
    ),
];

/// The subclass rows, then the parent's table.
const fn with_own<const N: usize>(own: [Opt; 3], rest: &[Opt]) -> [Opt; N] {
    let mut all = [own[0]; N];
    let mut i = 0;
    while i < N {
        all[i] = if i < 3 { own[i] } else { rest[i - 3] };
        i += 1;
    }
    all
}

const COUNT: usize = OPTIONS.len() + OWN.len();
const ALL_OPTIONS: [Opt; COUNT] = with_own(OWN, OPTIONS);

pub const TOOL: Tool = Tool {
    name: "CrosscheckReadGroupFingerprints",
    summary: "deprecated subclass of CrosscheckFingerprints, grouped by READGROUP: one \
              CrosscheckMetric row per pair of read groups; with CROSSCHECK_SAMPLES or \
              CROSSCHECK_LIBRARIES the LOD matrix of samples or libraries is the OUTPUT file \
              and no metrics file is written. The command line exits \
              EXIT_CODE_WHEN_NO_VALID_CHECKS (every LOD 0, no file) or EXIT_CODE_WHEN_MISMATCH \
              (after the files).",
    options: &ALL_OPTIONS,
    run: run_tool,
    collector: Some(collector),
    status: None,
};

/// A boolean the user set (any value but `null`).
fn set(inv: &Invocation, name: &str) -> bool {
    inv.given
        .iter()
        .any(|(key, value)| *key == name && value != "null")
}

/// The subclass's mutex.
fn mutex(inv: &Invocation) -> Result<()> {
    if set(inv, "EXPECT_ALL_READ_GROUPS_TO_MATCH") && set(inv, "EXPECT_ALL_GROUPS_TO_MATCH") {
        return Err(Error::Usage(
            "ERROR: Option 'EXPECT_ALL_READ_GROUPS_TO_MATCH' cannot be used in conjunction with \
             option(s) EXPECT_ALL_GROUPS_TO_MATCH"
                .to_owned(),
        ));
    }
    Ok(())
}

/// `customCommandLineValidation`: every problem, one sentence each.
fn validate(inv: &Invocation) -> Result<()> {
    let mut errors = Vec::new();
    let by = inv.get("CROSSCHECK_BY").unwrap_or("READGROUP");
    if by != CrosscheckBy::ReadGroup.name() {
        errors.push(format!(
            "When calling CrosscheckReadGroupFingerprints, please refrain from supplying a \
             CROSSCHECK_BY argument. (Found value {by}\nUse CrosscheckFingerprints if you \
             would like to do that."
        ));
    }
    if let Some(matrix) = inv.get("MATRIX_OUTPUT").filter(|v| *v != "null") {
        errors.push(format!(
            "When calling CrosscheckReadGroupFingerprints, please refrain from supplying a \
             MATRIX_OUTPUT argument.\n(Found value {matrix}\nUse CrosscheckFingerprints if you \
             would like to do that."
        ));
    }
    let seconds = inv.list("SECOND_INPUT", Vec::new(), |v| Ok(v.to_owned()))?;
    if !seconds.is_empty() {
        errors.push(format!(
            "When calling CrosscheckReadGroupFingerprints, please refrain from supplying a \
             SECOND_INPUT argument.\n(Found value [{}]\nUse CrosscheckFingerprints if you \
             would like to do that.",
            seconds.join(", ")
        ));
    }
    if errors.is_empty() {
        Ok(())
    } else {
        Err(Error::Usage(errors.join("\n")))
    }
}

/// The options as Picard parses them, then the changes of the subclass's
/// `doWork`.
pub fn options(inv: &Invocation) -> Result<Options> {
    let mut opts = Options::parse(inv, Some(Hooks { mutex, validate }))?;
    if inv.flag("EXPECT_ALL_READ_GROUPS_TO_MATCH", false)? {
        opts.expect_all = true;
    }
    let matrix_by = if inv.flag("CROSSCHECK_LIBRARIES", false)? {
        Some(CrosscheckBy::Library)
    } else if inv.flag("CROSSCHECK_SAMPLES", false)? {
        Some(CrosscheckBy::Sample)
    } else {
        None
    };
    match matrix_by {
        Some(by) => {
            opts.by = by;
            opts.matrix = opts.output.take();
            opts.matrix_as_output = true;
        }
        None => opts.by = CrosscheckBy::ReadGroup,
    }
    Ok(opts)
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let opts = options(inv)?;
    parent::run_with(inv, &opts)
}

/// The tool as a chain tap.
pub fn collector(inv: &Invocation, header: &sam::Header) -> Result<Box<dyn Collector>> {
    let opts = options(inv)?;
    parent::check_tap(inv, VERB)?;
    parent::check_threads(opts.threads)?;
    Ok(pass::boxed(parent::tap(inv, opts, header)?, Ok))
}

/// The checks of a chain step, before the first read.
pub fn check_step(inv: &Invocation) -> Result<()> {
    let opts = options(inv)?;
    parent::check_tap(inv, VERB)?;
    parent::check_threads(opts.threads).map(drop)
}
