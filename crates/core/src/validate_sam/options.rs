//! The options of `ValidateSamFile` that waves W29 and W30 read (rulings R16
//! and R23), parsed from an [`Invocation`] of [`super::TOOL`] so W31's
//! registry row reuses them.

use std::path::PathBuf;

use super::report::Mode;
use super::types::Type;
use crate::registry::Invocation;
use crate::{Error, Result};

/// The keys whose checks arrive in a later wave: given, the run stops with a
/// usage error, so a report never looks checked for what was not checked.
const LATER: &[(&str, &str)] = &[
    ("VALIDATE_INDEX", "W31 (index checks)"),
    ("INDEX_VALIDATION_STRINGENCY", "W31 (index checks)"),
];

/// `MAX_OUTPUT`'s default.
const MAX_OUTPUT: i32 = 100;

/// A parsed `ValidateSamFile` command line.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Options {
    pub input: PathBuf,
    /// The report file; standard output without one.
    pub output: Option<PathBuf>,
    /// `MODE`, with `MAX_OUTPUT` for `VERBOSE`.
    pub mode: Mode,
    /// `IGNORE`: types dropped uncounted.
    pub ignore: Vec<Type>,
    pub ignore_warnings: bool,
    /// `SKIP_MATE_VALIDATION`: no pair map; the mate CIGAR checks still run.
    pub skip_mate_validation: bool,
    /// `TMP_DIR`: where the pair map of a coordinate-sorted file spills.
    pub tmp_dirs: Vec<PathBuf>,
    /// `REFERENCE_SEQUENCE`: the FASTA the NM tags are checked against.
    pub reference: Option<PathBuf>,
    /// `IS_BISULFITE_SEQUENCED`: the NM check forgives bisulfite conversion.
    pub bisulfite: bool,
}

impl Options {
    /// The options of `inv`. A key of [`LATER`], a `MODE` or `IGNORE` value
    /// Barclay does not parse, and a `MAX_OUTPUT` that is no Java `int` are
    /// usage errors.
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        for (key, wave) in LATER {
            if inv.get(key).is_some() {
                return Err(Error::Usage(format!("{key} takes effect in {wave}")));
            }
        }
        let max_output = match inv.get("MAX_OUTPUT") {
            None => MAX_OUTPUT,
            Some(text) => crate::java::parse_integer(text, 32)
                .ok()
                .and_then(|value| i32::try_from(value).ok())
                .ok_or_else(|| Error::Usage(format!("MAX_OUTPUT={text}: not a Java int")))?,
        };
        let mode = match inv.get("MODE") {
            None | Some("VERBOSE") => Mode::Verbose { max_output },
            Some("SUMMARY") => Mode::Summary,
            Some(other) => {
                return Err(Error::Usage(format!(
                    "'{other}' is not a valid value for Mode."
                )));
            }
        };
        let ignore = inv.list("IGNORE", Vec::new(), |text| {
            Type::parse(text)
                .ok_or_else(|| Error::Usage(format!("'{text}' is not a valid value for Type.")))
        })?;
        let tmp_dirs = inv.list("TMP_DIR", Vec::new(), |text| Ok(PathBuf::from(text)))?;
        Ok(Self {
            input: inv.input.clone(),
            output: inv.output.clone(),
            mode,
            ignore,
            ignore_warnings: inv.flag("IGNORE_WARNINGS", false)?,
            skip_mate_validation: inv.flag("SKIP_MATE_VALIDATION", false)?,
            tmp_dirs,
            reference: inv.get("REFERENCE_SEQUENCE").map(PathBuf::from),
            bisulfite: inv.flag("IS_BISULFITE_SEQUENCED", false)?,
        })
    }
}
