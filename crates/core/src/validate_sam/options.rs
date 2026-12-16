//! The options of `ValidateSamFile` (waves W29 to W31, rulings R16, R23 and
//! R34), parsed from an [`Invocation`] of [`super::TOOL`] so W31's
//! registry row reuses them.

use std::path::PathBuf;

use super::report::Mode;
use super::types::Type;
use crate::registry::Invocation;
use crate::{Error, Result};

/// `BAMIndexValidator.IndexValidationStringency`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IndexStringency {
    Exhaustive,
    LessExhaustive,
    None,
}

impl IndexStringency {
    fn parse(text: &str) -> Option<Self> {
        Some(match text {
            "EXHAUSTIVE" => Self::Exhaustive,
            "LESS_EXHAUSTIVE" => Self::LessExhaustive,
            "NONE" => Self::None,
            _ => return None,
        })
    }

    fn name(self) -> &'static str {
        match self {
            Self::Exhaustive => "EXHAUSTIVE",
            Self::LessExhaustive => "LESS_EXHAUSTIVE",
            Self::None => "NONE",
        }
    }
}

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
    /// `VALIDATE_INDEX` (default true). `doWork` sets it false for SAM text
    /// and CRAM, and passes `EXHAUSTIVE` whenever it is true.
    pub validate_index: bool,
    /// `INDEX_VALIDATION_STRINGENCY` (default `EXHAUSTIVE`): read only by
    /// the consistency check.
    pub index_stringency: IndexStringency,
}

impl Options {
    /// The options of `inv`. A `MODE`, `IGNORE` or
    /// `INDEX_VALIDATION_STRINGENCY` value Barclay does not parse, a
    /// `MAX_OUTPUT` that is no Java `int`, and an index pair
    /// `customCommandLineValidation` refuses are usage errors.
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let validate_index = inv.flag("VALIDATE_INDEX", true)?;
        let index_stringency = match inv.get("INDEX_VALIDATION_STRINGENCY") {
            None => IndexStringency::Exhaustive,
            Some(text) => IndexStringency::parse(text).ok_or_else(|| {
                Error::Usage(format!(
                    "'{text}' is not a valid value for IndexValidationStringency."
                ))
            })?,
        };
        // `customCommandLineValidation` (ValidateSamFile 299 to 305).
        let consistent = matches!(
            (validate_index, index_stringency),
            (
                true,
                IndexStringency::Exhaustive | IndexStringency::LessExhaustive
            ) | (false, IndexStringency::None)
        );
        if !consistent {
            return Err(Error::Usage(format!(
                "VALIDATE_INDEX and INDEX_VALIDATION_STRINGENCY must be consistent: \
                 VALIDATE_INDEX is {validate_index} and INDEX_VALIDATION_STRINGENCY is {}",
                index_stringency.name()
            )));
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
            validate_index,
            index_stringency,
        })
    }
}
