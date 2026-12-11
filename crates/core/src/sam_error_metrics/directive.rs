//! The `ERROR_METRICS` directives of Picard 3.5.0 `CollectSamErrorMetrics`.
//!
//! `getAggregatorList` (lines 728 to 744) parses each directive in order
//! and fails on the first suffix seen twice:
//! `java.lang.IllegalArgumentException: Duplicated suffix (<suffix>) found
//! in aggregator class picard.sam.SamErrorMetric.BaseErrorAggregation.`
//!
//! `parseDirective` (lines 788 to 821): `ParsingUtils.split(directive,
//! new String[34], ':', false)` (htsjdk 5.0.0, lines 235 to 273), then
//! - more than 33 terms (`MAX_DIRECTIVES`, the 32 stratifiers plus one):
//!   `Cannot parse more than the number of different stratifiers plus one
//!   (33) terms in a single directive. (What are you trying to do?)`;
//! - no term (the text `:`): `Found no directives at all. Cannot process.`;
//! - each stratifier term trimmed (`String.trim`) and `Stratifier.valueOf`,
//!   case-sensitive, before the head: `No enum constant
//!   picard.sam.SamErrorMetric.ReadBaseStratification.Stratifier.<NAME>`;
//! - then the head trimmed and `ErrorType.valueOf`: `No enum constant
//!   picard.sam.SamErrorMetric.ErrorType.<NAME>`.
//!
//! [`default_suffixes`] gives the file name endings of the 26 defaults.

use crate::error::{Error, Result};
use crate::java::trim;

use super::calculators::ErrorType;
use super::stratify::{Fold, Stratifier};

/// The default `ERROR_METRICS` of Picard 3.5.0.
pub const DEFAULTS: [&str; 26] = [
    "ERROR",
    "ERROR:BASE_QUALITY",
    "ERROR:INSERT_LENGTH",
    "ERROR:GC_CONTENT",
    "ERROR:READ_DIRECTION",
    "ERROR:PAIR_ORIENTATION",
    "ERROR:HOMOPOLYMER",
    "ERROR:BINNED_HOMOPOLYMER",
    "ERROR:CYCLE",
    "ERROR:READ_ORDINALITY",
    "ERROR:READ_ORDINALITY:CYCLE",
    "ERROR:READ_ORDINALITY:HOMOPOLYMER",
    "ERROR:READ_ORDINALITY:GC_CONTENT",
    "ERROR:READ_ORDINALITY:PRE_DINUC",
    "ERROR:MAPPING_QUALITY",
    "ERROR:READ_GROUP",
    "ERROR:MISMATCHES_IN_READ",
    "ERROR:ONE_BASE_PADDED_CONTEXT",
    "OVERLAPPING_ERROR",
    "OVERLAPPING_ERROR:BASE_QUALITY",
    "OVERLAPPING_ERROR:INSERT_LENGTH",
    "OVERLAPPING_ERROR:READ_ORDINALITY",
    "OVERLAPPING_ERROR:READ_ORDINALITY:CYCLE",
    "OVERLAPPING_ERROR:READ_ORDINALITY:HOMOPOLYMER",
    "OVERLAPPING_ERROR:READ_ORDINALITY:GC_CONTENT",
    "INDEL_ERROR",
];

/// `Stratifier.values().length + 1`.
const MAX_DIRECTIVES: usize = 33;

/// Picard's 32 stratifiers in declaration order, by name.
const STRATIFIERS: [(&str, Stratifier); 32] = [
    ("ALL", Stratifier::All),
    ("GC_CONTENT", Stratifier::GcContent),
    ("READ_ORDINALITY", Stratifier::ReadOrdinality),
    ("READ_BASE", Stratifier::ReadBase),
    ("READ_DIRECTION", Stratifier::ReadDirection),
    ("PAIR_ORIENTATION", Stratifier::PairOrientation),
    ("PAIR_PROPERNESS", Stratifier::PairProperness),
    ("REFERENCE_BASE", Stratifier::ReferenceBase),
    ("PRE_DINUC", Stratifier::PreDinuc),
    ("POST_DINUC", Stratifier::PostDinuc),
    ("HOMOPOLYMER_LENGTH", Stratifier::HomopolymerLength),
    ("HOMOPOLYMER", Stratifier::Homopolymer),
    ("BINNED_HOMOPOLYMER", Stratifier::BinnedHomopolymer),
    ("FLOWCELL_TILE", Stratifier::FlowcellTile),
    ("FLOWCELL_Y", Stratifier::FlowcellY),
    ("FLOWCELL_X", Stratifier::FlowcellX),
    ("READ_GROUP", Stratifier::ReadGroup),
    ("CYCLE", Stratifier::Cycle),
    ("BINNED_CYCLE", Stratifier::BinnedCycle),
    ("SOFT_CLIPS", Stratifier::SoftClips),
    ("INSERT_LENGTH", Stratifier::InsertLength),
    ("BASE_QUALITY", Stratifier::BaseQuality),
    ("MAPPING_QUALITY", Stratifier::MappingQuality),
    ("MISMATCHES_IN_READ", Stratifier::MismatchesInRead),
    ("ONE_BASE_PADDED_CONTEXT", Stratifier::OneBasePaddedContext),
    ("TWO_BASE_PADDED_CONTEXT", Stratifier::TwoBasePaddedContext),
    ("CONSENSUS", Stratifier::Consensus),
    ("NS_IN_READ", Stratifier::NsInRead),
    ("INSERTIONS_IN_READ", Stratifier::InsertionsInRead),
    ("DELETIONS_IN_READ", Stratifier::DeletionsInRead),
    ("INDELS_IN_READ", Stratifier::IndelsInRead),
    ("INDEL_LENGTH", Stratifier::IndelLength),
];

/// One parsed directive: the calculator and the stratifiers.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Directive {
    pub error: ErrorType,
    pub fold: Fold,
}

impl Directive {
    /// `BaseErrorAggregation.getSuffix`: `<error>_by_<stratifier>`.
    pub fn suffix(&self) -> String {
        format!("{}_by_{}", self.error.suffix(), self.fold.suffix())
    }
}

/// htsjdk `ParsingUtils.split(text, tokens, delim, false)` with
/// `tokens.length` slots: the tokens it stores.
fn split(text: &str, slots: usize, delim: char) -> Vec<&str> {
    let mut start = 0;
    if text.starts_with(delim) {
        if text.len() == 1 {
            return Vec::new();
        }
        start = 1;
    }
    let find = |from: usize| text[from..].find(delim).map(|i| i + from);
    let mut tokens = Vec::new();
    let mut end = find(start);
    while let Some(at) = end
        && tokens.len() < slots
    {
        tokens.push(&text[start..at]);
        start = at + 1;
        end = find(start);
    }
    if tokens.len() < slots {
        tokens.push(&text[start..]);
    }
    tokens
}

fn illegal(message: String) -> Error {
    Error::Metric(format!("java.lang.IllegalArgumentException: {message}"))
}

fn error_type(name: &str) -> Result<ErrorType> {
    match name {
        "ERROR" => Ok(ErrorType::Error),
        "OVERLAPPING_ERROR" => Ok(ErrorType::OverlappingError),
        "INDEL_ERROR" => Ok(ErrorType::IndelError),
        _ => Err(illegal(format!(
            "No enum constant picard.sam.SamErrorMetric.ErrorType.{name}"
        ))),
    }
}

/// `parseDirective`.
pub fn parse(text: &str) -> Result<Directive> {
    let units = split(text, MAX_DIRECTIVES + 1, ':');
    if units.len() > MAX_DIRECTIVES {
        return Err(illegal(format!(
            "Cannot parse more than the number of different stratifiers plus one ({MAX_DIRECTIVES}) \
             terms in a single directive. (What are you trying to do?)"
        )));
    }
    if units.is_empty() {
        return Err(illegal(
            "Found no directives at all. Cannot process.".to_owned(),
        ));
    }
    let mut fold = Vec::with_capacity(units.len() - 1);
    for unit in &units[1..] {
        let name = trim(unit);
        let (_, stratifier) = STRATIFIERS
            .iter()
            .find(|(n, _)| *n == name)
            .ok_or_else(|| {
                illegal(format!(
                    "No enum constant picard.sam.SamErrorMetric.ReadBaseStratification.Stratifier.{name}"
                ))
            })?;
        fold.push(*stratifier);
    }
    Ok(Directive {
        error: error_type(trim(units[0]))?,
        fold: Fold(fold),
    })
}

/// `getAggregatorList`: every directive parsed and its suffix checked in
/// order.
pub fn parse_all<S: AsRef<str>>(texts: &[S]) -> Result<Vec<Directive>> {
    let mut directives: Vec<Directive> = Vec::with_capacity(texts.len());
    let mut suffixes: Vec<String> = Vec::with_capacity(texts.len());
    for text in texts {
        let directive = parse(text.as_ref())?;
        let suffix = directive.suffix();
        if suffixes.contains(&suffix) {
            return Err(illegal(format!(
                "Duplicated suffix ({suffix}) found in aggregator class \
                 picard.sam.SamErrorMetric.BaseErrorAggregation."
            )));
        }
        suffixes.push(suffix);
        directives.push(directive);
    }
    Ok(directives)
}

/// The file name endings of the 26 defaults after `OUTPUT`, dotted as
/// `Verb::extensions` lists them: `.error_by_all` first.
pub fn default_suffixes() -> Vec<String> {
    DEFAULTS
        .iter()
        .filter_map(|d| parse(d).ok())
        .map(|d| format!(".{}", d.suffix()))
        .collect()
}
