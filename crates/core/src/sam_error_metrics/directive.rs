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
//! Every one of Picard's 32 stratifier names parses here with its suffix,
//! so the duplicate check runs over Picard's whole list (the 26 defaults
//! included). Only once the list has passed is a directive that names one
//! of the 27 stratifiers of wave W33 refused.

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

/// Picard's 32 stratifiers in declaration order: name, suffix, and the
/// stratifier, `None` for the 21 not yet ported.
const STRATIFIERS: [(&str, &str, Option<Stratifier>); 32] = [
    ("ALL", "all", Some(Stratifier::All)),
    ("GC_CONTENT", "gc", None),
    (
        "READ_ORDINALITY",
        "read_ordinality",
        Some(Stratifier::ReadOrdinality),
    ),
    ("READ_BASE", "read_base", None),
    ("READ_DIRECTION", "read_direction", None),
    ("PAIR_ORIENTATION", "pair_orientation", None),
    (
        "PAIR_PROPERNESS",
        "pair_proper",
        Some(Stratifier::PairProperness),
    ),
    (
        "REFERENCE_BASE",
        "ref_base",
        Some(Stratifier::ReferenceBase),
    ),
    ("PRE_DINUC", "pre_dinuc", None),
    ("POST_DINUC", "post_dinuc", None),
    ("HOMOPOLYMER_LENGTH", "homopolymer_length", None),
    ("HOMOPOLYMER", "homopolymer_and_following_ref_base", None),
    (
        "BINNED_HOMOPOLYMER",
        "binned_length_homopolymer_and_following_ref_base",
        None,
    ),
    ("FLOWCELL_TILE", "tile", None),
    ("FLOWCELL_Y", "y", None),
    ("FLOWCELL_X", "x", None),
    ("READ_GROUP", "read_group", Some(Stratifier::ReadGroup)),
    ("CYCLE", "cycle", Some(Stratifier::Cycle)),
    ("BINNED_CYCLE", "binned_cycle", None),
    ("SOFT_CLIPS", "softclipped_bases", None),
    (
        "INSERT_LENGTH",
        "insert_length",
        Some(Stratifier::InsertLength),
    ),
    (
        "BASE_QUALITY",
        "base_quality",
        Some(Stratifier::BaseQuality),
    ),
    (
        "MAPPING_QUALITY",
        "mapping_quality",
        Some(Stratifier::MappingQuality),
    ),
    (
        "MISMATCHES_IN_READ",
        "mismatches_in_read",
        Some(Stratifier::MismatchesInRead),
    ),
    ("ONE_BASE_PADDED_CONTEXT", "one_base_padded_context", None),
    ("TWO_BASE_PADDED_CONTEXT", "two_base_padded_context", None),
    ("CONSENSUS", "consensus", Some(Stratifier::Consensus)),
    ("NS_IN_READ", "ns_in_read", None),
    ("INSERTIONS_IN_READ", "cigar_elements_I_in_read", None),
    ("DELETIONS_IN_READ", "cigar_elements_D_in_read", None),
    ("INDELS_IN_READ", "indels_in_read", None),
    ("INDEL_LENGTH", "indel_length", None),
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

/// A directive as Picard parses it: every stratifier named, W33 ones by
/// name only.
struct Parsed {
    error: ErrorType,
    /// Each term: its name and suffix, and the W32 stratifier when there is
    /// one.
    terms: Vec<(&'static str, &'static str, Option<Stratifier>)>,
}

impl Parsed {
    fn suffix(&self) -> String {
        let stratifier = if self.terms.is_empty() {
            "all".to_owned()
        } else {
            let parts: Vec<&str> = self.terms.iter().map(|t| t.1).collect();
            parts.join("_and_")
        };
        format!("{}_by_{stratifier}", self.error.suffix())
    }

    /// The W32 directive, or the refusal of the first W33 name.
    fn ready(self) -> Result<Directive> {
        let mut fold = Vec::with_capacity(self.terms.len());
        for (name, _, stratifier) in self.terms {
            let Some(stratifier) = stratifier else {
                return Err(Error::Metric(format!(
                    "CollectSamErrorMetrics: stratifier {name} arrives in wave W33"
                )));
            };
            fold.push(stratifier);
        }
        Ok(Directive {
            error: self.error,
            fold: Fold(fold),
        })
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

/// `parseDirective` without the W33 refusal.
fn parse_terms(text: &str) -> Result<Parsed> {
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
    let mut terms = Vec::with_capacity(units.len() - 1);
    for unit in &units[1..] {
        let name = trim(unit);
        let term = STRATIFIERS
            .iter()
            .find(|(n, _, _)| *n == name)
            .ok_or_else(|| {
                illegal(format!(
                    "No enum constant picard.sam.SamErrorMetric.ReadBaseStratification.Stratifier.{name}"
                ))
            })?;
        terms.push(*term);
    }
    Ok(Parsed {
        error: error_type(trim(units[0]))?,
        terms,
    })
}

/// One directive: Picard's parse, then the W33 refusal.
pub fn parse(text: &str) -> Result<Directive> {
    parse_terms(text)?.ready()
}

/// `getAggregatorList`: every directive parsed and its suffix checked in
/// order, then the first W33 stratifier refused.
pub fn parse_all<S: AsRef<str>>(texts: &[S]) -> Result<Vec<Directive>> {
    let mut parsed: Vec<Parsed> = Vec::with_capacity(texts.len());
    let mut suffixes: Vec<String> = Vec::with_capacity(texts.len());
    for text in texts {
        let directive = parse_terms(text.as_ref())?;
        let suffix = directive.suffix();
        if suffixes.contains(&suffix) {
            return Err(illegal(format!(
                "Duplicated suffix ({suffix}) found in aggregator class \
                 picard.sam.SamErrorMetric.BaseErrorAggregation."
            )));
        }
        suffixes.push(suffix);
        parsed.push(directive);
    }
    parsed.into_iter().map(Parsed::ready).collect()
}
