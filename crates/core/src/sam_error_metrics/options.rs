//! The options of Picard 3.5.0 `CollectSamErrorMetrics` (lines 121 to 218)
//! and `customCommandLineValidation` (lines 257 to 300).
//!
//! Every validation message is collected, in Picard's order, and the run
//! fails once with all of them, one per line:
//! - `ERROR_VALUE is a fake argument that is only there to show what are the
//!   different Error aggregation options. Please use it within the
//!   ERROR_METRICS argument.`
//! - `STRATIFIER_VALUE is a fake argument that is only there to show what
//!   are the different Stratification options. Please use it within the
//!   STRATIFIER_VALUE argument.` (Picard's text names `STRATIFIER_VALUE`
//!   twice.)
//! - `MIN_MAPPING_Q must be non-negative. found value: N`, the same for
//!   `MIN_BASE_Q`, `MAX_LOCI` and `LONG_HOMOPOLYMER`.
//! - `PRIOR_Q must be 2 or more. found value: N`, for a value below 0.
//! - `PROBABILITY must be between 0 and 1. found value: X`, `X` as
//!   `Double.toString` prints it.
//!
//! One refusal of this port follows them: `PRIOR_Q must be 100 or less.
//! found value: N` (Picard walks the whole input, then fails writing the
//! first file with `ArrayIndexOutOfBoundsException`). `LONG_HOMOPOLYMER`
//! and `LOCATION_BIN_SIZE` go to the stratifiers
//! ([`super::stratify::Context`]); `FILE_EXTENSION` is appended to every
//! file name as given. Then `getAggregatorList` parses `ERROR_METRICS`
//! ([`super::directive::parse_all`]).

use std::path::{Path, PathBuf};

use crate::error::{Error, Result};
use crate::java::{double_to_string, parse_double, parse_integer};
use crate::registry::Invocation;

use super::Settings;
use super::directive::{DEFAULTS, Directive, parse_all};
use crate::variant_calling_metrics::output_path;

/// The parsed options of one run.
#[derive(Clone, Debug)]
pub struct Options {
    /// `OUTPUT`: the prefix of every file.
    pub prefix: PathBuf,
    /// `FILE_EXTENSION`: appended to every file name as given.
    pub file_extension: String,
    pub settings: Settings,
    pub directives: Vec<Directive>,
}

/// A Java `int` (`bits` 32) or `long` (64) option.
fn integer(inv: &Invocation, name: &str, default: i64, bits: u32) -> Result<i64> {
    inv.get(name).map_or(Ok(default), |text| {
        parse_integer(text, bits)
            .map_err(|message| Error::Usage(format!("Argument '{name}': {message}")))
    })
}

/// A value of an option whose only use is to show its values.
fn given(inv: &Invocation, name: &str) -> bool {
    inv.get(name).is_some_and(|v| v != "null")
}

impl Options {
    /// The options of `inv`, each validation message collected.
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let prefix = inv
            .output
            .clone()
            .ok_or_else(|| Error::Usage("Option 'OUTPUT' is required.".to_owned()))?;
        let reference = inv
            .get("REFERENCE_SEQUENCE")
            .map(PathBuf::from)
            .ok_or_else(|| Error::Usage("Option 'REFERENCE_SEQUENCE' is required.".to_owned()))?;
        let min_mapping_quality = integer(inv, "MIN_MAPPING_Q", 20, 32)?;
        let min_base_quality = integer(inv, "MIN_BASE_Q", 20, 32)?;
        let prior_q = integer(inv, "PRIOR_Q", 30, 32)?;
        let max_loci = integer(inv, "MAX_LOCI", 0, 64)?;
        let long_homopolymer = integer(inv, "LONG_HOMOPOLYMER", 6, 32)?;
        let location_bin_size = integer(inv, "LOCATION_BIN_SIZE", 2500, 32)?;
        integer(inv, "PROGRESS_STEP_INTERVAL", 100_000, 32)?;
        let probability = match inv.get("PROBABILITY") {
            None => 1.0,
            Some(text) => parse_double(text)
                .map_err(|message| Error::Usage(format!("Argument 'PROBABILITY': {message}")))?,
        };
        let interval_iterator = inv.flag("INTERVAL_ITERATOR", false)?;

        let mut errors: Vec<String> = Vec::new();
        if given(inv, "ERROR_VALUE") {
            errors.push(
                "ERROR_VALUE is a fake argument that is only there to show what are the different \
                 Error aggregation options. Please use it within the ERROR_METRICS argument."
                    .to_owned(),
            );
        }
        if given(inv, "STRATIFIER_VALUE") {
            errors.push(
                "STRATIFIER_VALUE is a fake argument that is only there to show what are the \
                 different Stratification options. Please use it within the STRATIFIER_VALUE \
                 argument."
                    .to_owned(),
            );
        }
        for (name, value) in [
            ("MIN_MAPPING_Q", min_mapping_quality),
            ("MIN_BASE_Q", min_base_quality),
        ] {
            if value < 0 {
                errors.push(format!("{name} must be non-negative. found value: {value}"));
            }
        }
        if prior_q < 0 {
            errors.push(format!("PRIOR_Q must be 2 or more. found value: {prior_q}"));
        }
        for (name, value) in [
            ("MAX_LOCI", max_loci),
            ("LONG_HOMOPOLYMER", long_homopolymer),
        ] {
            if value < 0 {
                errors.push(format!("{name} must be non-negative. found value: {value}"));
            }
        }
        if probability < 0.0 || probability > 1.0 {
            errors.push(format!(
                "PROBABILITY must be between 0 and 1. found value: {}",
                double_to_string(probability)
            ));
        }
        if prior_q > 100 {
            errors.push(format!(
                "PRIOR_Q must be 100 or less. found value: {prior_q}"
            ));
        }
        if !errors.is_empty() {
            return Err(Error::Usage(errors.join("\n")));
        }

        let texts = inv.list(
            "ERROR_METRICS",
            DEFAULTS.iter().map(|d| (*d).to_owned()).collect(),
            |text| Ok(text.to_owned()),
        )?;
        let directives = parse_all(&texts)?;
        Ok(Self {
            prefix,
            file_extension: inv.get("FILE_EXTENSION").unwrap_or_default().to_owned(),
            settings: Settings {
                reference,
                vcf: inv.get("VCF").map(PathBuf::from),
                intervals: inv.all("INTERVALS").iter().map(PathBuf::from).collect(),
                min_mapping_quality: min_mapping_quality as i32,
                min_base_quality: min_base_quality as i32,
                prior_q: prior_q as u32,
                max_loci,
                probability,
                interval_iterator,
                long_homopolymer: long_homopolymer as i32,
                location_bin_size: location_bin_size as i32,
            },
            directives,
        })
    }

    /// `OUTPUT.<suffix><FILE_EXTENSION>`: the file of each directive, in
    /// directive order.
    pub fn targets(&self) -> Vec<PathBuf> {
        self.directives
            .iter()
            .map(|d| {
                output_path(
                    &self.prefix,
                    &format!("{}{}", d.suffix(), self.file_extension),
                )
            })
            .collect()
    }

    /// The files `doWork` checks with `IOUtil.assertFileIsReadable` before
    /// the read: `INPUT`, `VCF`, `REFERENCE_SEQUENCE`, each `INTERVALS`.
    pub fn readable<'a>(&'a self, input: &'a Path) -> Vec<&'a Path> {
        let mut paths = vec![input];
        paths.extend(self.settings.vcf.as_deref());
        paths.push(&self.settings.reference);
        paths.extend(self.settings.intervals.iter().map(PathBuf::as_path));
        paths
    }
}
