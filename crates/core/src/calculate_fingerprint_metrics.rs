//! Picard 3.5.0 `CalculateFingerprintMetrics`: statistics of each
//! fingerprint on its own, one `FingerprintMetrics` row per read group,
//! library, sample or file of the SAM, BAM, CRAM and VCF inputs
//! (`CALCULATE_BY`), over the blocks of `HAPLOTYPE_MAP`.
//!
//! `doWork` in Picard's order: the parser's checks in command-line order
//! (`CALCULATE_BY`, `NUMBER_OF_SAMPLING`, `GENOTYPE_LOD_THRESHOLD`); each
//! `INPUT` readable (with `TEST_INPUT_READABILITY`; no list file is
//! unrolled, a name not ending `.bam`, `.sam` or `.cram` is a VCF);
//! `HAPLOTYPE_MAP` readable; `OUTPUT` writable; the map read; the files
//! fingerprinted at one thread into the first map of
//! [`crate::fingerprint::crosscheck::first_map`]; the fingerprints merged
//! by `CALCULATE_BY` without capping
//! ([`crate::fingerprint::crosscheck::merge_by_origins`]); one row per
//! merged fingerprint in the merged map's `HashMap` order
//! ([`metrics_row`]); the file written once at the end.
//!
//! Each row draws from its own `MersenneTwister(42)`: 100 random
//! permutations of the fingerprint ([`randomize`]) matched against it give
//! `DISCRIMINATORY_POWER`. `NUMBER_OF_SAMPLING` and
//! `GENOTYPE_LOD_THRESHOLD` are parsed and change nothing: javac inlines
//! Picard's `final` fields at 100 and 3.0. `NUM_HOM_ANY` is the het count,
//! as Picard prints it (`roundedHetVsHomCounts[1]`).
//!
//! Departures, each with a sentence and exit 1, no file: a chi-squared test
//! with an expected count of 0 (a fingerprint with no block, a map whose
//! blocks all have MAF 0), where Picard throws
//! `NotStrictlyPositiveException`; a CRAM `INPUT`, which Picard never gives
//! the reference (`Failure getting reference bases`). An `@RG` without
//! `SM` under `LENIENT` or `SILENT` runs with a null sample, as in Picard;
//! a read without a read group fails under every stringency, as Picard's
//! checker keeps its own `STRICT`.
//! Picard's `INFO`, `WARN` and `ERROR` lines are not printed (docs/07 D374).
//!
//! As a chain tap the stream is the one `INPUT` ([`check_tap`]); `SOURCE`
//! prints the chain source as typed.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use noodles::{bam, sam};

use crate::check_fingerprint::{assert_readable, given, names_reads};
use crate::commons_math::chi_square::{ChiSquareError, chi_square_test};
use crate::commons_math::mersenne::MersenneTwister;
use crate::create_sequence_dictionary::file_uri;
use crate::error::{Error, Result};
use crate::fingerprint::crosscheck::{Origin, first_map, merge_by_origins};
use crate::fingerprint::matching::{calculate_pair, randomize};
use crate::fingerprint::reads::{
    ReadOptions, ReadSink, check_read_group_samples, fingerprint_reads_with,
};
use crate::fingerprint::vcf_load::fingerprint_vcf;
use crate::fingerprint::{CrosscheckBy, Fingerprint, IdDetails};
use crate::haplotype_map::HaplotypeMap;
use crate::java_math::log10;
use crate::locus::{Classic, Engine};
use crate::metric::{MetricRow, MetricsOutput, ToolOutput, Value};
use crate::pass::{self, Accumulator, Collector};
use crate::picard_math::{RunningStat, kl_divergence};
use crate::registry::{Invocation, Opt, Tool};
use crate::sam_text::Stringency;
use crate::sensitivity::math_round;

/// The extension of a chain's fingerprint metrics file (Picard's usage
/// example).
pub const EXTENSION: &str = ".fingerprint_metrics";

/// The number of random permutations per row (`NUMBER_OF_SAMPLING`, which
/// javac inlines).
const TRIALS: usize = 100;
/// `GENOTYPE_LOD_THRESHOLD` as javac inlines it.
const LOD_THRESHOLD: f64 = 3.0;
/// `RANDOM_SEED`.
const SEED: i32 = 42;

pub const TOOL: Tool = Tool {
    name: "CalculateFingerprintMetrics",
    summary: "one FingerprintMetrics row per fingerprint of the SAM, BAM and VCF inputs (a \
              CRAM is refused) over the blocks of HAPLOTYPE_MAP, grouped by CALCULATE_BY: the \
              genotype counts against the map's expectation as chi-squared p-values and cross \
              entropies, the LOD of the fingerprint against itself and its \
              DISCRIMINATORY_POWER against 100 permutations of itself.",
    options: &[
        Opt::path(
            &["INPUT", "I"],
            "A SAM, BAM or CRAM (a name ending .bam, .sam or .cram) or a VCF; repeat for more. \
             A CRAM is refused, as Picard never decodes one.",
        )
        .repeated()
        .required(),
        Opt::output(&["OUTPUT", "O"]).with_help("The FingerprintMetrics file."),
        Opt::path(
            &["HAPLOTYPE_MAP", "H"],
            "The haplotype map: text form, or the VCF form for a .vcf or .vcf.gz name.",
        )
        .required(),
        Opt::text(
            &["CALCULATE_BY"],
            "The unit of a row: READGROUP, LIBRARY, SAMPLE or FILE (default READGROUP).",
        ),
        Opt::float(
            &["GENOTYPE_LOD_THRESHOLD"],
            "Parsed and unused: DEFINITE_GENOTYPES counts LODs of at least 3.0 whatever the \
             value, as in Picard (default 3.0).",
        ),
        Opt::int(
            &["NUMBER_OF_SAMPLING"],
            "Parsed and unused: DISCRIMINATORY_POWER takes 100 permutations whatever the value, \
             as in Picard (default 100).",
        ),
        Opt::bool(
            &["TEST_INPUT_READABILITY"],
            "Check every INPUT is readable before the first is fingerprinted (default true).",
        ),
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
    ],
    run: run_tool,
    collector: Some(collector),
    status: None,
};

/// The options as Picard parses and checks them.
#[derive(Clone, Debug)]
pub struct Options {
    /// `INPUT` as given.
    pub inputs: Vec<String>,
    pub output: PathBuf,
    pub map: PathBuf,
    /// `CALCULATE_BY`; `None` for `null`, which Picard takes and fails on
    /// once the files are fingerprinted ([`by_or_fail`]).
    pub by: Option<CrosscheckBy>,
    pub test_readability: bool,
    pub reference: Option<PathBuf>,
    pub stringency: Stringency,
}

impl Options {
    /// The parser's checks of the typed options in command-line order, each
    /// with Picard's sentence: an enum value, an `Integer` or `Double` that
    /// does not parse, and `null` for a primitive field.
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let mut by = Some(CrosscheckBy::ReadGroup);
        for (name, value) in &inv.given {
            let null = value == "null";
            match *name {
                "CALCULATE_BY" if null => by = None,
                "CALCULATE_BY" => {
                    by = Some(CrosscheckBy::parse(value).ok_or_else(|| {
                        Error::Usage(format!(
                            "ERROR: '{value}' is not a valid value for DataType."
                        ))
                    })?);
                }
                "NUMBER_OF_SAMPLING" if null => return Err(null_field("final int", name)),
                "NUMBER_OF_SAMPLING" => {
                    crate::java::parse_integer(value, 32).map_err(|_| problem("Integer", value))?;
                }
                "GENOTYPE_LOD_THRESHOLD" if null => {
                    return Err(null_field("final double", name));
                }
                "GENOTYPE_LOD_THRESHOLD" => {
                    crate::java::parse_double(value).map_err(|_| problem("Double", value))?;
                }
                "TEST_INPUT_READABILITY" if null => return Err(null_field("boolean", name)),
                _ => {}
            }
        }
        Ok(Self {
            inputs: inv.list("INPUT", Vec::new(), |v| Ok(v.to_owned()))?,
            output: inv.output.clone().unwrap_or_default(),
            map: PathBuf::from(given(inv, "HAPLOTYPE_MAP").unwrap_or("null")),
            by,
            test_readability: inv.flag("TEST_INPUT_READABILITY", true)?,
            reference: given(inv, "REFERENCE_SEQUENCE").map(PathBuf::from),
            stringency: inv.stringency()?,
        })
    }

    /// The checker's own options: Picard never sets its stringency, so a
    /// read without a read group fails under every `VALIDATION_STRINGENCY`
    /// (only the reader of the header is lenient), no duplicate counts and
    /// no locus is sampled.
    fn read_options(&self) -> ReadOptions {
        ReadOptions::default()
    }
}

/// The parser's refusal of `null` for a primitive field: the reflection
/// error Picard 3.5.0 ends with.
fn null_field(kind: &str, name: &str) -> Error {
    Error::Usage(format!(
        "Can not set {kind} field picard.fingerprint.CalculateFingerprintMetrics.{name} to null \
         value"
    ))
}

/// `CALCULATE_BY=null`: Picard fingerprints the files, then fails in
/// `getFingerprintIdDetailsStringFunction`.
fn by_or_fail(by: Option<CrosscheckBy>) -> Result<CrosscheckBy> {
    by.ok_or_else(|| {
        Error::Metric(
            "CALCULATE_BY=null: Picard 3.5.0 fails with a NullPointerException (Cannot invoke \
             \"picard.fingerprint.CrosscheckMetric$DataType.ordinal()\" because \
             \"CROSSCHECK_BY\" is null)"
                .to_owned(),
        )
    })
}

/// The parser's refusal of a value that is no `class`.
fn problem(class: &str, value: &str) -> Error {
    Error::Usage(format!(
        "ERROR: Problem constructing {class} from the string '{value}'."
    ))
}

/// The refusal of a CRAM `INPUT` (docs/07 R16): Picard's
/// `FingerprintChecker` never gets the reference, so it fails on the first
/// slice.
pub fn cram_refusal(contig: &str) -> String {
    format!(
        "CalculateFingerprintMetrics reads no CRAM: Picard 3.5.0 never passes \
         REFERENCE_SEQUENCE to its reader and fails with Failure getting reference bases for \
         sequence {contig}"
    )
}

/// One `FingerprintMetrics` row.
#[derive(Clone, Debug, PartialEq)]
pub struct Row {
    pub sample_alias: Option<String>,
    pub source: String,
    pub info: Option<String>,
    pub haplotypes: i64,
    pub haplotypes_with_evidence: i64,
    pub definite_genotypes: i64,
    pub num_hom_allele1: i64,
    pub num_hom_allele2: i64,
    pub num_hom_any: i64,
    pub num_het: i64,
    pub expected_hom_allele1: f64,
    pub expected_hom_allele2: f64,
    pub expected_het: f64,
    pub chi_squared_pvalue: f64,
    pub log10_chi_squared_pvalue: f64,
    pub cross_entropy_lod: f64,
    pub het_chi_squared_pvalue: f64,
    pub log10_het_chi_squared_pvalue: f64,
    pub het_cross_entropy_lod: f64,
    pub hom_chi_squared_pvalue: f64,
    pub log10_hom_chi_squared_pvalue: f64,
    pub hom_cross_entropy_lod: f64,
    pub lod_self_check: f64,
    pub discriminatory_power: f64,
}

impl MetricRow for Row {
    const CLASS: &'static str = "picard.fingerprint.FingerprintMetrics";
    const COLUMNS: &'static [&'static str] = &[
        "SAMPLE_ALIAS",
        "SOURCE",
        "INFO",
        "HAPLOTYPES",
        "HAPLOTYPES_WITH_EVIDENCE",
        "DEFINITE_GENOTYPES",
        "NUM_HOM_ALLELE1",
        "NUM_HOM_ALLELE2",
        "NUM_HOM_ANY",
        "NUM_HET",
        "EXPECTED_HOM_ALLELE1",
        "EXPECTED_HOM_ALLELE2",
        "EXPECTED_HET",
        "CHI_SQUARED_PVALUE",
        "LOG10_CHI_SQUARED_PVALUE",
        "CROSS_ENTROPY_LOD",
        "HET_CHI_SQUARED_PVALUE",
        "LOG10_HET_CHI_SQUARED_PVALUE",
        "HET_CROSS_ENTROPY_LOD",
        "HOM_CHI_SQUARED_PVALUE",
        "LOG10_HOM_CHI_SQUARED_PVALUE",
        "HOM_CROSS_ENTROPY_LOD",
        "LOD_SELF_CHECK",
        "DISCRIMINATORY_POWER",
    ];

    fn values(&self) -> Vec<Value> {
        let text = |v: &Option<String>| v.as_deref().map_or(Value::Null, Value::from);
        vec![
            text(&self.sample_alias),
            self.source.as_str().into(),
            text(&self.info),
            self.haplotypes.into(),
            self.haplotypes_with_evidence.into(),
            self.definite_genotypes.into(),
            self.num_hom_allele1.into(),
            self.num_hom_allele2.into(),
            self.num_hom_any.into(),
            self.num_het.into(),
            self.expected_hom_allele1.into(),
            self.expected_hom_allele2.into(),
            self.expected_het.into(),
            self.chi_squared_pvalue.into(),
            self.log10_chi_squared_pvalue.into(),
            self.cross_entropy_lod.into(),
            self.het_chi_squared_pvalue.into(),
            self.log10_het_chi_squared_pvalue.into(),
            self.het_cross_entropy_lod.into(),
            self.hom_chi_squared_pvalue.into(),
            self.log10_hom_chi_squared_pvalue.into(),
            self.hom_cross_entropy_lod.into(),
            self.lod_self_check.into(),
            self.discriminatory_power.into(),
        ]
    }
}

/// `stream.reduce(MathUtil::sum)`: the vectors added element by element,
/// left to right from the first; `{0, 0, 0}` for none.
fn fold(vectors: impl Iterator<Item = [f64; 3]>) -> [f64; 3] {
    let mut total: Option<[f64; 3]> = None;
    for v in vectors {
        total = Some(match total {
            None => v,
            Some(t) => [t[0] + v[0], t[1] + v[1], t[2] + v[2]],
        });
    }
    total.unwrap_or([0.0; 3])
}

/// `ChiSquareTest.chiSquareTest(expected, observed)`, an expected count of
/// 0 refused with the fingerprint's sample (docs/07 R16).
fn p_value(expected: &[f64], observed: &[i64], sample: &Option<String>) -> Result<f64> {
    chi_square_test(expected, observed).map_err(|e| match e {
        ChiSquareError::NotStrictlyPositive(_) => Error::Metric(format!(
            "Fingerprint {} has an expected count of 0 in a chi-squared test: Picard 3.5.0 \
             fails with NotStrictlyPositiveException ({e})",
            sample.as_deref().unwrap_or("null")
        )),
        other => Error::Metric(format!(
            "Fingerprint {}: Picard 3.5.0 fails with {} ({other})",
            sample.as_deref().unwrap_or("null"),
            other.java_class()
        )),
    })
}

/// `getFingerprintMetrics(fp)` in Picard's order: a fresh
/// `MersenneTwister(42)`; the posteriors and the priors of every block
/// summed in `TreeMap` order; the three chi-squared tests (3-way, het,
/// hom; the first failure ends the run) with `Math.log10` of each p and
/// the three cross entropies; 100 matches of the fingerprint against a
/// permutation of itself into a `RunningStat`; the LOD against itself.
pub fn metrics_row(origin: &Origin, fp: &Fingerprint, map: &HaplotypeMap) -> Result<Row> {
    let mut rg = MersenneTwister::new_int(SEED);
    let prior = |key: &crate::fingerprint::BlockKey| map.blocks[key.block].freqs;
    let g = fold(fp.blocks.iter().map(|(k, p)| p.posterior(&prior(k))));
    let e = fold(fp.blocks.keys().map(prior));
    let hom_vs_het_expect = [e[0] + e[2], e[1]];
    let hom_vs_het_counts = [g[0] + g[2], g[1]];
    let hom12_expect = [e[0], e[2]];
    let hom12_counts = [g[0], g[2]];
    let round = |v: &[f64]| v.iter().map(|&x| math_round(x)).collect::<Vec<i64>>();
    let rounded_hom12 = round(&hom12_counts);
    let rounded_het_vs_hom = round(&hom_vs_het_counts);
    let rounded = round(&g);
    let count = |n: usize| i64::try_from(n).unwrap_or(i64::MAX);
    let sample = &fp.sample;
    let chi = p_value(&e, &rounded, sample)?;
    let cross = kl_divergence(&g, &e);
    let het_chi = p_value(&hom_vs_het_expect, &rounded_het_vs_hom, sample)?;
    let het_cross = kl_divergence(&hom_vs_het_counts, &hom_vs_het_expect);
    let hom_chi = p_value(&hom12_expect, &rounded_hom12, sample)?;
    let hom_cross = kl_divergence(&hom12_counts, &hom12_expect);
    let mut trials = RunningStat::default();
    for _ in 0..TRIALS {
        let random = randomize(fp, &mut rg);
        trials.push(calculate_pair(fp, &random, map, 0.0, false).lod);
    }
    let self_check = calculate_pair(fp, fp, map, 0.0, false).lod;
    Ok(Row {
        sample_alias: fp.sample.clone(),
        source: origin.source.clone().unwrap_or_default(),
        info: origin.info.clone(),
        haplotypes: count(fp.blocks.len()),
        haplotypes_with_evidence: count(fp.blocks.values().filter(|p| p.has_evidence()).count()),
        definite_genotypes: count(
            fp.blocks
                .iter()
                .filter(|(k, p)| p.lod_most_probable(&prior(k)) >= LOD_THRESHOLD)
                .count(),
        ),
        num_hom_allele1: rounded[0],
        num_hom_allele2: rounded[2],
        num_hom_any: rounded_het_vs_hom[1],
        num_het: rounded[1],
        expected_hom_allele1: e[0],
        expected_hom_allele2: e[2],
        expected_het: e[1],
        chi_squared_pvalue: chi,
        log10_chi_squared_pvalue: log10(chi),
        cross_entropy_lod: cross,
        het_chi_squared_pvalue: het_chi,
        log10_het_chi_squared_pvalue: log10(het_chi),
        het_cross_entropy_lod: het_cross,
        hom_chi_squared_pvalue: hom_chi,
        log10_hom_chi_squared_pvalue: log10(hom_chi),
        hom_cross_entropy_lod: hom_cross,
        lod_self_check: self_check,
        discriminatory_power: self_check - trials.mean(),
    })
}

/// The rows of the fingerprints of the first map: merged by `by`, one row
/// per merged fingerprint in the merged map's order, the first failure the
/// run's; then the file's output.
fn rows(
    map: &HaplotypeMap,
    first: Vec<crate::fingerprint::crosscheck::Keyed>,
    by: Option<CrosscheckBy>,
) -> Result<ToolOutput> {
    let by = by_or_fail(by)?;
    let mut rows = Vec::new();
    for (entry, origin) in merge_by_origins(first, by)? {
        rows.push(metrics_row(&origin, &entry.fp, map)?);
    }
    Ok(MetricsOutput::from_rows(&rows, None).into())
}

/// The first `@SQ` name of `header`, as the CRAM refusal names it.
fn first_contig(header: &sam::Header) -> String {
    header
        .reference_sequences()
        .keys()
        .next()
        .map_or_else(String::new, |name| {
            String::from_utf8_lossy(name).into_owned()
        })
}

/// The reads of one SAM, BAM or CRAM: `fingerprintSamFile`'s read-group
/// fingerprints in its `HashMap` order. A CRAM is refused once its header
/// is read, before any reference is opened; an `@RG` without `SM` fails under `STRICT` with htsjdk's
/// sentence and runs with a null sample otherwise.
fn fingerprint_reads_file(
    inv: &Invocation,
    opts: &Options,
    map: &Arc<HaplotypeMap>,
    path: &Path,
    uri: &str,
) -> Result<Vec<(IdDetails, Fingerprint)>> {
    let shown = path.to_string_lossy().into_owned();
    if crate::cram::is_cram(path) {
        let header = pass::read_header(path)?;
        return Err(Error::Metric(cram_refusal(&first_contig(&header))));
    }
    let engine = inv.read_whole(path, |header| {
        if opts.stringency == Stringency::Strict {
            check_read_group_samples(header, &shown, true)?;
        }
        fingerprint_reads_with(header, Arc::clone(map), &shown, uri, opts.read_options())
    })?;
    engine.sink.finish()
}

/// `fingerprintFiles(paths, 1, ...)`: each file in turn, then the first
/// map.
fn fingerprint_files(
    inv: &Invocation,
    opts: &Options,
    map: &Arc<HaplotypeMap>,
    files: &[PathBuf],
) -> Result<Vec<crate::fingerprint::crosscheck::Keyed>> {
    let mut per_file = Vec::with_capacity(files.len());
    for path in files {
        if !path.exists() {
            // `TEST_INPUT_READABILITY=false`: the open fails.
            assert_readable(path)?;
        }
        let uri = file_uri(path)?;
        let fingerprints = if names_reads(&path.to_string_lossy()) {
            fingerprint_reads_file(inv, opts, map, path, &uri)?
        } else {
            fingerprint_vcf(path, path, map, &uri)?
        };
        per_file.push(fingerprints);
    }
    first_map(per_file, files.len())
}

/// The tool on its own, from parsed options: `doWork`.
pub fn run_with(inv: &Invocation, opts: &Options) -> Result<ToolOutput> {
    let files: Vec<PathBuf> = opts.inputs.iter().map(PathBuf::from).collect();
    if opts.test_readability {
        for file in &files {
            assert_readable(file)?;
        }
    }
    assert_readable(&opts.map)?;
    crate::compare_metrics::check_writable(&opts.output.to_string_lossy())?;
    let map = Arc::new(HaplotypeMap::read(&opts.map)?);
    let first = fingerprint_files(inv, opts, &map, &files)?;
    rows(&map, first, opts.by)
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let opts = Options::from_invocation(inv)?;
    run_with(inv, &opts)
}

/// The refusal of a chain step, before the first read: the stream is the
/// one input, so a further `INPUT` is refused.
pub fn check_tap(inv: &Invocation) -> Result<()> {
    if inv.all("INPUT").len() > 1 {
        return Err(Error::Usage(
            "calculate-fingerprint as a chain step reads the chain's stream alone: INPUT names \
             further files; run it on its own"
                .to_owned(),
        ));
    }
    Ok(())
}

/// The tool as a chain tap over the stream's reads.
pub struct Tap {
    engine: Box<Engine<Classic, ReadSink>>,
    map: Arc<HaplotypeMap>,
    by: Option<CrosscheckBy>,
}

impl Accumulator for Tap {
    type Output = ToolOutput;

    fn accept(&mut self, record: &bam::Record) -> Result<()> {
        self.engine.accept(record)
    }

    fn done(&self) -> bool {
        self.engine.done()
    }

    fn finish(self) -> Result<ToolOutput> {
        let fingerprints = self.engine.finish()?.sink.finish()?;
        let first = first_map(vec![fingerprints], 1)?;
        rows(&self.map, first, self.by)
    }
}

/// The tool as a chain tap: the stream is `INPUT`, read once; the map is
/// read and `OUTPUT` checked before the first record.
pub fn collector(inv: &Invocation, header: &sam::Header) -> Result<Box<dyn Collector>> {
    let opts = Options::from_invocation(inv)?;
    check_tap(inv)?;
    assert_readable(&opts.map)?;
    crate::compare_metrics::check_writable(&opts.output.to_string_lossy())?;
    let map = Arc::new(HaplotypeMap::read(&opts.map)?);
    let input = inv.input.to_string_lossy().into_owned();
    let uri = file_uri(&inv.input)?;
    if opts.stringency == Stringency::Strict {
        check_read_group_samples(header, &input, true)?;
    }
    let engine =
        fingerprint_reads_with(header, Arc::clone(&map), &input, &uri, opts.read_options())?;
    Ok(pass::boxed(
        Tap {
            engine: Box::new(engine),
            map,
            by: opts.by,
        },
        Ok,
    ))
}

#[cfg(test)]
mod tests;
