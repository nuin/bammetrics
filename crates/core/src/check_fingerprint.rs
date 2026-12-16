//! Picard 3.5.0 `CheckFingerprint`: the genotypes of `INPUT` (a SAM, BAM or
//! CRAM read group by read group, or one sample of a VCF) matched against
//! the expected sample of `GENOTYPES` over the blocks of `HAPLOTYPE_MAP`
//! ([`crate::fingerprint`]), written as `FingerprintingSummaryMetrics`
//! (one row per read group, or one row) and `FingerprintingDetailMetrics`
//! (one row per block both sides hold).
//!
//! `doWork` in Picard's order: `OUTPUT` (a prefix of the two files) or
//! `SUMMARY_OUTPUT` and `DETAIL_OUTPUT`; `INPUT`, `HAPLOTYPE_MAP` and
//! `GENOTYPES` readable and the two files writable (htsjdk's `IOUtil`
//! sentences); the map read; the dictionary of `INPUT` checked against the
//! one of `GENOTYPES`, then against the map's, on their common prefix
//! (`Dictionary in INPUT does not match dictionary in OTHER: CAUSE`, the
//! cause htsjdk's `SequenceListsDifferException` message); the observed
//! sample (the `SM` of every `@RG`, or the VCF's one sample or
//! `OBSERVED_SAMPLE_ALIAS`); `EXPECTED_SAMPLE_ALIAS`, by default the
//! observed one, among the samples of `GENOTYPES`, else no file and the
//! exit code `EXIT_CODE_WHEN_EXPECTED_SAMPLE_NOT_FOUND`; the expected
//! genotypes; the observed fingerprints and the match. Both files are
//! written, then the command exits `EXIT_CODE_WHEN_NO_VALID_CHECKS` when
//! every row has `LOD_EXPECTED_SAMPLE` 0, zero rows included
//! ([`ToolOutput::status`]). Picard's `INFO`, `WARN` and `ERROR` log lines
//! are not printed (docs/07 D374).
//!
//! `INPUT` is read as reads when its name ends `.bam`, `.sam` or `.cram`
//! (`fileContainsReads`), else as a VCF. The reads are taken in one
//! coordinate pass over the whole file, as the index query Picard makes
//! gives them; no index is opened. As a chain tap the stream is the reads,
//! and the read-group order uses the chain source as typed.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use noodles::{bam, sam};

use crate::compare_metrics::{JavaFile, check_writable};
use crate::create_sequence_dictionary::file_uri;
use crate::error::{Error, Result};
use crate::fingerprint::matching::{MatchResults, best_match};
use crate::fingerprint::reads::{ReadSink, fingerprint_reads};
use crate::fingerprint::vcf_load::{load_vcf, load_vcf_as, vcf_sequences};
use crate::fingerprint::{Fingerprint, IdDetails};
use crate::haplotype_map::{HaplotypeMap, Sequence};
use crate::levels::read_groups;
use crate::locus::{Classic, Engine};
use crate::metric::{MetricRow, MetricsOutput, ToolOutput, Value};
use crate::pass::{self, Accumulator, Collector};
use crate::registry::{Invocation, Opt, Tool};
use crate::spill::TempDir;
use crate::vcf::VcfReader;

/// `CheckFingerprint.FINGERPRINT_SUMMARY_FILE_SUFFIX`.
pub const SUMMARY_EXTENSION: &str = ".fingerprinting_summary_metrics";
/// `CheckFingerprint.FINGERPRINT_DETAIL_FILE_SUFFIX`.
pub const DETAIL_EXTENSION: &str = ".fingerprinting_detail_metrics";

pub const TOOL: Tool = Tool {
    name: "CheckFingerprint",
    summary: "the identity check of INPUT (SAM, BAM or CRAM read groups, or one VCF sample) \
              against the expected sample of GENOTYPES over the blocks of HAPLOTYPE_MAP: \
              FingerprintingSummaryMetrics (one row per read group) and \
              FingerprintingDetailMetrics (one row per block) under the prefix OUTPUT, or \
              SUMMARY_OUTPUT and DETAIL_OUTPUT. The command line exits \
              EXIT_CODE_WHEN_EXPECTED_SAMPLE_NOT_FOUND (no file) or \
              EXIT_CODE_WHEN_NO_VALID_CHECKS (every LOD 0). Python returns one row per file: \
              file and rows.",
    options: &[
        Opt::path(
            &["INPUT", "I"],
            "The SAM, BAM or CRAM (a name ending .bam, .sam or .cram), else a VCF with at \
             least one sample.",
        )
        .required(),
        Opt::output(&["OUTPUT", "O"]).with_help(
            "The prefix of the two files: PREFIX.fingerprinting_summary_metrics and \
             PREFIX.fingerprinting_detail_metrics. Not with SUMMARY_OUTPUT or DETAIL_OUTPUT.",
        ),
        Opt::path(
            &["SUMMARY_OUTPUT", "S"],
            "The summary metrics file, in place of OUTPUT (with DETAIL_OUTPUT).",
        )
        .written(),
        Opt::path(
            &["DETAIL_OUTPUT", "D"],
            "The detail metrics file, in place of OUTPUT (with SUMMARY_OUTPUT).",
        )
        .written(),
        Opt::path(
            &["GENOTYPES", "G"],
            "The VCF of expected genotypes (GT, PL or GL).",
        )
        .required(),
        Opt::path(
            &["HAPLOTYPE_MAP", "H"],
            "The haplotype map: text form, or the VCF form for a .vcf or .vcf.gz name.",
        )
        .required(),
        Opt::text(
            &["EXPECTED_SAMPLE_ALIAS", "SAMPLE_ALIAS"],
            "The GENOTYPES sample to check against (default: the observed sample).",
        ),
        Opt::text(
            &["OBSERVED_SAMPLE_ALIAS"],
            "The INPUT sample when INPUT is a VCF with several samples.",
        ),
        Opt::float(
            &["GENOTYPE_LOD_THRESHOLD", "LOD"],
            "A block counts as checked when the LOD of its most likely genotype reaches this \
             (default 5.0).",
        ),
        Opt::bool(
            &["IGNORE_READ_GROUPS", "IGNORE_RG"],
            "One fingerprint for the whole SAM, BAM or CRAM in place of one per read group \
             (default false).",
        ),
        Opt::int(
            &["EXIT_CODE_WHEN_EXPECTED_SAMPLE_NOT_FOUND"],
            "The exit code when the expected sample is not in GENOTYPES; no file is written \
             (default 1).",
        ),
        Opt::int(
            &["EXIT_CODE_WHEN_NO_VALID_CHECKS"],
            "The exit code, after both files, when every LOD_EXPECTED_SAMPLE is 0 (default 2).",
        ),
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
    ],
    run: run_tool,
    collector: Some(collector),
    status: None,
};

/// The options as Picard reads and checks them.
#[derive(Clone, Debug)]
pub struct Options {
    /// `INPUT` as given.
    pub input: String,
    pub summary: PathBuf,
    pub detail: PathBuf,
    pub genotypes: PathBuf,
    pub map: PathBuf,
    pub expected: Option<String>,
    pub observed: Option<String>,
    pub lod_threshold: f64,
    pub ignore_read_groups: bool,
    /// `EXIT_CODE_WHEN_EXPECTED_SAMPLE_NOT_FOUND` as the process sees it
    /// (the low 8 bits of Java's `int`).
    pub exit_not_found: u8,
    pub exit_no_valid: u8,
    pub reference: Option<PathBuf>,
}

/// A value given and not `null`.
pub(crate) fn given<'a>(inv: &'a Invocation, name: &str) -> Option<&'a str> {
    inv.get(name).filter(|v| *v != "null")
}

/// An `int` option: Java's grammar, the exit code's low 8 bits.
pub(crate) fn exit_code(inv: &Invocation, name: &str, default: u8) -> Result<u8> {
    match inv.get(name) {
        None => Ok(default),
        Some(text) => crate::java::parse_integer(text, 32)
            .map(|v| (v & 0xFF) as u8)
            .map_err(|e| Error::Usage(format!("{name}={text}: {e}"))),
    }
}

/// `fileContainsReads`: the name ends `.bam`, `.sam` or `.cram`.
pub fn names_reads(input: &str) -> bool {
    [".bam", ".sam", ".cram"]
        .iter()
        .any(|extension| input.ends_with(extension))
}

impl Options {
    /// Barclay's checks of `OUTPUT`, `SUMMARY_OUTPUT` and `DETAIL_OUTPUT`,
    /// then `customCommandLineValidation`, each with Picard's sentence.
    /// `reads` says whether `INPUT` holds reads (a chain stream always
    /// does).
    pub fn from_invocation_reading(inv: &Invocation, reads: bool) -> Result<Self> {
        let output = inv
            .output
            .as_ref()
            .map(|p| p.to_string_lossy().into_owned())
            .filter(|p| p != "null");
        let summary = given(inv, "SUMMARY_OUTPUT");
        let detail = given(inv, "DETAIL_OUTPUT");
        if output.is_some() {
            let clashing: Vec<&str> =
                crate::java::hash_map_order(&["SUMMARY_OUTPUT", "DETAIL_OUTPUT"])
                    .into_iter()
                    .map(|at| ["SUMMARY_OUTPUT", "DETAIL_OUTPUT"][at])
                    .filter(|name| given(inv, name).is_some())
                    .collect();
            if !clashing.is_empty() {
                return Err(Error::Usage(format!(
                    "ERROR: Option 'OUTPUT' cannot be used in conjunction with option(s) {}",
                    clashing.join(" ")
                )));
            }
        }
        let (summary, detail) = match (&output, summary, detail) {
            (Some(prefix), _, _) => (
                PathBuf::from(format!("{prefix}{SUMMARY_EXTENSION}")),
                PathBuf::from(format!("{prefix}{DETAIL_EXTENSION}")),
            ),
            (None, None, None) => {
                return Err(Error::Usage(
                    "ERROR: Option 'OUTPUT' is required unless any of [SUMMARY_OUTPUT, \
                     DETAIL_OUTPUT] are specified."
                        .to_owned(),
                ));
            }
            (None, Some(_), None) => {
                return Err(Error::Usage(
                    "ERROR: Option 'DETAIL_OUTPUT' is required unless any of [OUTPUT] are \
                     specified."
                        .to_owned(),
                ));
            }
            (None, None, Some(_)) => {
                return Err(Error::Usage(
                    "ERROR: Option 'SUMMARY_OUTPUT' is required unless any of [OUTPUT] are \
                     specified."
                        .to_owned(),
                ));
            }
            (None, Some(s), Some(d)) => (PathBuf::from(s), PathBuf::from(d)),
        };
        let lod_threshold = match inv.get("GENOTYPE_LOD_THRESHOLD") {
            None => 5.0,
            Some(text) => crate::java::parse_double(text)
                .map_err(|e| Error::Usage(format!("GENOTYPE_LOD_THRESHOLD={text}: {e}")))?,
        };
        let ignore_read_groups = inv.flag("IGNORE_READ_GROUPS", false)?;
        let observed = given(inv, "OBSERVED_SAMPLE_ALIAS").map(str::to_owned);
        let input = inv.input.to_string_lossy().into_owned();
        let reference = given(inv, "REFERENCE_SEQUENCE").map(PathBuf::from);
        if !reads && ignore_read_groups {
            return Err(Error::Usage(
                "The parameter IGNORE_READ_GROUPS can only be used with BAM/SAM/CRAM inputs."
                    .to_owned(),
            ));
        }
        if reads && observed.is_some() {
            return Err(Error::Usage(
                "The parameter OBSERVED_SAMPLE_ALIAS can only be used with a VCF input.".to_owned(),
            ));
        }
        if reference.is_none() && input.ends_with(".cram") {
            return Err(Error::Usage(
                "REFERENCE must be provided when using CRAM as input.".to_owned(),
            ));
        }
        Ok(Self {
            summary,
            detail,
            genotypes: PathBuf::from(given(inv, "GENOTYPES").unwrap_or("null")),
            map: PathBuf::from(given(inv, "HAPLOTYPE_MAP").unwrap_or("null")),
            expected: given(inv, "EXPECTED_SAMPLE_ALIAS").map(str::to_owned),
            observed,
            lod_threshold,
            ignore_read_groups,
            exit_not_found: exit_code(inv, "EXIT_CODE_WHEN_EXPECTED_SAMPLE_NOT_FOUND", 1)?,
            exit_no_valid: exit_code(inv, "EXIT_CODE_WHEN_NO_VALID_CHECKS", 2)?,
            reference,
            input,
        })
    }

    /// The options of the tool on its own: `INPUT` holds reads by its name.
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        Self::from_invocation_reading(inv, names_reads(&inv.input.to_string_lossy()))
    }
}

/// One `FingerprintingSummaryMetrics` row.
#[derive(Clone, Debug, PartialEq)]
pub struct SummaryRow {
    /// The read group's `PU`; none for a VCF, `IGNORE_READ_GROUPS` or a
    /// read group without `PU`.
    pub read_group: Option<String>,
    pub sample: String,
    pub ll_expected_sample: f64,
    pub ll_random_sample: f64,
    pub lod_expected_sample: f64,
    pub haplotypes_with_genotypes: u32,
    pub haplotypes_confidently_checked: u32,
    pub haplotypes_confidently_matching: u32,
    pub het_as_hom: u32,
    pub hom_as_het: u32,
    pub hom_as_other_hom: u32,
}

impl MetricRow for SummaryRow {
    const CLASS: &'static str = "picard.analysis.FingerprintingSummaryMetrics";
    const COLUMNS: &'static [&'static str] = &[
        "READ_GROUP",
        "SAMPLE",
        "LL_EXPECTED_SAMPLE",
        "LL_RANDOM_SAMPLE",
        "LOD_EXPECTED_SAMPLE",
        "HAPLOTYPES_WITH_GENOTYPES",
        "HAPLOTYPES_CONFIDENTLY_CHECKED",
        "HAPLOTYPES_CONFIDENTLY_MATCHING",
        "HET_AS_HOM",
        "HOM_AS_HET",
        "HOM_AS_OTHER_HOM",
    ];

    fn values(&self) -> Vec<Value> {
        vec![
            text(&self.read_group),
            self.sample.as_str().into(),
            self.ll_expected_sample.into(),
            self.ll_random_sample.into(),
            self.lod_expected_sample.into(),
            i64::from(self.haplotypes_with_genotypes).into(),
            i64::from(self.haplotypes_confidently_checked).into(),
            i64::from(self.haplotypes_confidently_matching).into(),
            i64::from(self.het_as_hom).into(),
            i64::from(self.hom_as_het).into(),
            i64::from(self.hom_as_other_hom).into(),
        ]
    }
}

/// One `FingerprintingDetailMetrics` row.
#[derive(Clone, Debug, PartialEq)]
pub struct DetailRow {
    pub read_group: Option<String>,
    pub sample: String,
    pub snp: String,
    /// Allele 1, then allele 2 in lower case (`Ga`).
    pub snp_alleles: String,
    pub chrom: String,
    pub position: i32,
    pub expected_genotype: String,
    pub observed_genotype: String,
    pub lod: f64,
    pub obs_a: u32,
    pub obs_b: u32,
}

impl MetricRow for DetailRow {
    const CLASS: &'static str = "picard.analysis.FingerprintingDetailMetrics";
    const COLUMNS: &'static [&'static str] = &[
        "READ_GROUP",
        "SAMPLE",
        "SNP",
        "SNP_ALLELES",
        "CHROM",
        "POSITION",
        "EXPECTED_GENOTYPE",
        "OBSERVED_GENOTYPE",
        "LOD",
        "OBS_A",
        "OBS_B",
    ];

    fn values(&self) -> Vec<Value> {
        vec![
            text(&self.read_group),
            self.sample.as_str().into(),
            self.snp.as_str().into(),
            self.snp_alleles.as_str().into(),
            self.chrom.as_str().into(),
            i64::from(self.position).into(),
            self.expected_genotype.as_str().into(),
            self.observed_genotype.as_str().into(),
            self.lod.into(),
            i64::from(self.obs_a).into(),
            i64::from(self.obs_b).into(),
        ]
    }
}

/// A Java `String` field: null prints empty.
fn text(value: &Option<String>) -> Value {
    value.as_deref().map_or(Value::Null, Value::from)
}

/// The rows of `doWork`: per result, the summary counts at `threshold`
/// and one detail row per locus result, in `Snp` order.
pub fn rows(
    results: &[(Option<String>, MatchResults)],
    expected: &str,
    map: &HaplotypeMap,
    threshold: f64,
) -> (Vec<SummaryRow>, Vec<DetailRow>) {
    let mut summary = Vec::with_capacity(results.len());
    let mut detail = Vec::new();
    for (read_group, result) in results {
        let counts = result.summary(threshold);
        summary.push(SummaryRow {
            read_group: read_group.clone(),
            sample: expected.to_owned(),
            ll_expected_sample: result.ll_expected,
            ll_random_sample: result.ll_random,
            lod_expected_sample: result.lod,
            haplotypes_with_genotypes: counts.with_genotypes,
            haplotypes_confidently_checked: counts.checked,
            haplotypes_confidently_matching: counts.matching,
            het_as_hom: counts.het_as_hom,
            hom_as_het: counts.hom_as_het,
            hom_as_other_hom: counts.hom_as_other_hom,
        });
        for locus in &result.loci {
            let snp = map.snp(locus.snp);
            detail.push(DetailRow {
                read_group: read_group.clone(),
                sample: expected.to_owned(),
                snp: snp.name.clone(),
                snp_alleles: snp.alleles_text(),
                chrom: snp.chrom.clone(),
                position: snp.pos,
                expected_genotype: locus.expected.name().to_owned(),
                observed_genotype: locus.observed.name().to_owned(),
                lod: locus.lod,
                obs_a: locus.obs_a,
                obs_b: locus.obs_b,
            });
        }
    }
    (summary, detail)
}

/// The two files, and the exit code: `EXIT_CODE_WHEN_NO_VALID_CHECKS` when
/// every summary row has `LOD_EXPECTED_SAMPLE` 0 (zero rows included). A
/// file without a row holds its header lines only, as Picard writes it.
pub fn output(summary: Vec<SummaryRow>, detail: Vec<DetailRow>, opts: &Options) -> ToolOutput {
    let all_zero = summary.iter().all(|row| row.lod_expected_sample == 0.0);
    ToolOutput {
        main: None,
        extra: vec![
            (
                opts.summary.clone(),
                MetricsOutput::from_rows(&summary, None),
            ),
            (opts.detail.clone(), MetricsOutput::from_rows(&detail, None)),
        ],
        status: if all_zero { opts.exit_no_valid } else { 0 },
    }
}

/// The expected sample not among the samples of `GENOTYPES`: no file, the
/// exit code `EXIT_CODE_WHEN_EXPECTED_SAMPLE_NOT_FOUND`.
fn not_found(opts: &Options) -> ToolOutput {
    ToolOutput {
        status: opts.exit_not_found,
        ..ToolOutput::NONE
    }
}

/// `IOUtil.assertFileIsReadable` with htsjdk's messages.
pub(crate) fn assert_readable(path: &Path) -> Result<()> {
    let file = JavaFile::new(&path.to_string_lossy());
    let absolute = Path::new(&file.absolute);
    if !absolute.exists() {
        return Err(Error::Metric(format!(
            "Cannot read non-existent file: {}",
            file.uri()
        )));
    }
    if absolute.is_dir() {
        return Err(Error::Metric(format!(
            "Cannot read file because it is a directory: {}",
            file.uri()
        )));
    }
    Ok(())
}

/// A dictionary entry as `SequenceUtil` prints it in a mismatch:
/// `index/length/name` and `/KEY=VALUE` per attribute.
fn printed(index: usize, sequence: &Sequence) -> String {
    let mut text = format!("{index}/{}/{}", sequence.length, sequence.name);
    for (key, value) in &sequence.attributes {
        text.push_str(&format!("/{key}={value}"));
    }
    text
}

/// `assertSequenceDictionariesEqual(a, b, true)`: the first entries of the
/// shorter dictionary equal those of the longer; `None` when they are, else
/// htsjdk's message.
pub(crate) fn prefix_mismatch(a: &[Sequence], b: &[Sequence]) -> Result<Option<String>> {
    let size = a.len().min(b.len());
    if size == 0 {
        return Ok(Some("Neither of the dictionaries can be empty.".to_owned()));
    }
    for (index, (x, y)) in a.iter().zip(b).enumerate().take(size) {
        if !x.same_as(y).map_err(Error::Metric)? {
            return Ok(Some(format!(
                "Sequences at index {index} don't match: {} {}",
                printed(index, x),
                printed(index, y)
            )));
        }
    }
    Ok(None)
}

/// The two dictionary checks of `doWork`: `INPUT` against `GENOTYPES`,
/// then against the map. A side without a dictionary (a VCF without
/// `##contig` lines) skips its check.
pub(crate) fn check_dictionaries(
    input: Option<&[Sequence]>,
    genotypes: Option<&[Sequence]>,
    opts: &Options,
    map: &HaplotypeMap,
) -> Result<()> {
    let Some(input) = input else {
        return Ok(());
    };
    let others = [
        (genotypes, opts.genotypes.to_string_lossy().into_owned()),
        (
            Some(map.header.sequences.as_slice()),
            opts.map.to_string_lossy().into_owned(),
        ),
    ];
    for (other, name) in others {
        let Some(other) = other else { continue };
        if let Some(cause) = prefix_mismatch(input, other)? {
            return Err(Error::Metric(format!(
                "Dictionary in {} does not match dictionary in {name}: {cause}",
                opts.input
            )));
        }
    }
    Ok(())
}

/// The `@SQ` lines of a SAM header with every attribute, in their order.
pub(crate) fn header_dictionary(header: &sam::Header) -> Vec<Sequence> {
    header
        .reference_sequences()
        .iter()
        .map(|(name, map)| {
            let mut sequence = Sequence::new(
                &String::from_utf8_lossy(name),
                i32::try_from(map.length().get()).unwrap_or(i32::MAX),
            );
            for (tag, value) in map.other_fields() {
                let tag: &[u8] = tag.as_ref();
                sequence
                    .attributes
                    .push((String::from_utf8_lossy(tag).into_owned(), value.to_string()));
            }
            sequence
        })
        .collect()
}

/// The `GENOTYPES` header: its dictionary and samples.
fn genotypes_header(path: &Path) -> Result<(Option<Vec<Sequence>>, Vec<String>)> {
    let reader = VcfReader::open(path)?;
    Ok((
        reader.dictionary().map(|d| vcf_sequences(&d)),
        reader.samples(),
    ))
}

/// `extractObservedSampleName` of a SAM header: the `SM` of the first
/// `@RG`; a later `@RG` with another `SM` (null included) fails.
fn observed_of_header(header: &sam::Header) -> Result<Option<String>> {
    let mut observed: Option<Option<String>> = None;
    for group in read_groups(header) {
        match &observed {
            None | Some(None) => observed = Some(group.sample.clone()),
            Some(Some(name)) if group.sample.as_deref() == Some(name.as_str()) => {}
            Some(Some(_)) => {
                return Err(Error::Metric(
                    "inputPath SAM/BAM file must not contain data from multiple samples."
                        .to_owned(),
                ));
            }
        }
    }
    Ok(observed.flatten())
}

/// What the read pass feeds.
enum Pass {
    /// The expected sample is not among the `GENOTYPES` samples: nothing
    /// is read.
    NotFound,
    Reads {
        engine: Box<Engine<Classic, ReadSink>>,
        expected: Vec<(String, Fingerprint)>,
        sample: String,
    },
}

/// The tool over one read of the reads: the map and the expected
/// fingerprints loaded before the first record, the match at the end.
pub struct Check {
    pass: Pass,
    map: Arc<HaplotypeMap>,
    opts: Options,
}

impl Accumulator for Check {
    type Output = ToolOutput;

    fn accept(&mut self, record: &bam::Record) -> Result<()> {
        match &mut self.pass {
            Pass::NotFound => Ok(()),
            Pass::Reads { engine, .. } => engine.accept(record),
        }
    }

    fn done(&self) -> bool {
        match &self.pass {
            Pass::NotFound => true,
            Pass::Reads { engine, .. } => engine.done(),
        }
    }

    fn finish(self) -> Result<ToolOutput> {
        let (engine, expected, sample) = match self.pass {
            Pass::NotFound => return Ok(not_found(&self.opts)),
            Pass::Reads {
                engine,
                expected,
                sample,
            } => (engine, expected, sample),
        };
        let fingerprints = engine.finish()?.sink.finish()?;
        let observed: Vec<(Option<String>, Fingerprint)> = if self.opts.ignore_read_groups {
            let mut combined = Fingerprint::new(Some(sample.clone()));
            for (_, fingerprint) in &fingerprints {
                combined.merge(fingerprint);
            }
            vec![(None, combined)]
        } else {
            fingerprints
                .into_iter()
                .map(|(details, fingerprint): (IdDetails, Fingerprint)| {
                    (details.platform_unit, fingerprint)
                })
                .collect()
        };
        matched(&observed, &expected, &sample, &self.map, &self.opts)
    }
}

/// Each observed fingerprint's best match among the expected ones, then
/// the rows and the files.
fn matched(
    observed: &[(Option<String>, Fingerprint)],
    expected: &[(String, Fingerprint)],
    sample: &str,
    map: &HaplotypeMap,
    opts: &Options,
) -> Result<ToolOutput> {
    let mut results = Vec::with_capacity(observed.len());
    for (read_group, fingerprint) in observed {
        let best = best_match(fingerprint, expected, map).ok_or_else(|| {
            Error::Metric(format!(
                "Could not find any fingerprints in: [{}]",
                opts.genotypes.display()
            ))
        })?;
        results.push((read_group.clone(), best));
    }
    let (summary, detail) = rows(&results, sample, map, opts.lod_threshold);
    Ok(output(summary, detail, opts))
}

/// The steps of `doWork` once the reads' header is known: the dictionary
/// checks, the observed and expected samples, the expected genotypes and
/// the locus engine. `file_uri` is `Path.toUri` of `INPUT`.
fn build_check(
    opts: Options,
    map: Arc<HaplotypeMap>,
    header: &sam::Header,
    file_uri: &str,
) -> Result<Check> {
    let (genotype_dictionary, samples) = genotypes_header(&opts.genotypes)?;
    check_dictionaries(
        Some(&header_dictionary(header)),
        genotype_dictionary.as_deref(),
        &opts,
        &map,
    )?;
    let observed = observed_of_header(header)?;
    let sample = opts.expected.clone().or(observed);
    let pass = match sample {
        Some(sample) if samples.contains(&sample) => {
            let expected = load_vcf(&opts.genotypes, &map, Some(&sample))?;
            let engine = fingerprint_reads(header, Arc::clone(&map), &opts.input, file_uri)?;
            Pass::Reads {
                engine: Box::new(engine),
                expected,
                sample,
            }
        }
        _ => Pass::NotFound,
    };
    Ok(Check { pass, map, opts })
}

/// The tool as a chain tap: the stream holds reads; the map and the
/// genotypes are read when the header is known.
pub fn collector(inv: &Invocation, header: &sam::Header) -> Result<Box<dyn Collector>> {
    let opts = Options::from_invocation_reading(inv, true)?;
    let map = Arc::new(HaplotypeMap::read(&opts.map)?);
    let uri = file_uri(&inv.input)?;
    Ok(pass::boxed(build_check(opts, map, header, &uri)?, Ok))
}

/// `doWork` before the inputs are opened: the three inputs readable, the
/// two files writable, the map read.
pub(crate) fn prepare(opts: &Options) -> Result<HaplotypeMap> {
    assert_readable(Path::new(&opts.input))?;
    assert_readable(&opts.map)?;
    assert_readable(&opts.genotypes)?;
    check_writable(&opts.detail.to_string_lossy())?;
    check_writable(&opts.summary.to_string_lossy())?;
    HaplotypeMap::read(&opts.map)
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let opts = Options::from_invocation(inv)?;
    let map = Arc::new(prepare(&opts)?);
    if names_reads(&opts.input) {
        let uri = file_uri(&inv.input)?;
        return inv.read_whole(&inv.input, |header| {
            build_check(opts, Arc::clone(&map), header, &uri)
        });
    }
    let temp = TempDir::new(
        inv.all("TMP_DIR").first().map(Path::new),
        "check-fingerprint",
    );
    let read_from = spooled(Path::new(&opts.input), &temp)?;
    check_vcf(&opts, &map, &read_from)
}

/// The file a VCF `INPUT` is read from: the input itself when it is a
/// regular file, else (`-`, `/dev/stdin`, a pipe) a copy in `temp`, so
/// the header read and the record read see the same bytes. `/dev/stdin`
/// on a redirect is a regular file whose offset the first read moves, so
/// every name under `/dev` is copied.
pub(crate) fn spooled(input: &Path, temp: &TempDir) -> Result<PathBuf> {
    let standard_input = input == Path::new("-");
    let device = input.starts_with("/dev");
    let regular = std::fs::metadata(input).is_ok_and(|m| m.is_file());
    if !standard_input && !device && regular {
        return Ok(input.to_path_buf());
    }
    let (path, mut file) = temp.create_file("input")?;
    let copied = if standard_input {
        std::io::copy(&mut std::io::stdin().lock(), &mut file)
    } else {
        std::fs::File::open(input).and_then(|mut source| std::io::copy(&mut source, &mut file))
    };
    copied.map_err(|source| Error::Input {
        path: input.to_path_buf(),
        source,
    })?;
    Ok(path)
}

/// `INPUT` a VCF: `checkFingerprintsFromPaths`, one result per sample of
/// `INPUT`, the observed sample's fingerprint the only one with evidence.
/// `read_from` holds the bytes of `INPUT` ([`spooled`]).
fn check_vcf(opts: &Options, map: &HaplotypeMap, read_from: &Path) -> Result<ToolOutput> {
    let input = Path::new(&opts.input);
    let reader = VcfReader::open(read_from)?;
    let input_dictionary = reader.dictionary().map(|d| vcf_sequences(&d));
    let input_samples = reader.samples();
    drop(reader);
    let (genotype_dictionary, samples) = genotypes_header(&opts.genotypes)?;
    check_dictionaries(
        input_dictionary.as_deref(),
        genotype_dictionary.as_deref(),
        opts,
        map,
    )?;
    if input_samples.is_empty() {
        return Err(Error::Metric(
            "inputPath VCF file must contain at least one sample.".to_owned(),
        ));
    }
    if input_samples.len() > 1 && opts.observed.is_none() {
        return Err(Error::Metric(
            "inputPath VCF file contains multiple samples and yet the OBSERVED_SAMPLE_ALIAS \
             parameter is not set."
                .to_owned(),
        ));
    }
    let observed = opts
        .observed
        .clone()
        .unwrap_or_else(|| input_samples[0].clone());
    if !input_samples.contains(&observed) {
        return Err(Error::Metric(format!(
            "inputPath VCF file does not contain OBSERVED_SAMPLE_ALIAS: {observed}"
        )));
    }
    let sample = opts.expected.clone().unwrap_or_else(|| observed.clone());
    if !samples.contains(&sample) {
        return Ok(not_found(opts));
    }
    let expected = load_vcf(&opts.genotypes, map, Some(&sample))?;
    let observed: Vec<(Option<String>, Fingerprint)> =
        load_vcf_as(read_from, input, map, Some(&observed))?
            .into_iter()
            .map(|(_, fingerprint)| (None, fingerprint))
            .collect();
    matched(&observed, &expected, &sample, map, opts)
}

#[cfg(test)]
mod tests;
