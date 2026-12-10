//! Picard 3.5.0 `CrosscheckFingerprints`: the fingerprints of every read
//! group of the SAM, BAM and CRAM files of `INPUT` and of every sample of
//! its VCFs, grouped by `CROSSCHECK_BY`, each group matched against every
//! other (or against the groups of `SECOND_INPUT`), one
//! `CrosscheckMetric` row per pair, and the LODs as a matrix
//! (`MATRIX_OUTPUT`).
//!
//! `doWork` in Picard's order: the parser's checks (an enum value, the two
//! mutexes) and `REFERENCE must be provided when using CRAM as input.`;
//! `HAPLOTYPE_MAP` readable, `OUTPUT` writable, `CROSSCHECK_BY` forced to
//! `SAMPLE` by `SECOND_INPUT` in `CHECK_SAME_SAMPLE` mode, `MATRIX_OUTPUT`
//! writable, each map file readable; the map read; `INPUT` and
//! `SECOND_INPUT` unrolled (a name ending `.bam`, `.sam`, `.cram`, `.vcf`,
//! `.vcf.gz`, `.vcf.bgz` or `.bcf` is a file, any other a list of paths)
//! and checked readable; the files fingerprinted on `NUM_THREADS` threads
//! ([`fingerprint_files`]), capped, remapped by the sample maps
//! ([`remap_samples`], [`remap_files`]), then matched
//! ([`crosscheck`]). No LOD other than 0: no file, the exit code
//! `EXIT_CODE_WHEN_NO_VALID_CHECKS`. Else the metrics (to `OUTPUT`, or
//! standard output), the matrix, and `EXIT_CODE_WHEN_MISMATCH` when a pair
//! did not relate as expected. Picard's `INFO`, `WARN` and `ERROR` log
//! lines are not printed (docs/07 D374).
//!
//! The row order is Picard's at one thread: the chain of Java maps of
//! [`crate::fingerprint::crosscheck`]. Files are fingerprinted in parallel
//! and put into the first map in file order, so every `NUM_THREADS` gives
//! the same output.
//!
//! As a chain tap the stream is the one `INPUT`: one locus pass, the match
//! at the end, `LEFT_FILE` the chain source as typed. A further input, a
//! `SECOND_INPUT`, a map of files or indexes and `REQUIRE_INDEX_FILES` are
//! refused before the first read ([`check_tap`]).

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

use noodles::{bam, sam};

use crate::bam_index_stats::find_any_index;
use crate::check_fingerprint::{assert_readable, exit_code, given, names_reads};
use crate::compare_metrics::check_writable;
use crate::create_sequence_dictionary::file_uri;
use crate::error::{Error, Result};
use crate::fingerprint::crosscheck::{
    FingerprintResult, Keyed, cap_all, first_map, matrix_text, merge_by, result,
};
use crate::fingerprint::matching::calculate_pair;
use crate::fingerprint::reads::{
    ReadOptions, ReadSink, check_read_group_samples, fingerprint_reads_with,
};
use crate::fingerprint::tsv::{duplicates_sentence, multiple_samples_sentence, read_two_column};
use crate::fingerprint::vcf_load::fingerprint_vcf;
use crate::fingerprint::{CrosscheckBy, Fingerprint, IdDetails};
use crate::haplotype_map::HaplotypeMap;
use crate::java::{
    StringHashSet, compute_if_absent_order, hash_map_order_checked, string_hash_code,
};
use crate::locus::{Classic, Engine};
use crate::metric::{MetricRow, MetricsOutput, ToolOutput, Value};
use crate::pass::{self, Accumulator, Collector};
use crate::registry::{Invocation, Opt, Tool};
use crate::sam_text::Stringency;

/// The extension of a chain's crosscheck metrics file.
pub const EXTENSION: &str = ".crosscheck_metrics";

/// The names `unrollPaths` keeps as files: htsjdk's BAM, SAM and CRAM
/// extensions and `FileExtensions.VCF_LIST`.
pub const EXTENSIONS: &[&str] = &[
    ".bam", ".sam", ".cram", ".vcf", ".vcf.gz", ".vcf.bgz", ".bcf",
];

/// The most threads that fingerprint files at once.
const MAX_FILE_THREADS: usize = 256;

/// The option rows CrosscheckFingerprints and CrosscheckReadGroupFingerprints
/// share, in Picard's declaration order.
pub const OPTIONS: &[Opt] = &[
    Opt::path(
        &["INPUT", "I"],
        "A SAM, BAM, CRAM or VCF (a name ending .bam, .sam, .cram, .vcf, .vcf.gz, .vcf.bgz or \
         .bcf), or a list of such paths, one per line; repeat for more.",
    )
    .repeated()
    .required(),
    Opt::path(
        &["INPUT_INDEX_MAP"],
        "A two-column file of INPUT paths and their index paths.",
    ),
    Opt::bool(
        &["REQUIRE_INDEX_FILES"],
        "Fail on an input without an index (default false).",
    ),
    Opt::path(
        &["INPUT_SAMPLE_MAP"],
        "A two-column file: a sample of INPUT, the sample it is compared as. Not with \
         INPUT_SAMPLE_FILE_MAP.",
    ),
    Opt::path(
        &["INPUT_SAMPLE_FILE_MAP"],
        "A two-column file: a sample name, the INPUT file whose one sample takes it. Not with \
         INPUT_SAMPLE_MAP.",
    ),
    Opt::path(
        &["SECOND_INPUT", "SI"],
        "Files (or lists of files) to compare INPUT with; repeat for more. Not with \
         MATRIX_OUTPUT.",
    )
    .repeated(),
    Opt::path(
        &["SECOND_INPUT_INDEX_MAP"],
        "A two-column file of SECOND_INPUT paths and their index paths.",
    ),
    Opt::path(
        &["SECOND_INPUT_SAMPLE_MAP"],
        "A two-column file: a sample of SECOND_INPUT, the sample it is compared as.",
    ),
    Opt::path(
        &["SAMPLE_INDIVIDUAL_MAP"],
        "A two-column file: a sample, its individual; samples of one individual are expected \
         to match.",
    ),
    Opt::text(
        &["CROSSCHECK_MODE"],
        "With SECOND_INPUT: CHECK_SAME_SAMPLE (each sample against the same sample, grouped by \
         SAMPLE) or CHECK_ALL_OTHERS (default CHECK_SAME_SAMPLE).",
    ),
    Opt::output(&["OUTPUT", "O"])
        .with_help("The CrosscheckMetric file; without it the metrics go to standard output."),
    Opt::path(
        &["MATRIX_OUTPUT", "MO"],
        "A text matrix of the LODs: one row per left group, one column per right group. Not \
         with SECOND_INPUT.",
    )
    .written(),
    Opt::path(
        &["HAPLOTYPE_MAP", "H"],
        "The haplotype map: text form, or the VCF form for a .vcf or .vcf.gz name.",
    )
    .required(),
    Opt::float(
        &["LOD_THRESHOLD", "LOD"],
        "Groups expected to match below this LOD, or expected to differ above its negative, \
         are unexpected (default 0.0).",
    ),
    Opt::text(
        &["CROSSCHECK_BY"],
        "The unit compared: FILE, SAMPLE, LIBRARY or READGROUP (default READGROUP).",
    ),
    Opt::int(
        &["NUM_THREADS"],
        "Files fingerprinted at once (default 1); the output is the same for any value.",
    ),
    Opt::bool(
        &["CALCULATE_TUMOR_AWARE_RESULTS"],
        "Compute LOD_SCORE_TUMOR_NORMAL and LOD_SCORE_NORMAL_TUMOR (default true).",
    ),
    Opt::bool(
        &["ALLOW_DUPLICATE_READS"],
        "Count duplicate and supplementary reads (default false).",
    ),
    Opt::ignored_float(
        &["GENOTYPING_ERROR_RATE"],
        "deprecated in Picard; it changes nothing",
    ),
    Opt::bool(
        &["OUTPUT_ERRORS_ONLY"],
        "Write only the pairs that do not relate as expected (default false).",
    ),
    Opt::float(
        &["LOSS_OF_HET_RATE"],
        "The rate at which a heterozygous normal turns homozygous in a tumor (default 0.5).",
    ),
    Opt::bool(
        &["EXPECT_ALL_GROUPS_TO_MATCH"],
        "Expect every pair to match, whatever its samples (default false).",
    ),
    Opt::int(
        &["EXIT_CODE_WHEN_MISMATCH"],
        "The exit code, after the files, when some pair did not relate as expected (default 1).",
    ),
    Opt::int(
        &["EXIT_CODE_WHEN_NO_VALID_CHECKS"],
        "The exit code when every LOD is 0; no file is written (default 1).",
    ),
    Opt::float(
        &["MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK"],
        "The largest effect of one haplotype block, as -log10 of a likelihood ratio (default \
         3.0).",
    ),
    Opt::bool(
        &["TEST_INPUT_READABILITY"],
        "Check every input is readable before the first is fingerprinted (default true).",
    ),
    Opt::rejected(&["ASSUME_SORTED", "AS"]),
];

pub const TOOL: Tool = Tool {
    name: "CrosscheckFingerprints",
    summary: "the identity crosscheck of the read groups of SAM, BAM and CRAM files and the \
              samples of VCFs over the blocks of HAPLOTYPE_MAP, grouped by CROSSCHECK_BY: one \
              CrosscheckMetric row per pair of groups (LOD_SCORE and the two tumor-aware LODs, \
              RESULT against LOD_THRESHOLD), with MATRIX_OUTPUT the LODs as a matrix. The \
              command line exits EXIT_CODE_WHEN_NO_VALID_CHECKS (every LOD 0, no file) or \
              EXIT_CODE_WHEN_MISMATCH (after the files).",
    options: OPTIONS,
    run: run_tool,
    collector: Some(collector),
    status: None,
};

/// `Fingerprint.CrosscheckMode`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CrosscheckMode {
    CheckSameSample,
    CheckAllOthers,
}

/// The two-column files of the options.
#[derive(Clone, Debug, Default)]
pub struct SampleMaps {
    pub input_index: Option<PathBuf>,
    pub input_sample: Option<PathBuf>,
    pub input_sample_file: Option<PathBuf>,
    pub second_index: Option<PathBuf>,
    pub second_sample: Option<PathBuf>,
    pub sample_individual: Option<PathBuf>,
}

impl SampleMaps {
    /// The files given, in the order `doWork` checks them readable.
    fn in_check_order(&self) -> impl Iterator<Item = &PathBuf> {
        [
            &self.input_index,
            &self.input_sample,
            &self.input_sample_file,
            &self.second_index,
            &self.second_sample,
            &self.sample_individual,
        ]
        .into_iter()
        .flatten()
    }
}

/// The options as Picard parses and checks them.
#[derive(Clone, Debug)]
pub struct Options {
    /// `INPUT` as given (files or lists).
    pub inputs: Vec<String>,
    pub second_inputs: Vec<String>,
    pub map: PathBuf,
    pub output: Option<PathBuf>,
    pub matrix: Option<PathBuf>,
    /// `CROSSCHECK_BY` as `doWork` uses it: `SAMPLE` with `SECOND_INPUT` in
    /// `CHECK_SAME_SAMPLE` mode.
    pub by: CrosscheckBy,
    pub mode: CrosscheckMode,
    /// `NUM_THREADS` as given (Java `int`).
    pub threads: i64,
    pub lod_threshold: f64,
    pub loh: f64,
    pub tumor_aware: bool,
    pub allow_duplicates: bool,
    pub errors_only: bool,
    pub expect_all: bool,
    pub max_effect: f64,
    pub exit_mismatch: u8,
    pub exit_no_valid: u8,
    pub maps: SampleMaps,
    pub require_index: bool,
    pub test_readability: bool,
    pub reference: Option<PathBuf>,
    pub stringency: Stringency,
    /// `CrosscheckReadGroupFingerprints` with `CROSSCHECK_SAMPLES` or
    /// `CROSSCHECK_LIBRARIES`: the matrix is the `OUTPUT` file
    /// (`matrix`) and no metrics file is written.
    pub matrix_as_output: bool,
}

/// A Java `double` option.
fn double(inv: &Invocation, name: &str, default: f64) -> Result<f64> {
    match inv.get(name) {
        None => Ok(default),
        Some(text) => {
            crate::java::parse_double(text).map_err(|e| Error::Usage(format!("{name}={text}: {e}")))
        }
    }
}

/// A Picard collection of texts: `null` empties it.
fn texts(inv: &Invocation, name: &str) -> Result<Vec<String>> {
    inv.list(name, Vec::new(), |v| Ok(v.to_owned()))
}

fn path(inv: &Invocation, name: &str) -> Option<PathBuf> {
    given(inv, name).map(PathBuf::from)
}

/// The parser's refusal of an enum value.
fn not_valid(value: &str, class: &str) -> Error {
    Error::Usage(format!(
        "ERROR: '{value}' is not a valid value for {class}."
    ))
}

fn parse_mode(text: &str) -> Option<CrosscheckMode> {
    match text {
        "CHECK_SAME_SAMPLE" => Some(CrosscheckMode::CheckSameSample),
        "CHECK_ALL_OTHERS" => Some(CrosscheckMode::CheckAllOthers),
        _ => None,
    }
}

/// The checks a subclass adds to the parse (`CrosscheckReadGroupFingerprints`).
#[derive(Clone, Copy)]
pub struct Hooks {
    /// The subclass's mutexes: its options come first in the parser's
    /// list, so they are checked before this tool's.
    pub mutex: fn(&Invocation) -> Result<()>,
    /// The subclass's `customCommandLineValidation`, which runs in place
    /// of this tool's when it finds a problem.
    pub validate: fn(&Invocation) -> Result<()>,
}

impl Options {
    /// The parser's checks (each enum value in command-line order, then the
    /// mutexes in declaration order), then `customCommandLineValidation`.
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        Self::parse(inv, None)
    }

    /// [`Options::from_invocation`] with a subclass's checks.
    pub fn parse(inv: &Invocation, hooks: Option<Hooks>) -> Result<Self> {
        let mut by = CrosscheckBy::ReadGroup;
        let mut mode = CrosscheckMode::CheckSameSample;
        for (name, value) in &inv.given {
            match *name {
                "CROSSCHECK_BY" if value != "null" => {
                    by = CrosscheckBy::parse(value).ok_or_else(|| not_valid(value, "DataType"))?;
                }
                "CROSSCHECK_MODE" if value != "null" => {
                    mode = parse_mode(value).ok_or_else(|| not_valid(value, "CrosscheckMode"))?;
                }
                _ => {}
            }
        }
        if let Some(hooks) = hooks {
            (hooks.mutex)(inv)?;
        }
        let inputs = texts(inv, "INPUT")?;
        let second_inputs = texts(inv, "SECOND_INPUT")?;
        let matrix = path(inv, "MATRIX_OUTPUT");
        let maps = SampleMaps {
            input_index: path(inv, "INPUT_INDEX_MAP"),
            input_sample: path(inv, "INPUT_SAMPLE_MAP"),
            input_sample_file: path(inv, "INPUT_SAMPLE_FILE_MAP"),
            second_index: path(inv, "SECOND_INPUT_INDEX_MAP"),
            second_sample: path(inv, "SECOND_INPUT_SAMPLE_MAP"),
            sample_individual: path(inv, "SAMPLE_INDIVIDUAL_MAP"),
        };
        if maps.input_sample.is_some() && maps.input_sample_file.is_some() {
            return Err(Error::Usage(
                "ERROR: Option 'INPUT_SAMPLE_MAP' cannot be used in conjunction with option(s) \
                 INPUT_SAMPLE_FILE_MAP"
                    .to_owned(),
            ));
        }
        if !second_inputs.is_empty() && matrix.is_some() {
            return Err(Error::Usage(
                "ERROR: Option 'SECOND_INPUT' cannot be used in conjunction with option(s) \
                 MATRIX_OUTPUT"
                    .to_owned(),
            ));
        }
        if let Some(hooks) = hooks {
            (hooks.validate)(inv)?;
        }
        let reference = given(inv, "REFERENCE_SEQUENCE").map(PathBuf::from);
        if reference.is_none()
            && inputs
                .iter()
                .chain(&second_inputs)
                .any(|input| input.ends_with(".cram"))
        {
            return Err(Error::Usage(
                "REFERENCE must be provided when using CRAM as input.".to_owned(),
            ));
        }
        let threads = match inv.get("NUM_THREADS") {
            None => 1,
            Some(text) => crate::java::parse_integer(text, 32)
                .map_err(|e| Error::Usage(format!("NUM_THREADS={text}: {e}")))?,
        };
        if !second_inputs.is_empty() && mode == CrosscheckMode::CheckSameSample {
            by = CrosscheckBy::Sample;
        }
        let stringency = inv.stringency()?;
        Ok(Self {
            inputs,
            second_inputs,
            map: PathBuf::from(given(inv, "HAPLOTYPE_MAP").unwrap_or("null")),
            output: inv
                .output
                .clone()
                .filter(|p| p.as_os_str() != "null" && p.as_os_str() != "-"),
            matrix,
            by,
            mode,
            threads,
            lod_threshold: double(inv, "LOD_THRESHOLD", 0.0)?,
            loh: double(inv, "LOSS_OF_HET_RATE", 0.5)?,
            tumor_aware: inv.flag("CALCULATE_TUMOR_AWARE_RESULTS", true)?,
            allow_duplicates: inv.flag("ALLOW_DUPLICATE_READS", false)?,
            errors_only: inv.flag("OUTPUT_ERRORS_ONLY", false)?,
            expect_all: inv.flag("EXPECT_ALL_GROUPS_TO_MATCH", false)?,
            max_effect: double(inv, "MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK", 3.0)?,
            exit_mismatch: exit_code(inv, "EXIT_CODE_WHEN_MISMATCH", 1)?,
            exit_no_valid: exit_code(inv, "EXIT_CODE_WHEN_NO_VALID_CHECKS", 1)?,
            maps,
            require_index: inv.flag("REQUIRE_INDEX_FILES", false)?,
            test_readability: inv.flag("TEST_INPUT_READABILITY", true)?,
            reference,
            stringency,
            matrix_as_output: false,
        })
    }

    fn read_options(&self) -> ReadOptions {
        ReadOptions {
            allow_duplicates: self.allow_duplicates,
            lenient: self.stringency != Stringency::Strict,
            ..ReadOptions::default()
        }
    }
}

/// `NUM_THREADS` below 1: Picard's thread pool refuses it with an
/// `IllegalArgumentException` before any file is fingerprinted.
pub fn check_threads(threads: i64) -> Result<usize> {
    if threads >= 1 {
        return Ok(usize::try_from(threads).unwrap_or(usize::MAX));
    }
    let cause = if threads < 0 {
        "corePoolSize must be non-negative"
    } else {
        "maximumPoolSize must be positive"
    };
    Err(Error::Metric(format!(
        "NUM_THREADS must be at least 1: Picard 3.5.0 fails with an IllegalArgumentException \
         ({cause})"
    )))
}

/// The steps of `doWork` before any input is opened: the map readable,
/// `OUTPUT` and `MATRIX_OUTPUT` writable, each map file readable; then
/// the map read.
pub fn prepare(opts: &Options) -> Result<HaplotypeMap> {
    assert_readable(&opts.map)?;
    if let Some(output) = &opts.output {
        check_writable(&output.to_string_lossy())?;
    }
    if let Some(matrix) = &opts.matrix {
        check_writable(&matrix.to_string_lossy())?;
    }
    for map in opts.maps.in_check_order() {
        assert_readable(map)?;
    }
    HaplotypeMap::read(&opts.map)
}

/// One `CrosscheckMetric` row.
#[derive(Clone, Debug, PartialEq)]
pub struct Row {
    pub left_group_value: Option<String>,
    pub right_group_value: Option<String>,
    pub result: FingerprintResult,
    pub data_type: CrosscheckBy,
    pub lod_score: f64,
    pub lod_score_tumor_normal: f64,
    pub lod_score_normal_tumor: f64,
    pub left: IdDetails,
    pub right: IdDetails,
}

impl MetricRow for Row {
    const CLASS: &'static str = "picard.fingerprint.CrosscheckMetric";
    const COLUMNS: &'static [&'static str] = &[
        "LEFT_GROUP_VALUE",
        "RIGHT_GROUP_VALUE",
        "RESULT",
        "DATA_TYPE",
        "LOD_SCORE",
        "LOD_SCORE_TUMOR_NORMAL",
        "LOD_SCORE_NORMAL_TUMOR",
        "LEFT_RUN_BARCODE",
        "LEFT_LANE",
        "LEFT_MOLECULAR_BARCODE_SEQUENCE",
        "LEFT_LIBRARY",
        "LEFT_SAMPLE",
        "LEFT_FILE",
        "RIGHT_RUN_BARCODE",
        "RIGHT_LANE",
        "RIGHT_MOLECULAR_BARCODE_SEQUENCE",
        "RIGHT_LIBRARY",
        "RIGHT_SAMPLE",
        "RIGHT_FILE",
    ];

    fn values(&self) -> Vec<Value> {
        let mut values = vec![
            text(&self.left_group_value),
            text(&self.right_group_value),
            self.result.name().into(),
            self.data_type.name().into(),
            self.lod_score.into(),
            self.lod_score_tumor_normal.into(),
            self.lod_score_normal_tumor.into(),
        ];
        for details in [&self.left, &self.right] {
            values.extend([
                text(&details.run_barcode),
                details
                    .run_lane
                    .map_or(Value::Null, |lane| i64::from(lane).into()),
                text(&details.molecular_barcode),
                text(&details.library),
                text(&details.sample),
                if details.file.is_empty() {
                    Value::Null
                } else {
                    details.file.as_str().into()
                },
            ]);
        }
        values
    }
}

/// A Java `String` field: null prints empty.
fn text(value: &Option<String>) -> Value {
    value.as_deref().map_or(Value::Null, Value::from)
}

/// A `java.util.HashMap` reduced to its iteration order under `put` and
/// `remove`: each entry keeps the number of its last insertion; iteration
/// is by bin at the table's size, then that number. Entries are held by
/// item and counted per bin, so `put` and `remove` take constant time
/// outside a resize.
struct HashMapOrder {
    capacity: usize,
    /// `item -> (hash, insertion number)`.
    entries: HashMap<usize, (i32, u64)>,
    /// The entries of each bin at `capacity`.
    in_bin: HashMap<usize, usize>,
    next: u64,
}

impl HashMapOrder {
    fn new() -> Self {
        Self {
            capacity: 16,
            entries: HashMap::new(),
            in_bin: HashMap::new(),
            next: 0,
        }
    }

    fn bin(&self, hash: i32) -> usize {
        let spread = hash ^ ((hash as u32) >> 16) as i32;
        (spread & (self.capacity as i32 - 1)) as usize
    }

    /// The table doubled and the bins counted again.
    fn grow(&mut self) {
        self.capacity *= 2;
        let bins: Vec<usize> = self.entries.values().map(|&(h, _)| self.bin(h)).collect();
        self.in_bin.clear();
        for bin in bins {
            *self.in_bin.entry(bin).or_default() += 1;
        }
    }

    /// `put` of a new key: `None` when its bin would become a tree.
    fn put(&mut self, hash: i32, item: usize) -> Option<()> {
        self.entries.insert(item, (hash, self.next));
        self.next += 1;
        let bin = self.bin(hash);
        let count = self.in_bin.entry(bin).or_default();
        *count += 1;
        if *count > 8 {
            if self.capacity >= 64 {
                return None;
            }
            self.grow();
        }
        if self.entries.len() > self.capacity * 3 / 4 {
            self.grow();
        }
        Some(())
    }

    fn remove(&mut self, item: usize) {
        if let Some((hash, _)) = self.entries.remove(&item) {
            let bin = self.bin(hash);
            if let Some(count) = self.in_bin.get_mut(&bin) {
                *count -= 1;
            }
        }
    }

    fn order(&self) -> Vec<usize> {
        let mut entries: Vec<(usize, u64, usize)> = self
            .entries
            .iter()
            .map(|(&item, &(h, n))| (self.bin(h), n, item))
            .collect();
        entries.sort_unstable();
        entries.into_iter().map(|(_, _, i)| i).collect()
    }
}

/// The refusal of a map whose order passes through a tree bin.
pub(crate) fn tree_bin(what: &str) -> Error {
    Error::Metric(format!(
        "more than 8 {what} fall in one HashMap bin, which Java turns into a tree; bammetrics \
         does not model that order"
    ))
}

/// The map after `remove(id)`, `id.sample = sample`, `put(id, fp)` of each
/// entry `new_sample` names, in the map's order (Picard's loop over a
/// `LinkedHashSet` of its keys). A re-put key takes the last place of its
/// bin; one equal to a key already there takes that key's place.
fn reput(map: Vec<Keyed>, new_sample: impl Fn(&IdDetails) -> Option<String>) -> Result<Vec<Keyed>> {
    let mut entries: Vec<Option<Keyed>> = Vec::with_capacity(map.len());
    let mut model = HashMapOrder::new();
    // The item of each key in the map; keys are unique.
    let mut live: HashMap<IdDetails, usize> = HashMap::with_capacity(map.len());
    for entry in map {
        model
            .put(entry.details.java_hash(), entries.len())
            .ok_or_else(|| tree_bin("fingerprints"))?;
        live.insert(entry.details.clone(), entries.len());
        entries.push(Some(entry));
    }
    for at in model.order() {
        let Some(sample) = entries[at].as_ref().and_then(|e| new_sample(&e.details)) else {
            continue;
        };
        let mut entry = entries[at].take().expect("each entry once");
        model.remove(at);
        if live.get(&entry.details) == Some(&at) {
            live.remove(&entry.details);
        }
        entry.details.sample = Some(sample);
        match live.get(&entry.details) {
            Some(&i) => entries[i] = Some(entry),
            None => {
                model
                    .put(entry.details.java_hash(), at)
                    .ok_or_else(|| tree_bin("fingerprints"))?;
                live.insert(entry.details.clone(), at);
                entries[at] = Some(entry);
            }
        }
    }
    Ok(model
        .order()
        .into_iter()
        .map(|i| entries[i].take().expect("each entry once"))
        .collect())
}

/// A list of names with `List.remove(name)` (the first occurrence) and
/// `add` at the end, each in constant time: removed slots stay as holes
/// and each name keeps its places in ascending order.
struct NameList {
    slots: Vec<Option<Option<String>>>,
    places: HashMap<Option<String>, std::collections::VecDeque<usize>>,
}

impl NameList {
    fn new(names: Vec<Option<String>>) -> Self {
        let mut list = NameList {
            slots: Vec::with_capacity(names.len()),
            places: HashMap::with_capacity(names.len()),
        };
        for name in names {
            list.push(name);
        }
        list
    }

    fn push(&mut self, name: Option<String>) {
        self.places
            .entry(name.clone())
            .or_default()
            .push_back(self.slots.len());
        self.slots.push(Some(name));
    }

    /// `List.remove(name)`: true when a place held it.
    fn remove_first(&mut self, name: Option<&str>) -> bool {
        let key = name.map(str::to_owned);
        let Some(at) = self.places.get_mut(&key).and_then(|q| q.pop_front()) else {
            return false;
        };
        self.slots[at] = None;
        true
    }

    /// The names left, in list order.
    fn into_names(self) -> Vec<Option<String>> {
        self.slots.into_iter().flatten().collect()
    }
}

/// `makeSet(list).size() != list.size()`: the duplicates sentence.
fn check_unique(option: &str, list: &[Option<String>]) -> Result<()> {
    let names: Vec<String> = list
        .iter()
        .map(|s| s.clone().unwrap_or_else(|| "null".to_owned()))
        .collect();
    let distinct: std::collections::HashSet<&Option<String>> = list.iter().collect();
    if distinct.len() != list.len() {
        let sentence = duplicates_sentence(option, &names).unwrap_or_default();
        return Err(Error::Metric(sentence));
    }
    Ok(())
}

/// The samples of `map` as `Collectors.toSet()` holds them, in its
/// iteration order.
fn sample_set(map: &[Keyed]) -> Vec<Option<String>> {
    let mut set = StringHashSet::new();
    for entry in map {
        set.insert(entry.details.sample.as_deref().unwrap_or("null"));
    }
    set.iter().into_iter().map(|s| Some(s.to_owned())).collect()
}

/// `remapFingerprints(map, file, option)`: each sample the file's first
/// column names takes the second column's name; the names after the map
/// must be unique together with the samples it leaves.
pub fn remap_samples(map: Vec<Keyed>, pairs: &[Pair], option: &str) -> Result<Vec<Keyed>> {
    let mut resulting = NameList::new(sample_set(&map));
    for (from, to) in pairs {
        if resulting.remove_first(Some(from)) {
            resulting.push(Some(to.clone()));
        }
    }
    check_unique(option, &resulting.into_names())?;
    let to_of = first_column_map(pairs);
    reput(map, |details| {
        let sample = details.sample.as_deref()?;
        to_of.get(sample).map(|to| (*to).to_owned())
    })
}

/// One line of a two-column map file.
pub type Pair = (String, String);

/// The pairs of a map file keyed by the first column; the first line of a
/// key wins (`read_two_column` refuses a repeated key anyway).
fn first_column_map(pairs: &[Pair]) -> HashMap<&str, &str> {
    let mut by_key = HashMap::with_capacity(pairs.len());
    for (key, value) in pairs {
        by_key.entry(key.as_str()).or_insert(value.as_str());
    }
    by_key
}

/// `INPUT_SAMPLE_MAP` and `SAMPLE_INDIVIDUAL_MAP` read by a chain tap when
/// its collector is built; the stand-alone run reads each where `doWork`
/// reads it.
#[derive(Default)]
pub struct Preread {
    input_sample: Option<Vec<Pair>>,
    sample_individual: Option<Vec<Pair>>,
}

impl Preread {
    /// Both maps of `opts` read now.
    fn load(opts: &Options) -> Result<Preread> {
        let read = |file: &Option<PathBuf>, option: &str| {
            file.as_deref()
                .map(|file| read_two_column(file, option))
                .transpose()
        };
        Ok(Preread {
            input_sample: read(&opts.maps.input_sample, "INPUT_SAMPLE_MAP")?,
            sample_individual: read(&opts.maps.sample_individual, "SAMPLE_INDIVIDUAL_MAP")?,
        })
    }
}

/// The pairs read ahead, else the file read now.
fn pairs_of(ahead: Option<Vec<Pair>>, file: &Path, option: &str) -> Result<Vec<Pair>> {
    match ahead {
        Some(pairs) => Ok(pairs),
        None => read_two_column(file, option),
    }
}

/// `remapFingerprintsFromFiles(map, file)`: the one sample of each file the
/// second column names (by `Path.toUri`) takes the first column's name.
pub fn remap_files(map: Vec<Keyed>, file: &Path) -> Result<Vec<Keyed>> {
    let option = "INPUT_SAMPLE_FILE_MAP";
    let pairs = read_two_column(file, option)?;
    // `toMap(uri of column 2, column 1)`.
    let mut by_file: HashMap<String, String> = HashMap::with_capacity(pairs.len());
    for (sample, path) in &pairs {
        let uri = file_uri(Path::new(path))?;
        if let Some(earlier) = by_file.get(&uri) {
            return Err(Error::Metric(format!(
                "Duplicate key {uri} (attempted merging values {earlier} and {sample})"
            )));
        }
        by_file.insert(uri, sample.clone());
    }
    // `groupingBy(file)`: each file's samples, files in the map's order.
    let mut files: Vec<String> = Vec::new();
    let mut samples_of: Vec<Vec<&str>> = Vec::new();
    let mut file_at: HashMap<&str, usize> = HashMap::new();
    for entry in &map {
        let sample = entry.details.sample.as_deref().unwrap_or("null");
        match file_at.get(entry.details.file.as_str()) {
            Some(&at) => samples_of[at].push(sample),
            None => {
                file_at.insert(&entry.details.file, files.len());
                files.push(entry.details.file.clone());
                samples_of.push(vec![sample]);
            }
        }
    }
    let hashes: Vec<i32> = files.iter().map(|f| string_hash_code(f)).collect();
    let order = compute_if_absent_order(&hashes).ok_or_else(|| tree_bin("files"))?;
    let mut file_sample: Vec<(&str, &str)> = Vec::new();
    for at in order {
        let mut set = StringHashSet::new();
        for sample in &samples_of[at] {
            set.insert(sample);
        }
        if set.len() > 1 {
            return Err(Error::Metric(multiple_samples_sentence(
                &files[at],
                &samples_of[at],
            )));
        }
        file_sample.push((&files[at], samples_of[at][0]));
    }
    // Picard's uniqueness check removes a sample from a list of files.
    let mut set = StringHashSet::new();
    for file in &files {
        set.insert(file);
    }
    let mut resulting = NameList::new(set.iter().into_iter().map(|f| Some(f.to_owned())).collect());
    for (file, sample) in &file_sample {
        if resulting.remove_first(Some(sample)) {
            resulting.push(by_file.get(*file).cloned());
        }
    }
    check_unique(option, &resulting.into_names())?;
    reput(map, |details| by_file.get(&details.file).cloned())
}

/// What the matching gives before the files are made.
struct Matched {
    rows: Vec<Row>,
    unexpected: usize,
    found_non_zero: bool,
    matrix: Option<String>,
}

/// `crossCheckGrouped(lhs, rhs, by)` then `crossCheckFingerprints`.
fn cross_check_grouped(
    opts: &Options,
    map: &HaplotypeMap,
    left: Vec<Keyed>,
    right: Option<Vec<Keyed>>,
    ahead: Option<Vec<Pair>>,
) -> Result<Matched> {
    let lhs = merge_by(left, opts.by)?;
    let rhs = match right {
        Some(right) => merge_by(right, opts.by)?,
        None => lhs.clone(),
    };
    let individuals = match &opts.maps.sample_individual {
        Some(file) => pairs_of(ahead, file, "SAMPLE_INDIVIDUAL_MAP")?,
        None => Vec::new(),
    };
    let individual_of = first_column_map(&individuals);
    // Each side's individual once, so a pair costs one comparison.
    let individuals_of = |side: &[Keyed]| -> Vec<Option<String>> {
        side.iter()
            .map(|k| {
                let sample = k.details.sample.as_deref()?;
                Some(
                    individual_of
                        .get(sample)
                        .copied()
                        .unwrap_or(sample)
                        .to_owned(),
                )
            })
            .collect()
    };
    let lhs_individual = individuals_of(&lhs);
    let rhs_individual = individuals_of(&rhs);
    let mut matched = Matched {
        rows: Vec::new(),
        unexpected: 0,
        found_non_zero: false,
        matrix: None,
    };
    // The n x m LODs only for `MATRIX_OUTPUT`.
    let mut lods = opts
        .matrix
        .as_ref()
        .map(|_| vec![vec![0.0; rhs.len()]; lhs.len()]);
    for (row, l) in lhs.iter().enumerate() {
        for (col, r) in rhs.iter().enumerate() {
            let expected = opts.expect_all || lhs_individual[row] == rhs_individual[col];
            let pair = calculate_pair(&l.fp, &r.fp, map, opts.loh, opts.tumor_aware);
            let outcome = result(pair.lod, opts.lod_threshold, expected);
            if !opts.errors_only
                || outcome == FingerprintResult::Inconclusive
                || !outcome.is_expected()
            {
                matched
                    .rows
                    .push(row_of(outcome, pair, &l.details, &r.details, opts.by));
            }
            if outcome != FingerprintResult::Inconclusive && !outcome.is_expected() {
                matched.unexpected += 1;
            }
            if pair.lod != 0.0 {
                matched.found_non_zero = true;
            }
            if let Some(lods) = lods.as_mut() {
                lods[row][col] = pair.lod;
            }
        }
    }
    if let Some(lods) = &lods {
        let keys = |side: &[Keyed]| -> Vec<String> {
            side.iter()
                .map(|k| k.details.group.clone().unwrap_or_else(|| "null".to_owned()))
                .collect()
        };
        matched.matrix = Some(matrix_text(opts.by, &keys(&lhs), &keys(&rhs), lods));
    }
    Ok(matched)
}

/// `checkFingerprintsBySample`: both sides merged by sample, each sample of
/// either side (side 1's in `HashMap` order, then side 2's new ones)
/// matched against itself.
fn check_by_sample(
    opts: &Options,
    map: &HaplotypeMap,
    left: Vec<Keyed>,
    right: Vec<Keyed>,
) -> Result<Matched> {
    let lhs = merge_by(left, CrosscheckBy::Sample)?;
    let rhs = merge_by(right, CrosscheckBy::Sample)?;
    let keys_in_order = |side: &[Keyed]| -> Result<Vec<String>> {
        let keys: Vec<String> = side
            .iter()
            .map(|k| k.details.group.clone().unwrap_or_default())
            .collect();
        let hashes: Vec<i32> = keys.iter().map(|k| string_hash_code(k)).collect();
        let order = hash_map_order_checked(&hashes).ok_or_else(|| tree_bin("samples"))?;
        Ok(order.into_iter().map(|i| keys[i].clone()).collect())
    };
    let mut samples = keys_in_order(&lhs)?;
    let mut seen: std::collections::HashSet<String> = samples.iter().cloned().collect();
    for key in keys_in_order(&rhs)? {
        if seen.insert(key.clone()) {
            samples.push(key);
        }
    }
    // Each side's first entry of a group.
    let index = |side: &[Keyed]| -> HashMap<String, usize> {
        let mut at = HashMap::with_capacity(side.len());
        for (i, k) in side.iter().enumerate() {
            if let Some(group) = &k.details.group {
                at.entry(group.clone()).or_insert(i);
            }
        }
        at
    };
    let (lhs_at, rhs_at) = (index(&lhs), index(&rhs));
    let mut matched = Matched {
        rows: Vec::new(),
        unexpected: 0,
        found_non_zero: false,
        matrix: None,
    };
    for sample in &samples {
        let (Some(&l), Some(&r)) = (lhs_at.get(sample), rhs_at.get(sample)) else {
            matched.unexpected += 1;
            continue;
        };
        let (l, r) = (&lhs[l], &rhs[r]);
        if l.fp.blocks.is_empty() || r.fp.blocks.is_empty() {
            matched.unexpected += 1;
        }
        let pair = calculate_pair(&l.fp, &r.fp, map, opts.loh, opts.tumor_aware);
        let outcome = result(pair.lod, opts.lod_threshold, true);
        if !opts.errors_only
            || (outcome != FingerprintResult::Inconclusive && !outcome.is_expected())
        {
            matched.rows.push(row_of(
                outcome,
                pair,
                &l.details,
                &r.details,
                CrosscheckBy::Sample,
            ));
        }
        if outcome != FingerprintResult::Inconclusive && !outcome.is_expected() {
            matched.unexpected += 1;
        }
        if pair.lod == 0.0 {
            matched.unexpected += 1;
        } else {
            matched.found_non_zero = true;
        }
    }
    Ok(matched)
}

/// `getMatchDetails`.
fn row_of(
    outcome: FingerprintResult,
    pair: crate::fingerprint::matching::PairLods,
    left: &IdDetails,
    right: &IdDetails,
    by: CrosscheckBy,
) -> Row {
    Row {
        left_group_value: left.group.clone(),
        right_group_value: right.group.clone(),
        result: outcome,
        data_type: by,
        lod_score: pair.lod,
        lod_score_tumor_normal: pair.tumor_normal,
        lod_score_normal_tumor: pair.normal_tumor,
        left: left.clone(),
        right: right.clone(),
    }
}

/// From the first maps of `INPUT` and `SECOND_INPUT` to the files and the
/// exit code: capping, the sample maps, the driver of the mode, then
/// steps 9 to 11 of `doWork`.
pub fn crosscheck(
    opts: &Options,
    map: &HaplotypeMap,
    left: Vec<Keyed>,
    right: Option<Vec<Keyed>>,
    ahead: Preread,
) -> Result<ToolOutput> {
    let mut left = cap_all(left, opts.max_effect)?;
    if let Some(file) = &opts.maps.input_sample {
        let pairs = pairs_of(ahead.input_sample, file, "INPUT_SAMPLE_MAP")?;
        left = remap_samples(left, &pairs, "INPUT_SAMPLE_MAP")?;
    }
    if let Some(file) = &opts.maps.input_sample_file {
        left = remap_files(left, file)?;
    }
    let matched = match right {
        None => cross_check_grouped(opts, map, left, None, ahead.sample_individual)?,
        Some(right) => {
            let mut right = cap_all(right, opts.max_effect)?;
            if let Some(file) = &opts.maps.second_sample {
                let pairs = read_two_column(file, "SECOND_INPUT_SAMPLE_MAP")?;
                right = remap_samples(right, &pairs, "SECOND_INPUT_SAMPLE_MAP")?;
            }
            match opts.mode {
                CrosscheckMode::CheckSameSample => check_by_sample(opts, map, left, right)?,
                CrosscheckMode::CheckAllOthers => {
                    cross_check_grouped(opts, map, left, Some(right), ahead.sample_individual)?
                }
            }
        }
    };
    if !matched.found_non_zero {
        return Ok(ToolOutput {
            status: opts.exit_no_valid,
            ..ToolOutput::NONE
        });
    }
    let status = if matched.unexpected > 0 {
        opts.exit_mismatch
    } else {
        0
    };
    if opts.matrix_as_output {
        // Picard writes its metrics to /dev/null and the matrix to OUTPUT.
        let main = opts
            .matrix
            .as_ref()
            .and(matched.matrix)
            .map(|text| MetricsOutput::text(&[], Vec::new(), text));
        return Ok(ToolOutput {
            main,
            extra: Vec::new(),
            status,
        });
    }
    let mut extra = Vec::new();
    if let (Some(path), Some(text)) = (&opts.matrix, matched.matrix) {
        extra.push((path.clone(), MetricsOutput::text(&[], Vec::new(), text)));
    }
    Ok(ToolOutput {
        main: Some(MetricsOutput::from_rows(&matched.rows, None)),
        extra,
        status,
    })
}

/// The index `getSamReader` or `getVCFReader` would open for `path` under
/// `REQUIRE_INDEX_FILES`, as an existence test: the sentence of the
/// reader that finds none.
fn check_index(path: &Path, from_map: Option<&PathBuf>) -> Result<()> {
    if from_map.is_some() {
        return Ok(());
    }
    let name = path.to_string_lossy();
    if names_reads(&name) {
        if find_any_index(path).is_some() {
            return Ok(());
        }
        return Err(Error::Metric(format!(
            "Input SAM file {name} has no index while user required index to proceed."
        )));
    }
    let gz = name.ends_with(".gz") || name.ends_with(".bgz");
    let extension = if gz { ".tbi" } else { ".idx" };
    if Path::new(&format!("{name}{extension}")).is_file() {
        return Ok(());
    }
    Err(Error::Metric(format!(
        "An index is required, but none found with file ending {extension}, for input source: {}",
        file_uri(path)?
    )))
}

/// One file's fingerprints in its own `HashMap` order: `fingerprintSamFile`
/// for a name ending `.bam`, `.sam` or `.cram`, else `fingerprintVcf`.
fn fingerprint_file(
    inv: &Invocation,
    opts: &Options,
    map: &Arc<HaplotypeMap>,
    path: &Path,
    index: Option<&PathBuf>,
) -> Result<Vec<(IdDetails, Fingerprint)>> {
    if opts.require_index {
        check_index(path, index)?;
    }
    if !path.exists() {
        // `TEST_INPUT_READABILITY=false`: the open fails.
        assert_readable(path)?;
    }
    let uri = file_uri(path)?;
    let shown = path.to_string_lossy().into_owned();
    if !names_reads(&shown) {
        return fingerprint_vcf(path, path, map, &uri);
    }
    let strict = opts.stringency == Stringency::Strict;
    let engine = inv.read_whole(path, |header| {
        check_read_group_samples(header, &shown, strict)?;
        fingerprint_reads_with(header, Arc::clone(map), &shown, &uri, opts.read_options())
    })?;
    engine.sink.finish()
}

/// `fingerprintFiles`: every file on `min(threads, files, 256)` threads,
/// then the first map in file order ([`first_map`]). The first failure in
/// file order is the run's.
pub fn fingerprint_files(
    inv: &Invocation,
    opts: &Options,
    map: &Arc<HaplotypeMap>,
    files: &[PathBuf],
    index_map: &[(PathBuf, PathBuf)],
    threads: usize,
) -> Result<Vec<Keyed>> {
    let workers = threads.min(files.len()).clamp(1, MAX_FILE_THREADS);
    let mut index_of: HashMap<&Path, &PathBuf> = HashMap::with_capacity(index_map.len());
    for (path, index) in index_map {
        index_of.entry(path.as_path()).or_insert(index);
    }
    let next = AtomicUsize::new(0);
    let stop = AtomicBool::new(false);
    type Slot = Option<Result<Vec<(IdDetails, Fingerprint)>>>;
    let results: Mutex<Vec<Slot>> = Mutex::new((0..files.len()).map(|_| None).collect());
    std::thread::scope(|scope| {
        for _ in 0..workers {
            scope.spawn(|| {
                loop {
                    if stop.load(Ordering::Relaxed) {
                        break;
                    }
                    let at = next.fetch_add(1, Ordering::Relaxed);
                    let Some(path) = files.get(at) else { break };
                    let index = index_of.get(path.as_path()).copied();
                    let done = fingerprint_file(inv, opts, map, path, index);
                    if done.is_err() {
                        stop.store(true, Ordering::Relaxed);
                    }
                    results.lock().expect("results lock")[at] = Some(done);
                }
            });
        }
    });
    let results = results.into_inner().expect("results lock");
    let mut per_file = Vec::with_capacity(files.len());
    for slot in results {
        match slot {
            Some(Ok(fingerprints)) => per_file.push(fingerprints),
            Some(Err(error)) => return Err(error),
            None => {}
        }
    }
    first_map(per_file, files.len())
}

/// `getSamplePathToIndexMap`: each input path and its index.
fn index_map(file: Option<&PathBuf>, option: &str) -> Result<Vec<(PathBuf, PathBuf)>> {
    let Some(file) = file else {
        return Ok(Vec::new());
    };
    Ok(read_two_column(file, option)?
        .into_iter()
        .map(|(input, index)| (PathBuf::from(input), PathBuf::from(index)))
        .collect())
}

/// `IOUtil.unrollPaths` then, with `TEST_INPUT_READABILITY`,
/// `assertPathsAreReadable`.
fn unrolled(given: &[String], opts: &Options) -> Result<Vec<PathBuf>> {
    let (files, _lists) = crate::gather_bam_files::unroll_with(given, EXTENSIONS)?;
    if opts.test_readability {
        for file in &files {
            assert_readable(file)?;
        }
    }
    Ok(files)
}

/// The tool on its own, from parsed options: `doWork`.
pub fn run_with(inv: &Invocation, opts: &Options) -> Result<ToolOutput> {
    let map = Arc::new(prepare(opts)?);
    let inputs = unrolled(&opts.inputs, opts)?;
    let index1 = index_map(opts.maps.input_index.as_ref(), "INPUT_INDEX_MAP")?;
    let index2 = index_map(opts.maps.second_index.as_ref(), "SECOND_INPUT_INDEX_MAP")?;
    let seconds = unrolled(&opts.second_inputs, opts)?;
    let threads = check_threads(opts.threads)?;
    let left = fingerprint_files(inv, opts, &map, &inputs, &index1, threads)?;
    let right = if opts.second_inputs.is_empty() {
        None
    } else {
        Some(fingerprint_files(
            inv, opts, &map, &seconds, &index2, threads,
        )?)
    };
    crosscheck(opts, &map, left, right, Preread::default())
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let opts = Options::from_invocation(inv)?;
    run_with(inv, &opts)
}

/// The refusals of a chain step, before the first read: the stream is the
/// one input, so a further `INPUT`, `SECOND_INPUT`, a map of files or of
/// indexes, and `REQUIRE_INDEX_FILES` (a stream has no index) are refused.
pub fn check_tap(inv: &Invocation, verb: &str) -> Result<()> {
    let refuse = |option: &str| {
        Err(Error::Usage(format!(
            "{verb} as a chain step reads the chain's stream alone: {option} names further \
             files; run it on its own"
        )))
    };
    if inv.all("INPUT").len() > 1 {
        return refuse("INPUT");
    }
    for option in [
        "SECOND_INPUT",
        "SECOND_INPUT_INDEX_MAP",
        "SECOND_INPUT_SAMPLE_MAP",
        "INPUT_SAMPLE_FILE_MAP",
        "INPUT_INDEX_MAP",
    ] {
        if inv.all(option).iter().any(|v| v != "null") {
            return refuse(option);
        }
    }
    if inv.flag("REQUIRE_INDEX_FILES", false)? {
        return Err(Error::Usage(format!(
            "{verb} as a chain step reads the chain's stream alone: REQUIRE_INDEX_FILES=true \
             asks for an index, and a stream has none; run it on its own"
        )));
    }
    Ok(())
}

/// The tool as a chain tap over the stream's reads.
pub struct Tap {
    engine: Box<Engine<Classic, ReadSink>>,
    map: Arc<HaplotypeMap>,
    opts: Options,
    ahead: Preread,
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
        let left = first_map(vec![fingerprints], 1)?;
        crosscheck(&self.opts, &self.map, left, None, self.ahead)
    }
}

/// A tap of `opts` over a stream with `header`, read as `INPUT`.
pub fn tap(inv: &Invocation, opts: Options, header: &sam::Header) -> Result<Tap> {
    let map = Arc::new(prepare(&opts)?);
    let ahead = Preread::load(&opts)?;
    let input = inv.input.to_string_lossy().into_owned();
    let uri = file_uri(&inv.input)?;
    check_read_group_samples(header, &input, opts.stringency == Stringency::Strict)?;
    let engine =
        fingerprint_reads_with(header, Arc::clone(&map), &input, &uri, opts.read_options())?;
    Ok(Tap {
        engine: Box::new(engine),
        map,
        opts,
        ahead,
    })
}

/// The tool as a chain tap.
pub fn collector(inv: &Invocation, header: &sam::Header) -> Result<Box<dyn Collector>> {
    let opts = Options::from_invocation(inv)?;
    check_tap(inv, "crosscheck-fingerprints")?;
    check_threads(opts.threads)?;
    Ok(pass::boxed(tap(inv, opts, header)?, Ok))
}

#[cfg(test)]
mod tests;
