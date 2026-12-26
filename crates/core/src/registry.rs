//! The tool registry: Picard tools by name, with Picard-style arguments.
//!
//! A tool is a [`Tool`] constant in its own module: the Picard name, the
//! options it takes and a `run` function from [`Invocation`] to
//! [`ToolOutput`]. Adding it to [`TOOLS`] is the only edit outside that
//! module; the command line (`bammetrics <ToolName> I=... O=...`) and the
//! Python binding then both serve it, because both go through
//! [`Tool::execute`]. A tool that reads the BAM once also gives a
//! `collector`, which `CollectMultipleMetrics` runs beside the other
//! programs' collectors on one read of the file.
//!
//! Arguments are the forms Picard 3.5.0 accepts: `KEY=VALUE`, `--KEY VALUE`,
//! `--KEY=VALUE` and `-K VALUE`, with long or short names. An option no
//! entry names is an error, because dropping an option Picard applies would
//! change the numbers silently.

use std::collections::HashMap;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::str::FromStr;

use noodles::sam;

use crate::cram;
use crate::error::{Error, Result};
use crate::metric::ToolOutput;
use crate::pass::{self, Accumulator, Collector, Limits, default_threads};
use crate::sam_text::Stringency;

/// What an option does once recognised.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// Read by the tool through [`Invocation`].
    Value,
    /// The metrics file path ([`Invocation::output`]).
    Output,
    /// Never changes the metrics: accepted, dropped, noted on stderr.
    Ignored(&'static str),
    /// A [`COMMON`] option this tool does not take (Picard's parser
    /// rejects it as unrecognized).
    Rejected,
}

/// The type of an option's value. The verb grammar reads `Bool` options
/// as flags (`--x`, `--no-x`, `--x=false`); the Python stub types the
/// keyword argument from it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Ty {
    Bool,
    Int,
    Float,
    Text,
    Path,
}

impl Ty {
    /// The Python annotation of one value.
    pub fn python(self) -> &'static str {
        match self {
            Ty::Bool => "bool",
            Ty::Int => "int",
            Ty::Float => "float",
            Ty::Text => "str",
            Ty::Path => "_Path",
        }
    }

    /// The placeholder `--help` prints after the flag.
    pub fn placeholder(self) -> &'static str {
        match self {
            Ty::Bool => "",
            Ty::Int => "INT",
            Ty::Float => "NUM",
            Ty::Text => "TEXT",
            Ty::Path => "FILE",
        }
    }
}

/// One option row: its Picard names (the long name first), kind, value
/// type and help text. The row is the only place an option is named: the
/// Picard parser, the verb grammar (`--minimum-pct`), `--help`, the Python
/// keyword argument (`minimum_pct`) and the `bammetrics.pyi` stub all come
/// from it.
#[derive(Clone, Copy, Debug)]
pub struct Opt {
    pub names: &'static [&'static str],
    pub kind: Kind,
    pub ty: Ty,
    /// A Picard collection option: every occurrence adds a value.
    pub repeated: bool,
    /// Picard fails without it.
    pub required: bool,
    /// A path option naming a file the tool writes. Every other path
    /// option names a file it reads, which [`write_files`] refuses to
    /// replace.
    pub written: bool,
    /// An `INPUT` row that is not the tool's main input
    /// (`CollectIlluminaBasecallingMetrics`: the barcode list beside the run
    /// folder): the verb spells it `--input`, Python takes it as `input=`.
    pub secondary: bool,
    pub help: &'static str,
}

impl Opt {
    const fn new(names: &'static [&'static str], kind: Kind, ty: Ty, help: &'static str) -> Self {
        Self {
            names,
            kind,
            ty,
            repeated: false,
            required: false,
            written: false,
            secondary: false,
            help,
        }
    }

    /// An `INPUT` row that is not the main input: [`Tool::takes_input`] is
    /// false, so the verb's positional argument and the Python function's
    /// first arguments are the required rows, and this row is an ordinary
    /// value option (`--input`, `input=`).
    pub const fn secondary(mut self) -> Self {
        self.secondary = true;
        self
    }

    /// The path option names a file the tool writes.
    pub const fn written(mut self) -> Self {
        self.written = true;
        self
    }

    pub const fn bool(names: &'static [&'static str], help: &'static str) -> Self {
        Self::new(names, Kind::Value, Ty::Bool, help)
    }

    pub const fn int(names: &'static [&'static str], help: &'static str) -> Self {
        Self::new(names, Kind::Value, Ty::Int, help)
    }

    pub const fn float(names: &'static [&'static str], help: &'static str) -> Self {
        Self::new(names, Kind::Value, Ty::Float, help)
    }

    pub const fn text(names: &'static [&'static str], help: &'static str) -> Self {
        Self::new(names, Kind::Value, Ty::Text, help)
    }

    pub const fn path(names: &'static [&'static str], help: &'static str) -> Self {
        Self::new(names, Kind::Value, Ty::Path, help)
    }

    /// Every occurrence adds a value (Picard's collection options).
    pub const fn repeated(mut self) -> Self {
        self.repeated = true;
        self
    }

    /// Picard fails without the option.
    pub const fn required(mut self) -> Self {
        self.required = true;
        self
    }

    /// The row with its own `--help` text.
    pub const fn with_help(mut self, help: &'static str) -> Self {
        self.help = help;
        self
    }

    /// The option naming the metrics file. A tool that declares one takes
    /// no `OUTPUT` (Picard's `CollectDuplicateMetrics` writes to `M`).
    pub const fn output(names: &'static [&'static str]) -> Self {
        Self::new(
            names,
            Kind::Output,
            Ty::Path,
            "The metrics file; standard output without one.",
        )
    }

    pub const fn ignored(names: &'static [&'static str], why: &'static str) -> Self {
        Self::new(names, Kind::Ignored(why), Ty::Text, why)
    }

    /// An ignored Picard integer: a value that is not one is an error, as
    /// in Picard.
    pub const fn ignored_int(names: &'static [&'static str], why: &'static str) -> Self {
        Self::new(names, Kind::Ignored(why), Ty::Int, why)
    }

    /// An ignored Picard number: a value that is not one is an error.
    pub const fn ignored_float(names: &'static [&'static str], why: &'static str) -> Self {
        Self::new(names, Kind::Ignored(why), Ty::Float, why)
    }

    /// An ignored Picard boolean (`CREATE_INDEX`): the verb grammar reads
    /// it as a flag, so `--create-index in.bam` keeps the BAM as the input.
    pub const fn ignored_bool(names: &'static [&'static str], why: &'static str) -> Self {
        Self::new(names, Kind::Ignored(why), Ty::Bool, why)
    }

    /// A common option Picard rejects for this tool.
    pub const fn rejected(names: &'static [&'static str]) -> Self {
        Self::new(names, Kind::Rejected, Ty::Text, "")
    }

    /// The Picard long name, `MINIMUM_PCT`.
    pub fn picard(&self) -> &'static str {
        self.names[0]
    }

    /// The verb flag without its dashes, `minimum-pct`.
    pub fn kebab(&self) -> String {
        self.picard().to_ascii_lowercase().replace('_', "-")
    }

    /// The Python keyword argument, `minimum_pct`.
    pub fn kwarg(&self) -> String {
        self.picard().to_ascii_lowercase()
    }

    /// Whether `name` is one of the option's Picard names once normalised
    /// ([`normalize`]): `minimum-pct`, `MINIMUM_PCT` and `m` all name
    /// `MINIMUM_PCT`, whose short name is `M`.
    pub fn matches(&self, name: &str) -> bool {
        let wanted = normalize(name);
        self.names.iter().any(|n| n.eq_ignore_ascii_case(&wanted))
    }
}

/// An option name as the verb grammar compares it: upper case, `-` as `_`.
pub fn normalize(name: &str) -> String {
    name.to_ascii_uppercase().replace('-', "_")
}

/// Options every Picard tool takes from `CommandLineProgram` and
/// `SinglePassSamProgram`. `ASSUME_SORTED=false` fails a file whose header
/// is not coordinate sorted ([`Invocation::single_pass`]); the others change
/// no metric.
pub const COMMON: &[Opt] = &[
    Opt::path(&["INPUT", "I"], "The BAM, CRAM or SAM to read.").required(),
    Opt::output(&["OUTPUT", "O"]),
    Opt::ignored(&["VALIDATION_STRINGENCY"], STRINGENCY_UNREAD),
    Opt::ignored(&["TMP_DIR"], "no temporary files are written"),
    Opt::ignored_bool(&["QUIET"], "progress is not logged"),
    Opt::ignored(&["VERBOSITY"], "progress is not logged"),
    Opt::ignored(&["COMPRESSION_LEVEL"], "no BAM is written"),
    Opt::ignored(&["MAX_RECORDS_IN_RAM"], "records are streamed"),
    Opt::ignored_bool(&["CREATE_INDEX"], "no BAM is written"),
    Opt::ignored_bool(&["CREATE_MD5_FILE"], "no BAM is written"),
    // Picard 3.5.0 has no such option: `Unrecognized option`.
    Opt::rejected(&["GA4GH_CLIENT_SECRETS"]),
    Opt::ignored_bool(&["USE_JDK_DEFLATER", "USE_JDK_INFLATER"], "no JDK codec"),
    Opt::bool(
        &["ASSUME_SORTED", "AS"],
        "false fails a BAM whose header is not coordinate sorted (default true).",
    ),
    Opt::ignored(&["REFERENCE_SEQUENCE", "R"], REFERENCE_UNREAD),
];

/// Why `VALIDATION_STRINGENCY` is ignored for a BAM or a CRAM file. SAM
/// text is checked at the value given ([`Invocation::stringency`]), and
/// then no note is written; nor for a pipe, which may hold SAM text.
pub const STRINGENCY_UNREAD: &str =
    "a BAM or CRAM is not validated; SAM text is checked at the level given";

/// `VALIDATION_STRINGENCY` of a tool that reads no SAM, BAM or CRAM record
/// (bytes, a VCF, a metrics file, a FASTA, a BED): Picard parses the value,
/// nothing reads it, and Python offers no keyword for it. The parser checks
/// it, and the verb's help says so.
pub const STRINGENCY_NO_RECORDS: Opt = Opt::ignored(
    &["VALIDATION_STRINGENCY"],
    "no SAM, BAM or CRAM record is read",
);

/// Why `REFERENCE_SEQUENCE` is ignored by a tool whose metrics do not read
/// it. A CRAM input is decoded with it, and then no note is written.
const REFERENCE_UNREAD: &str = "this metric does not read the reference";

/// `REFERENCE_SEQUENCE` of a tool whose input is no BAM or CRAM (a BED, a
/// VCF, a metrics file): Picard takes it, nothing reads it, and Python
/// offers no keyword for it.
pub const REFERENCE_NOT_DECODED: Opt =
    Opt::ignored(&["REFERENCE_SEQUENCE", "R"], "no BAM or CRAM is read");

/// `METRIC_ACCUMULATION_LEVEL`, the same row in every tool that has it.
pub const LEVEL_OPTION: Opt = Opt::text(
    &["METRIC_ACCUMULATION_LEVEL", "LEVEL"],
    "ALL_READS, SAMPLE, LIBRARY or READ_GROUP; each adds to the default ALL_READS, null clears.",
)
.repeated();

/// `STOP_AFTER` of a `SinglePassSamProgram`.
pub const STOP_AFTER_OPTION: Opt = Opt::int(
    &["STOP_AFTER"],
    "Read only the first N records; 0 reads them all.",
);

/// `ALIGNED_READS_ONLY` of the three by-cycle and quality tools.
pub const ALIGNED_READS_ONLY_OPTION: Opt = Opt::bool(
    &["ALIGNED_READS_ONLY"],
    "Count only aligned reads (default false).",
);

/// `REFERENCE_SEQUENCE` for a tool that reads it when given.
pub const REFERENCE_OPTION: Opt = Opt::path(
    &["REFERENCE_SEQUENCE", "R"],
    "Reference FASTA with a .fai index.",
);

/// Builds a tool's one-pass [`Collector`] from its parsed options and the
/// BAM header (Picard's `SinglePassSamProgram.setup`).
pub type CollectorFn = fn(&Invocation, &sam::Header) -> Result<Box<dyn Collector>>;

/// The Picard face of a tool that has its own exit code or standard
/// output, run without printing: [`Tool::status`].
pub type StatusFn = fn(&Invocation) -> Result<Status>;

/// What a tool's Picard face ends with, printed by none of it: the exit
/// code, the rows, and the text the command prints on standard output
/// (`None` when it prints nothing there). Every file is written and every
/// log line goes through [`crate::log::note`].
#[derive(Clone, Debug, Default)]
pub struct Status {
    pub code: u8,
    pub output: ToolOutput,
    pub stdout: Option<String>,
    /// True when `code` reports a usage error of the tool's own (exit 2 of
    /// `SplitSamByLibrary` for a header with no library), false when it is
    /// the tool's answer (`CheckFingerprint`'s 2, `ValidateSamFile`'s 2).
    pub usage: bool,
}

impl Status {
    /// A completed run with Picard's exit code 0.
    pub fn done(output: ToolOutput, stdout: Option<String>) -> Self {
        Self {
            code: 0,
            output,
            stdout,
            usage: false,
        }
    }

    /// Print [`Status::stdout`] on standard output. A closed standard
    /// output ends the printing, not the run.
    pub fn print(&self) {
        if let Some(text) = &self.stdout {
            let mut out = io::stdout().lock();
            let _ = out.write_all(text.as_bytes()).and_then(|()| out.flush());
        }
    }
}

/// A registered Picard tool.
pub struct Tool {
    /// The Picard class name, e.g. `CollectInsertSizeMetrics`.
    pub name: &'static str,
    /// What the tool returns, one or two sentences: the `tools` listing,
    /// `--help` and the Python docstring.
    pub summary: &'static str,
    /// Options beyond [`COMMON`]; these shadow a common option of the same name.
    pub options: &'static [Opt],
    /// Compute the metrics: the `OUTPUT` file (`None` where Picard writes
    /// none and logs a warning, which `run` prints) and any further files.
    pub run: fn(&Invocation) -> Result<ToolOutput>,
    /// For a tool that reads the BAM once: its collector, so
    /// `CollectMultipleMetrics` can run it on a shared read. `run` is then
    /// [`Invocation::run_collector`] on it.
    pub collector: Option<CollectorFn>,
    /// For a tool whose Picard face has its own exit code, standard output
    /// or log lines (`CompareMetrics`, `ViewSam`): that face without
    /// printing. `None` for a tool whose face is `run` then its files.
    pub status: Option<StatusFn>,
}

/// Every registered tool. One line per tool.
pub const TOOLS: &[&Tool] = &[
    &crate::insert_size::TOOL,
    &crate::alignment_summary::TOOL,
    &crate::quality_yield::TOOL,
    &crate::quality_score_distribution::TOOL,
    &crate::mean_quality_by_cycle::TOOL,
    &crate::base_distribution_by_cycle::TOOL,
    &crate::duplicate_metrics::TOOL,
    &crate::accumulate_quality_yield::TOOL,
    &crate::gc_bias::TOOL,
    &crate::multiple_metrics::TOOL,
    &crate::library_complexity::TOOL,
    &crate::wgs_metrics::TOOL,
    &crate::wgs_metrics::RAW_TOOL,
    &crate::wgs_metrics::NON_ZERO_TOOL,
    &crate::bed_to_interval_list::TOOL,
    &crate::hs_metrics::TOOL,
    &crate::hs_metrics::PCR_TOOL,
    &crate::rna_seq_metrics::TOOL,
    &crate::variant_calling_metrics::TOOL,
    &crate::variant_calling_metrics::ACCUMULATE_TOOL,
    &crate::genotype_concordance::TOOL,
    &crate::compare_metrics::TOOL,
    &crate::create_sequence_dictionary::TOOL,
    &crate::mark_duplicates::TOOL,
    &crate::sequencing_artifact::TOOL,
    &crate::artifact_to_oxog::TOOL,
    &crate::oxog_metrics::TOOL,
    &crate::coverage_gaps::TOOL,
    &crate::sex_check::TOOL,
    &crate::bam_index_stats::TOOL,
    &crate::check_duplicate_marking::TOOL,
    &crate::jumping_library::TOOL,
    &crate::fifo_buffer::TOOL,
    &crate::view_sam::TOOL,
    &crate::sort_sam::TOOL,
    &crate::build_bam_index::TOOL,
    &crate::mt_copy_number::TOOL,
    &crate::exon_coverage::TOOL,
    &crate::adapter_content::TOOL,
    &crate::duplicate_by_tile::TOOL,
    &crate::telomere::TOOL,
    &crate::index_depth::TOOL,
    &crate::add_comments_to_bam::TOOL,
    &crate::replace_sam_header::TOOL,
    &crate::add_oa_tag::TOOL,
    &crate::clean_sam::TOOL,
    &crate::set_nm_md_and_uq_tags::TOOL,
    &crate::set_nm_md_and_uq_tags::ALIAS,
    &crate::add_or_replace_read_groups::TOOL,
    &crate::revert_original_base_qualities_and_add_mate_cigar::TOOL,
    &crate::split_sam_by_library::TOOL,
    &crate::split_sam_by_number_of_reads::TOOL,
    &crate::gather_bam_files::TOOL,
    &crate::calculate_read_group_checksum::TOOL,
    &crate::quality_yield_snvq::TOOL,
    &crate::umi_prevalence::TOOL,
    &crate::rrbs_metrics::TOOL,
    &crate::arrays::baf_regress::TOOL,
    &crate::arrays::verify_id_intensity::TOOL,
    &crate::arrays::variant_calling::TOOL,
    &crate::interval_list_tools::TOOL,
    &crate::interval_list_to_bed::TOOL,
    &crate::vcf_to_interval_list::TOOL,
    &crate::scatter_intervals_by_ns::TOOL,
    &crate::non_n_fasta_size::TOOL,
    &crate::normalize_fasta::TOOL,
    &crate::merge_sam_files::TOOL,
    &crate::reorder_sam::TOOL,
    &crate::fix_mate_information::TOOL,
    &crate::filter_sam_reads::TOOL,
    &crate::downsample_sam::TOOL,
    &crate::position_based_downsample_sam::TOOL,
    &crate::sam_format_converter::TOOL,
    &crate::compare_sams::TOOL,
    &crate::check_terminator_block::TOOL,
    &crate::split_vcfs::TOOL,
    &crate::make_sites_only_vcf::TOOL,
    &crate::make_vcf_sample_name_map::TOOL,
    &crate::rename_sample_in_vcf::TOOL,
    &crate::update_vcf_sequence_dictionary::TOOL,
    &crate::filter_vcf::TOOL,
    &crate::fix_vcf_header::TOOL,
    &crate::gather_vcfs::TOOL,
    &crate::sort_vcf::TOOL,
    &crate::merge_vcfs::TOOL,
    &crate::find_mendelian_violations::TOOL,
    &crate::combine_genotyping_array_vcfs::TOOL,
    &crate::merge_ped_into_vcf::TOOL,
    &crate::lift_over_interval_list::TOOL,
    &crate::liftover_vcf::TOOL,
    &crate::vcf_format_converter::TOOL,
    &crate::extract_sequences::TOOL,
    &crate::sort_gff::TOOL,
    &crate::fastq_to_sam::TOOL,
    &crate::sam_to_fastq::TOOL,
    &crate::revert_sam::TOOL,
    &crate::sam_to_fastq::WITH_TAGS_TOOL,
    &crate::bam_to_bfq::TOOL,
    &crate::mark_illumina_adapters::TOOL,
    &crate::merge_bam_alignment::TOOL,
    &crate::mark_duplicates_with_mate_cigar::TOOL,
    &crate::simple_mark_duplicates_with_mate_cigar::TOOL,
    &crate::umi_aware_mark_duplicates_with_mate_cigar::TOOL,
    &crate::independent_replicate::TOOL,
    &crate::convert_haplotype_database_to_vcf::TOOL,
    &crate::lift_over_haplotype_map::TOOL,
    &crate::check_fingerprint::TOOL,
    &crate::crosscheck_fingerprints::TOOL,
    &crate::crosscheck_read_group_fingerprints::TOOL,
    &crate::cluster_crosscheck_metrics::TOOL,
    &crate::extract_fingerprint::TOOL,
    &crate::extract_fingerprint::IDENTIFY,
    &crate::calculate_fingerprint_metrics::TOOL,
    &crate::validate_sam::TOOL,
    &crate::sam_error_metrics::TOOL,
    &crate::bait_designer::TOOL,
    &crate::quality_yield_flow::TOOL,
    &crate::illumina_lane_metrics::TOOL,
    &crate::check_illumina_directory::TOOL,
    &crate::hiseqx_pf_fail_metrics::TOOL,
    &crate::extract_illumina_barcodes::TOOL,
    &crate::illumina_basecalling_metrics::TOOL,
    &crate::illumina_basecalls_to_fastq::TOOL,
    &crate::illumina_basecalls_to_sam::TOOL,
    &crate::arrays::bpm_to_normalization_manifest_csv::TOOL,
    &crate::arrays::compare_gtc_files::TOOL,
    &crate::arrays::create_extended_illumina_manifest::TOOL,
    &crate::arrays::gtc_to_vcf::TOOL,
    &crate::arrays::vcf_to_adpc::TOOL,
    &crate::fastq_metrics::TOOL,
    &crate::variant_qc::TOOL,
    &crate::stratified_concordance::TOOL,
    &crate::identity_metrics::TOOL,
    &crate::contamination_metrics::TOOL,
    &crate::relatedness_metrics::TOOL,
    &crate::fragment_metrics::TOOL,
];

/// The tool named `name`.
pub fn find(name: &str) -> Option<&'static Tool> {
    TOOLS.iter().copied().find(|t| t.name == name)
}

/// A parsed command line for one tool.
#[derive(Debug, Default)]
pub struct Invocation {
    pub input: PathBuf,
    pub output: Option<PathBuf>,
    /// BGZF decompression workers.
    pub threads: usize,
    /// Values by long option name, one entry per occurrence.
    values: HashMap<&'static str, Vec<String>>,
    /// `StringHeader` command line: the tool and each option as given.
    pub command: String,
    /// One line per ignored option, for standard error.
    pub notes: Vec<String>,
    /// The files the tool reads by name: `INPUT`, `REFERENCE_SEQUENCE` with
    /// its `.fai`, and every path option not marked [`Opt::written`].
    pub inputs: Vec<PathBuf>,
    /// Bytes a sort may hold in memory (`--sort-memory` of a chain); `None`
    /// for a tool run on its own, which counts records only.
    pub sort_memory: Option<usize>,
    /// Set by a face whose user asked for quiet (`-q`, Python): a tool
    /// prints no note of its own on standard error.
    pub quiet: bool,
    /// Every option as given, ignored ones included: the long name and the
    /// value, in command-line order. A tool that writes Picard's command
    /// line into its output (`IntervalListTools` `@PG CL`) rebuilds it
    /// from these.
    pub given: Vec<(&'static str, String)>,
    /// True when Picard parses the arguments with its legacy parser: some
    /// argument is `KEY=VALUE` without a leading dash and none starts with
    /// `-` (`CommandLineSyntaxTranslater.isLegacyPicardStyle`).
    pub legacy_syntax: bool,
}

impl Invocation {
    /// The last value given for `name` (a long option name).
    pub fn get(&self, name: &str) -> Option<&str> {
        self.values.get(name)?.last().map(String::as_str)
    }

    /// Every value given for a repeatable option, in order.
    pub fn all(&self, name: &str) -> &[String] {
        self.values.get(name).map_or(&[], Vec::as_slice)
    }

    /// The parsed last value, or `default` when absent.
    pub fn parse<T: FromStr>(&self, name: &str, default: T) -> Result<T> {
        self.parse_opt(name).map(|v| v.unwrap_or(default))
    }

    /// The parsed last value, `None` when absent.
    pub fn parse_opt<T: FromStr>(&self, name: &str) -> Result<Option<T>> {
        self.get(name)
            .map(|v| {
                v.parse()
                    .map_err(|_| Error::Usage(format!("{name}={v}: not a valid value")))
            })
            .transpose()
    }

    /// A Picard collection option: each value given adds to `default`, and
    /// `null` empties the list so far.
    pub fn list<T: PartialEq>(
        &self,
        name: &str,
        default: Vec<T>,
        parse: impl Fn(&str) -> Result<T>,
    ) -> Result<Vec<T>> {
        picard_list(default, self.all(name), parse)
    }

    /// `STOP_AFTER` (0 when the tool has no such option) and `ASSUME_SORTED`
    /// (default true) as given.
    pub fn limits(&self) -> Result<Limits> {
        let stop_after: i64 = self.parse("STOP_AFTER", 0)?;
        Ok(Limits {
            stop_after: u64::try_from(stop_after).unwrap_or(0),
            assume_sorted: self.flag("ASSUME_SORTED", true)?,
            stringency: self.stringency()?,
            restore_cram_tags: false,
        })
    }

    /// `VALIDATION_STRINGENCY` (default `STRICT`): how SAM text input is
    /// checked ([`crate::sam_text`]). A BAM or a CRAM is read the same at
    /// every value.
    pub fn stringency(&self) -> Result<Stringency> {
        match self.get("VALIDATION_STRINGENCY") {
            None => Ok(Stringency::Strict),
            Some(value) => Stringency::parse(value).ok_or_else(|| {
                Error::Usage(format!(
                    "VALIDATION_STRINGENCY={value}: expected STRICT, LENIENT or SILENT"
                ))
            }),
        }
    }

    /// Read `INPUT` once with [`Invocation::limits`] applied, the
    /// `SinglePassSamProgram` loop.
    pub fn single_pass<A, F>(&self, build: F) -> Result<A::Output>
    where
        A: Accumulator,
        F: FnOnce(&sam::Header) -> Result<A>,
    {
        pass::run_limited(
            &self.input,
            self.reference(),
            self.threads,
            self.limits()?,
            build,
        )
    }

    /// Read `path` whole, no `STOP_AFTER` and no sort check, with the
    /// invocation's workers and reference: the read of a tool that is not
    /// a `SinglePassSamProgram`.
    pub fn read_whole<A, F>(&self, path: &Path, build: F) -> Result<A::Output>
    where
        A: Accumulator,
        F: FnOnce(&sam::Header) -> Result<A>,
    {
        pass::run_limited(
            path,
            self.reference(),
            self.threads,
            Limits {
                stringency: self.stringency()?,
                ..Limits::default()
            },
            build,
        )
    }

    /// `REFERENCE_SEQUENCE` as given, also for a tool whose metrics do not
    /// read it: a CRAM input is decoded with it.
    pub fn reference(&self) -> Option<&Path> {
        self.get("REFERENCE_SEQUENCE").map(Path::new)
    }

    /// [`Invocation::single_pass`] over a tool's collector: the `run` of
    /// every tool that has one.
    pub fn run_collector(&self, build: CollectorFn) -> Result<ToolOutput> {
        self.single_pass(|header| build(self, header))
    }

    /// Read an `INPUT` of `-` from standard input (`/dev/stdin`). The
    /// `StringHeader` command line keeps `-`. Only the verb grammar calls
    /// this: the Picard face reads a file named `-`, as Picard does.
    pub fn read_dash_from_stdin(&mut self) {
        let stdin = "/dev/stdin";
        if self.input == Path::new("-") {
            self.input = PathBuf::from(stdin);
        }
        if let Some(inputs) = self.values.get_mut("INPUT") {
            for input in inputs.iter_mut().filter(|i| *i == "-") {
                *input = stdin.to_owned();
            }
        }
    }

    /// A Picard boolean (`true` or `false`, any case).
    pub fn flag(&self, name: &str, default: bool) -> Result<bool> {
        match self.get(name).map(str::to_ascii_lowercase).as_deref() {
            None => Ok(default),
            Some("true") => Ok(true),
            Some("false") => Ok(false),
            Some(v) => Err(Error::Usage(format!("{name}={v}: expected true or false"))),
        }
    }
}

impl Tool {
    fn lookup(&self, name: &str) -> Option<&'static Opt> {
        let own_output = self.options.iter().any(|o| matches!(o.kind, Kind::Output));
        self.options
            .iter()
            .chain(
                COMMON
                    .iter()
                    .filter(|o| !(own_output && matches!(o.kind, Kind::Output))),
            )
            .find(|o| o.names.contains(&name))
    }

    /// Every option the tool takes: its own rows, then the [`COMMON`] rows
    /// it neither shadows nor rejects. Rejected rows are left out.
    pub fn table(&self) -> Vec<&'static Opt> {
        self.table_with_rejected()
            .into_iter()
            .filter(|o| o.kind != Kind::Rejected)
            .collect()
    }

    /// [`Tool::table`] with the rows the tool rejects kept, for a listing.
    pub fn table_with_rejected(&self) -> Vec<&'static Opt> {
        let own_output = self.options.iter().any(|o| o.kind == Kind::Output);
        let common = COMMON.iter().filter(|c| {
            !(own_output && c.kind == Kind::Output)
                && !self.options.iter().any(|o| o.names.contains(&c.picard()))
        });
        self.options.iter().chain(common).collect()
    }

    /// The row a verb-grammar or Python name refers to ([`Opt::matches`]).
    pub fn option(&self, name: &str) -> Option<&'static Opt> {
        self.table().into_iter().find(|o| o.matches(name))
    }

    /// The row whose name is closest to `name`, for a did-you-mean hint.
    pub fn suggest(&self, name: &str) -> Option<&'static Opt> {
        let table = self.table();
        let names = table.iter().flat_map(|o| o.names.iter().copied());
        let best = did_you_mean(&normalize(name), names)?;
        self.option(best)
    }

    /// The Python keyword of the metrics file: `output`, or the metrics
    /// row's own keyword (`metrics_file`) for a tool whose `OUTPUT` is a
    /// value of its own (`MarkDuplicates` writes its BAM there).
    pub fn metrics_kwarg(&self) -> String {
        let own_output = self
            .options
            .iter()
            .any(|o| o.kind == Kind::Value && o.picard() == "OUTPUT");
        match self.lookup(self.output_name()) {
            Some(metrics) if own_output => metrics.kwarg(),
            _ => "output".to_owned(),
        }
    }

    /// Long name of the option that names the metrics file.
    pub fn output_name(&self) -> &'static str {
        self.options
            .iter()
            .chain(COMMON)
            .find(|o| matches!(o.kind, Kind::Output))
            .map_or("OUTPUT", |o| o.names[0])
    }

    /// Parse `args` (Picard syntax) into an [`Invocation`].
    pub fn parse(&self, args: &[String]) -> Result<Invocation> {
        let mut inv = Invocation {
            threads: default_threads(),
            command: self.name.to_owned(),
            legacy_syntax: args.iter().any(|a| !a.starts_with('-') && a.contains('='))
                && !args.iter().any(|a| a.starts_with('-')),
            ..Invocation::default()
        };
        let mut input = None;
        let mut rest = args.iter();
        while let Some(arg) = rest.next() {
            let dashed = arg.starts_with('-');
            let body = arg.trim_start_matches('-');
            let (name, value) = match body.split_once('=') {
                Some((n, v)) => (n, v.to_owned()),
                // Barclay takes a boolean's value only when one follows: a
                // bare `--UNIQUE` before another option or at the end is true.
                None if dashed
                    && self.lookup(body).is_some_and(|o| o.ty == Ty::Bool)
                    && rest.as_slice().first().is_none_or(|v| v.starts_with('-')) =>
                {
                    (body, "true".to_owned())
                }
                None if dashed => {
                    let v = rest.next().ok_or_else(|| {
                        Error::Usage(format!("{}: {arg} needs a value", self.name))
                    })?;
                    (body, v.clone())
                }
                None => {
                    return Err(Error::Usage(format!(
                        "{}: expected NAME=VALUE, got {arg:?}",
                        self.name
                    )));
                }
            };
            if name == "threads" {
                let threads = value
                    .parse()
                    .map_err(|_| Error::Usage(format!("threads={value}: not a number")))?;
                inv.threads = pass::check_threads(threads)
                    .map_err(|e| Error::Usage(format!("threads={value}: {e}")))?;
                continue;
            }
            let opt = self.lookup(name).ok_or_else(|| {
                Error::Usage(format!(
                    "{}: option {name} is not implemented (it may change the metrics)",
                    self.name
                ))
            })?;
            if matches!(opt.kind, Kind::Rejected) {
                return Err(Error::Usage(format!(
                    "{}: Unrecognized option: {name}",
                    self.name
                )));
            }
            let given_before = match opt.kind {
                Kind::Output => inv.output.is_some(),
                Kind::Value => inv.values.contains_key(opt.names[0]),
                Kind::Ignored(_) | Kind::Rejected => false,
            };
            if given_before && !opt.repeated {
                return Err(Error::Usage(format!(
                    "Option '{}' cannot be specified more than once.",
                    opt.names[0]
                )));
            }
            inv.command.push_str(&format!(" {}={value}", opt.names[0]));
            inv.given.push((opt.names[0], value.clone()));
            match opt.kind {
                Kind::Ignored(why) => {
                    let typed = value == "null"
                        || match opt.ty {
                            Ty::Int => value.parse::<i64>().is_ok(),
                            Ty::Float => value.parse::<f64>().is_ok(),
                            _ => true,
                        };
                    if !typed {
                        return Err(Error::Usage(format!("{name}={value}: not a valid value")));
                    }
                    inv.notes.push(format!("ignoring {name}={value}: {why}"));
                    if opt.names[0] == "REFERENCE_SEQUENCE" {
                        inv.inputs
                            .extend(crate::reference::files_read(Path::new(&value)));
                        inv.values.entry(opt.names[0]).or_default().push(value);
                    } else if opt.names[0] == "VALIDATION_STRINGENCY" {
                        // Picard parses the enum before the tool runs, with
                        // its case: `strict` is refused as `BOGUS` is.
                        if !matches!(value.as_str(), "STRICT" | "LENIENT" | "SILENT" | "null") {
                            return Err(Error::Usage(format!(
                                "{name}={value}: expected STRICT, LENIENT or SILENT"
                            )));
                        }
                        inv.values.entry(opt.names[0]).or_default().push(value);
                    } else if opt.names[0] == "VERBOSITY"
                        && !matches!(
                            value.as_str(),
                            "ERROR" | "WARNING" | "INFO" | "DEBUG" | "null"
                        )
                    {
                        // Picard parses the `LogLevel` before the tool runs.
                        return Err(Error::Usage(format!(
                            "{name}={value}: one of ERROR, WARNING, INFO, DEBUG"
                        )));
                    }
                }
                Kind::Rejected => unreachable!("rejected above"),
                Kind::Output => inv.output = Some(PathBuf::from(&value)),
                Kind::Value => {
                    if opt.names[0] == "INPUT" && !opt.secondary {
                        input = Some(PathBuf::from(&value));
                    }
                    if opt.ty == Ty::Path && !opt.written && value != "null" {
                        if matches!(opt.names[0], "REFERENCE_SEQUENCE" | "REFERENCE") {
                            inv.inputs
                                .extend(crate::reference::files_read(Path::new(&value)));
                        } else {
                            inv.inputs.push(PathBuf::from(&value));
                        }
                    }
                    inv.values.entry(opt.names[0]).or_default().push(value);
                }
            }
        }
        inv.input = match input {
            Some(path) => path,
            None if self.takes_input() => {
                return Err(Error::Usage(format!("{}: INPUT is required", self.name)));
            }
            None => PathBuf::new(),
        };
        if inv
            .all("INPUT")
            .iter()
            .any(|path| cram::may_be_cram(Path::new(path)))
        {
            // A CRAM is decoded with the reference: it is not ignored. A
            // pipe may hold one.
            inv.notes.retain(|note| !note.ends_with(REFERENCE_UNREAD));
        }
        if inv
            .all("INPUT")
            .iter()
            .any(|path| cram::may_be_sam(Path::new(path)))
        {
            // SAM text is checked at the stringency given. A pipe may hold
            // it.
            inv.notes.retain(|note| !note.ends_with(STRINGENCY_UNREAD));
        }
        Ok(inv)
    }

    /// False for a tool that declares `INPUT` as [`Opt::rejected`]
    /// (`GenotypeConcordance` reads `TRUTH_VCF` and `CALL_VCF`) or as
    /// [`Opt::secondary`] (`CollectIlluminaBasecallingMetrics`); its
    /// positional Python arguments then fill its own value options in
    /// declaration order.
    pub fn takes_input(&self) -> bool {
        self.lookup("INPUT")
            .is_some_and(|o| matches!(o.kind, Kind::Value) && !o.secondary)
    }

    /// The long names of the tool's own value options, in declaration
    /// order.
    pub fn value_options(&self) -> impl Iterator<Item = &'static str> {
        self.options
            .iter()
            .filter(|o| matches!(o.kind, Kind::Value))
            .map(|o| o.names[0])
    }

    /// The Picard names of the positional arguments of a tool without
    /// `INPUT`: the required value rows in table order, as the stub lists
    /// them.
    pub fn positional_options(&self) -> Vec<&'static str> {
        python_positional(self)
            .into_iter()
            .map(|opt| opt.names[0])
            .collect()
    }

    /// Parse and compute. The invocation is returned for its output path
    /// and header.
    pub fn execute(&self, args: &[String]) -> Result<(Invocation, ToolOutput)> {
        let inv = self.parse(args)?;
        let output = (self.run)(&inv)?;
        Ok((inv, output))
    }

    /// The command-line entry: compute and write the Picard metrics file to
    /// `OUTPUT`, or standard output without one, and every further file to
    /// its own path; then the exit code ([`ToolOutput::status`]).
    pub fn run_cli(&self, args: &[String]) -> Result<u8> {
        let (inv, output) = self.execute(args)?;
        for note in &inv.notes {
            crate::note!("bammetrics: {note}");
        }
        write_files(&inv, &output)?;
        Ok(output.status)
    }

    /// The Picard face on `args` without printing: [`Tool::status`] when
    /// the tool has one, else [`Tool::run_cli`] with the text it prints on
    /// standard output returned in [`Status::stdout`] and the exit code
    /// [`ToolOutput::status`] in [`Status::code`].
    pub fn call(&self, args: &[String]) -> Result<Status> {
        if let Some(status) = self.status {
            return status(&self.parse(args)?);
        }
        let (inv, output) = self.execute(args)?;
        for note in &inv.notes {
            crate::note!("bammetrics: {note}");
        }
        let stdout = render_files(&inv, &output)?;
        let code = output.status;
        Ok(Status {
            code,
            ..Status::done(output, stdout)
        })
    }
}

/// [`write_files`] with the `OUTPUT` text that has no path returned in
/// place of printed: every other file is written.
pub fn render_files(inv: &Invocation, output: &ToolOutput) -> Result<Option<String>> {
    let Some(main) = output.main.as_ref().filter(|_| inv.output.is_none()) else {
        write_files(inv, output)?;
        return Ok(None);
    };
    let rest = ToolOutput {
        main: None,
        extra: output.extra.clone(),
        status: 0,
    };
    write_files(inv, &rest)?;
    let mut text = Vec::new();
    main.write(main.headers(&inv.command), &mut text)
        .map_err(|source| Error::Output {
            path: PathBuf::from("-"),
            source,
        })?;
    Ok(Some(String::from_utf8_lossy(&text).into_owned()))
}

/// Write a tool's files: `OUTPUT` (standard output without a path) and the
/// extra files, each with the invocation's `StringHeader` lines.
pub fn write_files(inv: &Invocation, output: &ToolOutput) -> Result<()> {
    let targets = output
        .main
        .as_ref()
        .and(inv.output.as_deref())
        .into_iter()
        .chain(output.extra.iter().map(|(path, _)| path.as_path()));
    check_writable(targets, &inv.inputs)?;
    if let Some(main) = &output.main {
        let path = inv.output.as_deref();
        write_to(path, |out| main.write(main.headers(&inv.command), out))?;
    }
    for (path, file) in &output.extra {
        write_to(Some(path), |out| {
            file.write(file.headers(&inv.command), out)
        })?;
    }
    Ok(())
}

/// The device and inode of the file `path` names, links followed.
fn file_id(path: &Path) -> Option<(u64, u64)> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        std::fs::metadata(path).ok().map(|m| (m.dev(), m.ino()))
    }
    #[cfg(not(unix))]
    {
        let _ = path;
        None
    }
}

/// Fail before any file is written when one of `targets` cannot be
/// written, as Picard's `assertFileIsWritable` does for every output first:
/// a directory, a file without write permission, a missing parent
/// directory. A target that is one of `inputs`, by name or by device and
/// inode, fails too, so a run never replaces a file it reads. A symbolic
/// link or a non-regular file another user owns fails with the error its
/// write would give ([`crate::cleanup::refusal`]).
pub fn check_writable<'a>(
    targets: impl IntoIterator<Item = &'a Path>,
    inputs: &[PathBuf],
) -> Result<()> {
    let inputs: Vec<PathBuf> = inputs
        .iter()
        .filter_map(|p| p.canonicalize().ok())
        .collect();
    // A hard link to an input has another name and the same inode.
    let input_ids: Vec<(u64, u64)> = inputs.iter().filter_map(|p| file_id(p)).collect();
    let is_input = |target: &Path| {
        target.canonicalize().is_ok_and(|t| inputs.contains(&t))
            || file_id(target).is_some_and(|id| input_ids.contains(&id))
    };
    for target in targets {
        let output_error = |source| Error::Output {
            path: target.to_path_buf(),
            source,
        };
        if let Some(refused) = crate::cleanup::refusal(target)
            && !is_input(target)
        {
            return Err(output_error(refused));
        }
        match std::fs::metadata(target) {
            Ok(meta) if meta.is_dir() || meta.is_file() => {
                if is_input(target) {
                    return Err(Error::Usage(format!(
                        "{} is an input; writing it would destroy it",
                        target.display()
                    )));
                }
                // Opening for write without truncation changes nothing; a
                // directory fails with the error `File::create` would give.
                std::fs::OpenOptions::new()
                    .write(true)
                    .open(target)
                    .map_err(output_error)?;
            }
            // A device or pipe (`/dev/stdout`) is opened once, when written.
            Ok(_) => {}
            Err(error) if error.kind() == io::ErrorKind::NotFound => {
                if let Some(parent) = target.parent().filter(|p| !p.as_os_str().is_empty()) {
                    std::fs::metadata(parent).map_err(output_error)?;
                }
            }
            Err(error) => return Err(output_error(error)),
        }
    }
    Ok(())
}

/// The values of a Picard collection option applied to its default: each
/// value is added, `null` empties the list so far. A value already in the
/// list is added again; the options that use this only test membership.
pub fn picard_list<T, S: AsRef<str>>(
    default: Vec<T>,
    values: &[S],
    parse: impl Fn(&str) -> Result<T>,
) -> Result<Vec<T>> {
    let mut list = default;
    for value in values {
        if value.as_ref() == "null" {
            list.clear();
        } else {
            list.push(parse(value.as_ref())?);
        }
    }
    Ok(list)
}

/// Run `write` against `path`, or standard output when `path` is `None`.
/// A file is written under a temporary name and renamed over `path` once
/// complete ([`crate::cleanup::AtomicFile`]), so a failed write leaves the
/// old file, or none.
pub fn write_to(
    path: Option<&Path>,
    write: impl FnOnce(&mut BufWriter<Box<dyn Write>>) -> io::Result<()>,
) -> Result<()> {
    let output_error = |source| Error::Output {
        path: path.map_or_else(|| PathBuf::from("-"), Path::to_path_buf),
        source,
    };
    let file = path.map(crate::cleanup::AtomicFile::new);
    let sink: Box<dyn Write> = match &file {
        Some(file) => Box::new(file.create().map_err(output_error)?),
        None => Box::new(io::stdout().lock()),
    };
    let mut out = BufWriter::new(sink);
    write(&mut out).map_err(output_error)?;
    out.flush().map_err(output_error)?;
    drop(out);
    match file {
        Some(file) => file.commit().map_err(output_error),
        None => Ok(()),
    }
}

/// The candidate closest to `word` by edit distance, ignoring case, when it
/// is close enough to be a typo: at most 2 edits, or a third of the word.
pub fn did_you_mean<'a>(
    word: &str,
    candidates: impl IntoIterator<Item = &'a str>,
) -> Option<&'a str> {
    let word = word.to_ascii_lowercase();
    let limit = (word.chars().count() / 3).max(2);
    candidates
        .into_iter()
        .map(|c| (edit_distance(&word, &c.to_ascii_lowercase()), c))
        .filter(|(d, _)| *d <= limit)
        .min_by_key(|(d, _)| *d)
        .map(|(_, c)| c)
}

/// Levenshtein distance over chars.
fn edit_distance(a: &str, b: &str) -> usize {
    let b: Vec<char> = b.chars().collect();
    let mut row: Vec<usize> = (0..=b.len()).collect();
    for (i, ca) in a.chars().enumerate() {
        let mut diagonal = row[0];
        row[0] = i + 1;
        for (j, cb) in b.iter().enumerate() {
            let above = row[j + 1];
            row[j + 1] = (above + 1)
                .min(row[j] + 1)
                .min(diagonal + usize::from(ca != *cb));
            diagonal = above;
        }
    }
    row[b.len()]
}

/// `CollectInsertSizeMetrics` -> `collect_insert_size_metrics`, the Python
/// function name of a tool.
pub fn snake_case(name: &str) -> String {
    let mut out = String::new();
    for (i, c) in name.chars().enumerate() {
        if c.is_ascii_uppercase() {
            if i > 0 {
                out.push('_');
            }
            out.push(c.to_ascii_lowercase());
        } else {
            out.push(c);
        }
    }
    out
}

/// First line of the generated block in `bammetrics.pyi`.
pub const STUB_BEGIN: &str = "# BEGIN registry tools: generated from crates/core/src/registry.rs (UPDATE_PYI=1 cargo test -p bammetrics-core python_stubs)";
/// Last line of the generated block.
pub const STUB_END: &str = "# END registry tools";

/// The Python annotation of one row's keyword argument.
fn python_annotation(opt: &Opt) -> String {
    let one = opt.ty.python();
    if opt.repeated {
        format!("{one} | Sequence[{one}]")
    } else {
        one.to_owned()
    }
}

/// `text` wrapped to lines of at most `width` characters, each indented.
pub fn wrap(text: &str, indent: &str, width: usize) -> Vec<String> {
    let mut lines = Vec::new();
    let mut line = String::new();
    for word in text.split_whitespace() {
        if !line.is_empty() && indent.len() + line.len() + 1 + word.len() > width {
            lines.push(format!("{indent}{line}"));
            line.clear();
        }
        if !line.is_empty() {
            line.push(' ');
        }
        line.push_str(word);
    }
    if !line.is_empty() {
        lines.push(format!("{indent}{line}"));
    }
    lines
}

/// One keyword argument of a tool's Python function, as `bammetrics.pyi`
/// lists it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PyKeyword {
    /// The Python name: `minimum_pct`, or `output` for the metrics file.
    pub name: String,
    /// The Picard long name of its option row.
    pub picard: &'static str,
    /// The annotation of a given value, without `| None`.
    pub annotation: String,
    /// The call must give it: the stub writes no default.
    pub required: bool,
    /// The row names the tool's metrics file.
    pub output: bool,
}

/// The positional arguments of a tool's Python function: its `INPUT`, or
/// the required value rows of a tool without one.
fn python_positional(tool: &Tool) -> Vec<&'static Opt> {
    let takes_input = tool.takes_input();
    tool.table()
        .into_iter()
        .filter(|opt| {
            if takes_input {
                opt.picard() == "INPUT"
            } else {
                opt.kind == Kind::Value && opt.required
            }
        })
        .collect()
}

/// The keyword arguments of a tool's Python function, in stub order: one
/// per value row of [`Tool::table`] that is not positional (`output` for
/// the metrics file), and `reference_sequence` where it only decodes a
/// CRAM. The generated stub and the Python `step` both read this list.
pub fn python_keywords(tool: &Tool) -> Vec<PyKeyword> {
    let positional = python_positional(tool);
    let mut keywords = Vec::new();
    for opt in tool.table() {
        if positional.iter().any(|p| p.picard() == opt.picard()) {
            continue;
        }
        let (name, annotation, required) = match opt.kind {
            Kind::Output => (tool.metrics_kwarg(), "_Path".to_owned(), opt.required),
            Kind::Value => (opt.kwarg(), python_annotation(opt), opt.required),
            // The metrics do not read it, a CRAM input is decoded with it.
            Kind::Ignored(REFERENCE_UNREAD) if opt.picard() == "REFERENCE_SEQUENCE" => {
                (opt.kwarg(), "_Path".to_owned(), false)
            }
            // A BAM ignores it, SAM text is checked at it.
            Kind::Ignored(STRINGENCY_UNREAD) => (opt.kwarg(), "str".to_owned(), false),
            Kind::Ignored(_) | Kind::Rejected => continue,
        };
        keywords.push(PyKeyword {
            name,
            picard: opt.picard(),
            annotation,
            required,
            output: opt.kind == Kind::Output,
        });
    }
    keywords
}

/// The `bammetrics.pyi` entry of one tool: its positional inputs, one
/// keyword argument per [`python_keywords`] row, and the summary as the
/// docstring. `None` leaves an option out, so Picard's default applies.
pub fn python_stub(tool: &Tool) -> String {
    let mut params = Vec::new();
    for opt in python_positional(tool) {
        let ty = if opt.picard() == "INPUT" && opt.repeated {
            "_Paths".to_owned()
        } else {
            python_annotation(opt)
        };
        params.push(format!("{}: {ty}", opt.kwarg()));
    }
    let keywords = python_keywords(tool);
    if !keywords.is_empty() {
        params.push("*".to_owned());
    }
    for keyword in keywords {
        params.push(if keyword.required {
            format!("{}: {}", keyword.name, keyword.annotation)
        } else {
            format!("{}: {} | None = None", keyword.name, keyword.annotation)
        });
    }
    let mut text = format!("def {}(\n", snake_case(tool.name));
    for param in params {
        text.push_str(&format!("    {param},\n"));
    }
    text.push_str(&format!(") -> Rows[{}]:\n", python_row_type(tool)));
    let mut doc = wrap(&format!("{}: {}", tool.name, tool.summary), "    ", 88);
    doc[0] = format!("    \"\"\"{}", doc[0].trim_start());
    let last = doc.len() - 1;
    doc[last].push_str("\"\"\"");
    for line in doc {
        text.push_str(&line);
        text.push('\n');
    }
    text
}

/// The Python type of one row: a `TypedDict` written by hand in
/// `bammetrics.pyi` for a tool whose columns are fixed, a plain dict for a
/// tool whose columns follow the Picard class.
fn python_row_type(tool: &Tool) -> &'static str {
    if tool.name == crate::bam_index_stats::TOOL.name
        || tool.name == crate::build_bam_index::TOOL.name
    {
        crate::bam_index_stats::PYTHON_ROW
    } else {
        "dict[str, Any]"
    }
}

/// The generated block of `bammetrics.pyi`: every tool in [`TOOLS`] order,
/// between [`STUB_BEGIN`] and [`STUB_END`].
pub fn python_stubs() -> String {
    let mut text = format!(
        "{STUB_BEGIN}\n# Each returns its rows as dicts keyed by Picard's column names in a Rows, \
         whose .exit_code is the command's exit code; output= also writes the files.\n"
    );
    for tool in TOOLS {
        text.push('\n');
        text.push_str(&python_stub(tool));
    }
    text.push('\n');
    text.push_str(STUB_END);
    text.push('\n');
    text
}

/// The functions of the R package that `bindings/r/R/bammetrics.R` writes
/// by hand; [`r_namespace`] exports them beside the tool functions.
pub const R_EXPORTS: &[&str] = &[
    "bm_chain",
    "bm_job_cancel",
    "bm_job_start",
    "bm_job_wait",
    "bm_read_table",
    "bm_run_tool",
    "bm_tools",
    "bm_version",
];

/// First line of `bindings/r/R/tools.R` and `bindings/r/NAMESPACE`.
pub const R_HEADER: &str = "# Generated from crates/core/src/registry.rs (UPDATE_R=1 cargo test -p bammetrics-core r_functions); do not edit.";

/// R's reserved words, which an argument name may not be.
const R_RESERVED: &[&str] = &[
    "if", "else", "repeat", "while", "function", "for", "next", "break", "in", "TRUE", "FALSE",
    "NULL", "Inf", "NaN", "NA",
];

/// An R argument name: the Python name, `_` added to a reserved word.
fn r_argument(name: &str) -> String {
    if R_RESERVED.contains(&name) {
        format!("{name}_")
    } else {
        name.to_owned()
    }
}

/// The R type of a Python annotation, for the `@param` line.
fn r_type(annotation: &str) -> &'static str {
    let one = annotation.split(" | ").next().unwrap_or(annotation);
    let base = match one {
        "bool" => "logical",
        "int" => "integer",
        "float" => "numeric",
        _ => "character",
    };
    if annotation.contains("Sequence[") {
        match base {
            "logical" => "logical vector",
            "integer" => "integer vector",
            "numeric" => "numeric vector",
            _ => "character vector",
        }
    } else {
        base
    }
}

/// The R function of one tool: the positional inputs of its Python
/// function, then one argument per [`python_keywords`] row, `NULL` for an
/// option left out. It returns the data.frame of the first metrics file.
pub fn r_function(tool: &Tool) -> String {
    let positional = python_positional(tool);
    let keywords = python_keywords(tool);
    let mut text = String::new();
    for line in wrap(&format!("{}: {}", tool.name, tool.summary), "#' ", 90) {
        text.push_str(&line);
        text.push('\n');
    }
    let mut params = Vec::new();
    let mut items = Vec::new();
    for opt in &positional {
        let name = r_argument(&opt.kwarg());
        let ty = if opt.repeated {
            r_type(&format!("{} | Sequence[x]", opt.ty.python()))
        } else {
            r_type(opt.ty.python())
        };
        text.push_str(&format!(
            "#' @param {name} {ty} (Picard {})\n",
            opt.picard()
        ));
        items.push(format!("{} = {name}", opt.picard()));
        params.push(name);
    }
    for keyword in &keywords {
        let name = r_argument(&keyword.name);
        text.push_str(&format!(
            "#' @param {name} {} (Picard {})\n",
            r_type(&keyword.annotation),
            keyword.picard
        ));
        items.push(format!("{} = {name}", keyword.picard));
        params.push(if keyword.required {
            name
        } else {
            format!("{name} = NULL")
        });
    }
    text.push_str(
        "#' @return the data.frame of the first metrics file; attribute `documents` holds every \
         file, `reply` the call's reply.\n#' @export\n",
    );
    text.push_str(&format!(
        "{} <- function({}) {{\n  .bm_tool(\"{}\", list({}))\n}}\n",
        snake_case(tool.name),
        params.join(", "),
        tool.name,
        items.join(", ")
    ));
    text
}

/// `bindings/r/R/tools.R`: one R function per tool of [`TOOLS`], in order.
pub fn r_functions() -> String {
    let mut text = format!("{R_HEADER}\n");
    for tool in TOOLS {
        text.push('\n');
        text.push_str(&r_function(tool));
    }
    text
}

/// `bindings/r/NAMESPACE`: the hand-written functions of [`R_EXPORTS`],
/// then one `export()` line per tool function.
pub fn r_namespace() -> String {
    let mut text = format!("{R_HEADER}\nuseDynLib(bammetrics, .registration = TRUE)\n");
    for name in R_EXPORTS {
        text.push_str(&format!("export({name})\n"));
    }
    for tool in TOOLS {
        text.push_str(&format!("export({})\n", snake_case(tool.name)));
    }
    text
}

#[cfg(test)]
mod tests {
    use super::*;

    fn strings(args: &[&str]) -> Vec<String> {
        args.iter().map(|s| (*s).to_owned()).collect()
    }

    fn tool() -> &'static Tool {
        find("CollectInsertSizeMetrics").expect("registered")
    }

    #[test]
    fn picard_and_dashed_forms_agree() {
        let forms = [
            strings(&["I=x.bam", "O=out.txt", "M=0.5"]),
            strings(&["--INPUT", "x.bam", "--OUTPUT=out.txt", "-M", "0.5"]),
            strings(&["--I=x.bam", "-O", "out.txt", "--MINIMUM_PCT", "0.5"]),
        ];
        for args in forms {
            let inv = tool().parse(&args).expect("parses");
            assert_eq!(inv.input, Path::new("x.bam"));
            assert_eq!(inv.output.as_deref(), Some(Path::new("out.txt")));
            assert_eq!(inv.get("MINIMUM_PCT"), Some("0.5"));
            assert_eq!(
                inv.command,
                "CollectInsertSizeMetrics INPUT=x.bam OUTPUT=out.txt MINIMUM_PCT=0.5"
            );
        }
    }

    /// Picard 3.5.0 takes `--INCLUDE_DUPLICATES` alone as true, before
    /// another option or at the end; a value that follows is its value.
    #[test]
    fn a_bare_dashed_boolean_is_true() {
        for args in [
            strings(&["--INPUT", "x.bam", "--INCLUDE_DUPLICATES", "-O", "o"]),
            strings(&["--INPUT", "x.bam", "-O", "o", "--INCLUDE_DUPLICATES"]),
            strings(&[
                "--INPUT",
                "x.bam",
                "--INCLUDE_DUPLICATES",
                "true",
                "-O",
                "o",
            ]),
        ] {
            let inv = tool().parse(&args).expect("parses");
            assert_eq!(inv.get("INCLUDE_DUPLICATES"), Some("true"), "{args:?}");
            assert_eq!(inv.output.as_deref(), Some(Path::new("o")), "{args:?}");
        }
        let inv = tool()
            .parse(&strings(&[
                "--INPUT",
                "x.bam",
                "--INCLUDE_DUPLICATES",
                "false",
            ]))
            .expect("parses");
        assert_eq!(inv.get("INCLUDE_DUPLICATES"), Some("false"));
        // A value option still needs its value.
        assert!(tool().parse(&strings(&["--INPUT", "x.bam", "-M"])).is_err());
    }

    #[test]
    fn repeated_options_keep_every_value() {
        let inv = tool()
            .parse(&strings(&[
                "I=x.bam",
                "LEVEL=SAMPLE",
                "METRIC_ACCUMULATION_LEVEL=READ_GROUP",
            ]))
            .expect("parses");
        assert_eq!(
            inv.all("METRIC_ACCUMULATION_LEVEL"),
            ["SAMPLE", "READ_GROUP"]
        );
    }

    /// Picard's parser: `Option 'MINIMUM_PCT' cannot be specified more than once.`
    #[test]
    fn a_single_option_given_twice_is_an_error() {
        for args in [
            ["I=x.bam", "M=0.5", "MINIMUM_PCT=0.1"],
            ["I=x.bam", "I=y.bam", "M=0.5"],
            ["I=x.bam", "O=a.txt", "OUTPUT=b.txt"],
        ] {
            let err = tool().parse(&strings(&args)).expect_err("given twice");
            assert!(
                matches!(err, Error::Usage(_)) && err.to_string().contains("more than once"),
                "{args:?}: {err}"
            );
        }
        let inv = tool()
            .parse(&strings(&["I=x.bam", "QUIET=true", "QUIET=false"]))
            .expect("an ignored option may repeat (Picard's TMP_DIR is a list)");
        assert_eq!(inv.notes.len(), 2);
    }

    #[test]
    fn plumbing_is_noted_and_unknown_options_are_errors() {
        let inv = tool()
            .parse(&strings(&["I=x.bam", "QUIET=true", "R=ref.fa"]))
            .expect("parses");
        assert_eq!(inv.notes.len(), 2);
        let inv = tool()
            .parse(&strings(&["I=-", "VALIDATION_STRINGENCY=SILENT"]))
            .expect("parses");
        assert!(
            inv.notes.is_empty(),
            "a pipe may hold SAM text: {:?}",
            inv.notes
        );
        let err = tool()
            .parse(&strings(&["I=x.bam", "STOP_AFTER=10"]))
            .expect_err("unknown");
        assert!(err.to_string().contains("STOP_AFTER"));
        let err = tool().parse(&strings(&["bam"])).expect_err("bare word");
        assert!(err.to_string().contains("NAME=VALUE"));
        let err = tool().parse(&strings(&["O=o.txt"])).expect_err("no input");
        assert!(err.to_string().contains("INPUT"));
    }

    #[test]
    fn typed_getters_name_the_bad_option() {
        let inv = tool()
            .parse(&strings(&["I=x.bam", "INCLUDE_DUPLICATES=maybe", "W=abc"]))
            .expect("parses");
        assert!(inv.flag("INCLUDE_DUPLICATES", false).is_err());
        let err = inv
            .parse_opt::<i64>("HISTOGRAM_WIDTH")
            .expect_err("not a number");
        assert!(err.to_string().contains("HISTOGRAM_WIDTH"));
        assert!(inv.flag("MISSING", true).expect("default"));
    }

    /// `bammetrics.pyi` holds [`python_stubs`] between its markers, so the
    /// stub and the option table cannot disagree. `UPDATE_PYI=1` rewrites
    /// the block.
    #[test]
    fn python_stubs() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../bammetrics.pyi");
        let text = std::fs::read_to_string(&path).expect("bammetrics.pyi");
        let begin = text.find(STUB_BEGIN).expect("begin marker");
        let end = text.find(STUB_END).expect("end marker") + STUB_END.len() + 1;
        let generated = super::python_stubs();
        if std::env::var_os("UPDATE_PYI").is_some() {
            let updated = format!("{}{generated}{}", &text[..begin], &text[end..]);
            std::fs::write(&path, updated).expect("write bammetrics.pyi");
            return;
        }
        assert_eq!(
            &text[begin..end],
            generated,
            "bammetrics.pyi is stale: UPDATE_PYI=1 cargo test -p bammetrics-core python_stubs"
        );
    }

    /// `bindings/r/R/tools.R` and `bindings/r/NAMESPACE` hold
    /// [`r_functions`] and [`r_namespace`], so the R package and the
    /// option table cannot disagree. `UPDATE_R=1` rewrites both.
    #[test]
    fn r_functions() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../bindings/r");
        let files = [
            (root.join("R/tools.R"), super::r_functions()),
            (root.join("NAMESPACE"), super::r_namespace()),
        ];
        for (path, generated) in files {
            if std::env::var_os("UPDATE_R").is_some() {
                std::fs::write(&path, &generated).expect("write the R file");
                continue;
            }
            let text = std::fs::read_to_string(&path).unwrap_or_default();
            assert!(
                text == generated,
                "{} is stale: UPDATE_R=1 cargo test -p bammetrics-core r_functions",
                path.display()
            );
        }
    }

    #[test]
    fn r_functions_cover_every_tool_once() {
        let text = super::r_functions();
        assert_eq!(text.matches(" <- function(").count(), TOOLS.len());
        let namespace = super::r_namespace();
        assert_eq!(
            namespace.matches("export(").count(),
            TOOLS.len() + R_EXPORTS.len()
        );
        assert!(text.contains("collect_insert_size_metrics <- function(input, "));
    }

    #[test]
    fn path_options_that_name_outputs_are_written() {
        let mut wrong = Vec::new();
        for tool in TOOLS {
            for opt in tool.table() {
                let name = opt.picard();
                // OUTPUT_MAP (RevertSam) is a table the tool reads.
                let looks_written = (name.contains("OUT") && name != "OUTPUT_MAP")
                    || name.starts_with("PER_")
                    || name == "GAPS_FILE"
                    || name == "REJECT"
                    || name == "VCF_DIR"
                    || name == "SECOND_END_FASTQ"
                    || name == "UNPAIRED_FASTQ"
                    || name == "ANALYSIS_DIR"
                    || name.ends_with("METRICS_FILE")
                    // The two files beside the manifest and the ADPC that the
                    // two arrays tools write.
                    || matches!(
                        name,
                        "REPORT_FILE" | "BAD_ASSAYS_FILE" | "SAMPLES_FILE" | "NUM_MARKERS_FILE"
                    );
                if opt.kind == Kind::Value && opt.ty == Ty::Path && opt.written != looks_written {
                    wrong.push(format!("{}: {name} written={}", tool.name, opt.written));
                }
            }
        }
        assert!(wrong.is_empty(), "{wrong:#?}");
    }

    #[test]
    fn an_output_that_is_an_input_or_a_directory_is_refused_first() {
        let dir = std::env::temp_dir().join(format!("bammetrics-writable-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let input = dir.join("in.txt");
        std::fs::write(&input, "keep").unwrap();
        let fresh = dir.join("fresh.txt");
        let error = check_writable(
            [fresh.as_path(), input.as_path()],
            std::slice::from_ref(&input),
        );
        assert!(error.unwrap_err().to_string().contains("is an input"));
        assert_eq!(std::fs::read_to_string(&input).unwrap(), "keep");
        let error = check_writable([dir.as_path()], &[]).unwrap_err();
        assert!(matches!(error, Error::Output { .. }), "{error}");
        let error = check_writable([dir.join("no/such/file").as_path()], &[]).unwrap_err();
        assert!(matches!(error, Error::Output { .. }), "{error}");
        assert!(check_writable([fresh.as_path(), Path::new("/dev/stdout")], &[]).is_ok());
        assert!(!fresh.exists());
        std::fs::remove_file(&input).unwrap();
        std::fs::remove_dir(&dir).unwrap();
    }

    /// A link another user owns fails the check with the error its write
    /// gives. The test needs such a link (`/etc` on macOS, `/bin` on a
    /// merged-usr Linux) and passes without one.
    #[cfg(unix)]
    #[test]
    fn a_link_owned_by_another_user_is_refused_before_the_write() {
        let foreign = ["/tmp", "/etc", "/var", "/bin", "/sbin", "/lib"]
            .into_iter()
            .map(Path::new)
            .find(|p| crate::cleanup::refusal(p).is_some());
        let Some(link) = foreign else {
            return;
        };
        let error = check_writable([link], &[]).unwrap_err();
        assert!(matches!(error, Error::Output { .. }), "{error}");
        let written = write_to(Some(link), |_| Ok(())).unwrap_err();
        assert_eq!(error.to_string(), written.to_string());
        assert!(
            error
                .to_string()
                .ends_with("owned by another user; not written in place"),
            "{error}"
        );
    }

    #[test]
    fn a_thread_count_over_the_maximum_is_a_usage_error() {
        let tool = &crate::insert_size::TOOL;
        let args = |threads: &str| vec!["I=in.bam".to_owned(), format!("threads={threads}")];
        assert_eq!(tool.parse(&args("256")).unwrap().threads, pass::MAX_THREADS);
        for value in ["257", "100000000"] {
            let error = tool.parse(&args(value)).unwrap_err();
            assert!(matches!(error, Error::Usage(_)), "{error}");
            assert_eq!(
                error.to_string(),
                format!("threads={value}: more than the maximum of 256 threads")
            );
        }
    }

    #[test]
    fn every_row_has_help_and_one_meaning_per_name() {
        for tool in TOOLS {
            assert!(!tool.summary.is_empty(), "{}: no summary", tool.name);
            let table = tool.table();
            for opt in &table {
                assert!(
                    !opt.help.is_empty(),
                    "{}: {} has no help",
                    tool.name,
                    opt.picard()
                );
                for name in opt.names {
                    let rows = table.iter().filter(|o| o.matches(name)).count();
                    assert_eq!(rows, 1, "{}: {name} names {rows} rows", tool.name);
                    // The Picard face resolves the name to the same row.
                    assert_eq!(
                        tool.lookup(name).map(Opt::picard),
                        Some(opt.picard()),
                        "{}: {name}",
                        tool.name
                    );
                }
            }
        }
    }

    #[test]
    fn spellings_name_one_row() {
        let tool = tool();
        for spelling in ["minimum-pct", "MINIMUM_PCT", "Minimum_Pct", "M", "m"] {
            assert_eq!(tool.option(spelling).map(Opt::picard), Some("MINIMUM_PCT"));
        }
        let pct = tool.option("M").expect("row");
        assert_eq!(pct.kebab(), "minimum-pct");
        assert_eq!(pct.kwarg(), "minimum_pct");
        assert_eq!(pct.ty, Ty::Float);
        assert_eq!(
            tool.option("LEVEL").map(|o| (o.picard(), o.repeated)),
            Some(("METRIC_ACCUMULATION_LEVEL", true))
        );
        assert!(
            tool.option("STOP_AFTER").is_none(),
            "not a CollectInsertSizeMetrics option"
        );
        let dup = find("CollectDuplicateMetrics").expect("registered");
        assert!(
            dup.option("o").is_none(),
            "OUTPUT is replaced by METRICS_FILE"
        );
        assert_eq!(dup.option("m").map(Opt::picard), Some("METRICS_FILE"));
    }

    #[test]
    fn did_you_mean_finds_the_typo_only() {
        let tool = tool();
        assert_eq!(
            tool.suggest("minmum-pct").map(Opt::picard),
            Some("MINIMUM_PCT")
        );
        assert_eq!(
            tool.suggest("deviation").map(Opt::picard),
            Some("DEVIATIONS")
        );
        assert_eq!(
            tool.suggest("histogram-widht").map(Opt::picard),
            Some("HISTOGRAM_WIDTH")
        );
        assert!(tool.suggest("reference-sequence-file-name").is_none());
        assert_eq!(did_you_mean("tols", ["tools", "presets"]), Some("tools"));
        assert_eq!(did_you_mean("xyz", ["tools", "presets"]), None);
    }

    #[test]
    fn stdin_dash_is_read_from_dev_stdin_with_the_header_kept() {
        let mut inv = tool().parse(&strings(&["I=-"])).expect("parses");
        inv.read_dash_from_stdin();
        assert_eq!(inv.input, Path::new("/dev/stdin"));
        assert_eq!(inv.all("INPUT"), ["/dev/stdin"]);
        assert_eq!(inv.command, "CollectInsertSizeMetrics INPUT=-");
    }

    #[test]
    fn a_tool_with_its_own_output_option_takes_no_output() {
        let dup = find("CollectDuplicateMetrics").expect("registered");
        assert_eq!(dup.output_name(), "METRICS_FILE");
        assert_eq!(tool().output_name(), "OUTPUT");
        let inv = dup
            .parse(&strings(&["I=x.bam", "M=d.txt", "AS=false"]))
            .expect("parses");
        assert_eq!(inv.output.as_deref(), Some(Path::new("d.txt")));
        assert!(!inv.flag("ASSUME_SORTED", true).expect("bool"));
        let err = dup
            .parse(&strings(&["I=x.bam", "O=d.txt"]))
            .expect_err("no OUTPUT");
        assert!(err.to_string().contains("option O "));
    }

    /// A secondary `INPUT` row (the barcode list of
    /// `CollectIlluminaBasecallingMetrics`) is no positional input: the
    /// required rows are, `input` is a keyword, `I=` and `INPUT=` still
    /// parse, and every other tool keeps its `INPUT` as before.
    #[test]
    fn secondary_input_not_positional() {
        let tool = &crate::illumina_basecalling_metrics::TOOL;
        assert!(!tool.takes_input());
        assert_eq!(
            tool.positional_options(),
            ["BASECALLS_DIR", "LANE", "READ_STRUCTURE"]
        );
        let keywords: Vec<String> = python_keywords(tool).into_iter().map(|k| k.name).collect();
        assert!(keywords.contains(&"input".to_owned()), "{keywords:?}");
        assert!(python_stub(tool).contains("    input: _Path | None = None,"));
        for spelling in ["I=list.txt", "INPUT=list.txt"] {
            let inv = tool
                .parse(&strings(&["B=dir", "L=1", "RS=8B", spelling]))
                .expect("parses");
            assert_eq!(inv.get("INPUT"), Some("list.txt"));
            assert_eq!(inv.input, PathBuf::new());
            assert!(inv.inputs.contains(&PathBuf::from("list.txt")));
        }
        for other in TOOLS.iter().filter(|t| t.name != tool.name) {
            let main = other
                .table()
                .iter()
                .any(|o| o.picard() == "INPUT" && o.kind == Kind::Value);
            assert_eq!(other.takes_input(), main, "{}", other.name);
            assert!(other.table().iter().all(|o| !o.secondary), "{}", other.name);
        }
    }
}
