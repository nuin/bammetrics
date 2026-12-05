//! Picard 3.5.0 `LiftoverVcf`: the records of a VCF lifted from one
//! reference to another over a UCSC chain file, the lifted ones sorted into
//! `OUTPUT` and the others in `REJECT`.
//!
//! - Each record's span (`POS` to `END`, else to the end of `REF`) is
//!   lifted by [`crate::liftover::Lifter`] at `LIFTOVER_MIN_MATCH`. No lift
//!   (no chain, or two) is rejected `NoTarget`; a lift whose length is not
//!   the `REF` length `IndelStraddlesMultipleIntervals`; a target contig
//!   the `.dict` of `REFERENCE_SEQUENCE` lacks `NoTarget`, and the run then
//!   fails unless `WARN_ON_MISSING_CONTIG`. The record itself is lifted as
//!   [`crate::vcf::lift`] says.
//! - `OUTPUT`'s header is the input's lines less `##reference`, the
//!   `##contig` lines of the target dictionary, `SwappedAlleles` and
//!   `ReverseComplementedAlleles` (and `Original*` under
//!   `WRITE_ORIGINAL_POSITION`), a line added only when none holds its
//!   `ID`, and `##reference=file:` and the target's absolute path. The
//!   reject header is the input's with the four filters and
//!   `AttemptedLocus` and `AttemptedAlleles`.
//! - The lifted records are sorted as Picard's `SortingCollection` sorts
//!   them (contig of the target dictionary, then `POS`, ties in Picard's
//!   order, [`crate::sort_vcf`]), and `OUTPUT` gets its `.idx` or `.tbi`;
//!   `DISABLE_SORT` writes them as lifted, with no index. The rejects are
//!   written in input order.
//! - The target is read one contig at a time through its `.fai`, two
//!   contigs held at most; Picard loads every contig. A FASTA without a
//!   `.fai` is read whole, as Picard reads it.
//! - `OUTPUT`, its index and `REJECT` are renamed into place as one set
//!   after the last record: a failed run leaves none (Picard leaves a
//!   header-only `OUTPUT` and a partial `REJECT`).
//! - The summary lines of Picard's log are printed on standard error as
//!   `LEVEL\tLiftoverVcf\ttext`, `VERBOSITY` honoured.
//!
//! In a chain the tool is a transform of a VCF stream ([`variant_transform`],
//! stream `lifted`): a barrier that holds the lifted lines until the stream
//! ends, or streams them under `DISABLE_SORT`; `REJECT` is a file of the step.

use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::error::{Error, Result};
use crate::liftover::{ChainSet, Lifter, Query};
use crate::metric::ToolOutput;
use crate::reference::Reference;
use crate::registry::{self, Invocation, Opt, Tool};
use crate::sam_text::Stringency;
use crate::sort_vcf::Pushing;
use crate::spill::{DirRef, TempDir};
use crate::split_vcfs::{self, WriterOptions};
use crate::stage::variant::{BuildVariantTransform, VariantTransform, VcfLine};
use crate::stage::{Counters, Products};
use crate::vcf::lift::{self, Lift, LiftOptions, Lifting};
use crate::vcf::sort::{SortedItems, VcfSorter};
use crate::vcf::{self, Count, Encoder, SequenceRecord, StructuredLine, VcfHeader, VcfLines};
use crate::vcf_writer::{VcfFormat, VcfOptions, VcfWriter};

pub const TOOL: Tool = Tool {
    name: "LiftoverVcf",
    summary: "no rows; OUTPUT gets the records of INPUT lifted over CHAIN onto \
              REFERENCE_SEQUENCE, sorted by the target dictionary, and REJECT the records that \
              did not lift, each with its reason as a filter.",
    options: &[
        Opt::path(
            &["INPUT", "I"],
            "The VCF to lift (plain, gzip or BGZF by its first bytes).",
        )
        .required(),
        Opt::path(
            &["OUTPUT", "O"],
            "The lifted VCF: block-compressed for a name ending in .gz, .bgz, .gzip or .bgzf, \
             plain for .vcf; a .tbi or .idx beside it unless DISABLE_SORT.",
        )
        .written()
        .required(),
        Opt::path(
            &["CHAIN", "C"],
            "The UCSC chain file from the input's reference to the target (gzip by its name).",
        )
        .required(),
        Opt::path(
            &["REJECT"],
            "The VCF of the records that did not lift, each with its reason as a filter.",
        )
        .written()
        .required(),
        Opt::path(
            &["REFERENCE_SEQUENCE", "R"],
            "The target FASTA, with its .fai and .dict.",
        )
        .required(),
        Opt::bool(
            &["WARN_ON_MISSING_CONTIG", "WMC"],
            "A lift onto a contig the target dictionary lacks is rejected and the run goes on \
             (default false: the run fails).",
        ),
        Opt::bool(
            &["LOG_FAILED_INTERVALS", "LFI"],
            "Log each record a chain covers below LIFTOVER_MIN_MATCH (default true).",
        ),
        Opt::bool(
            &["WRITE_ORIGINAL_POSITION"],
            "Add OriginalContig and OriginalStart to each lifted record (default false).",
        ),
        Opt::bool(
            &["WRITE_ORIGINAL_ALLELES"],
            "Add OriginalAlleles to a lifted record whose alleles changed; its header line comes \
             with WRITE_ORIGINAL_POSITION only (default false).",
        ),
        Opt::float(
            &["LIFTOVER_MIN_MATCH"],
            "The fraction of a record's bases a chain must cover (default 1.0).",
        ),
        Opt::bool(
            &["ALLOW_MISSING_FIELDS_IN_HEADER"],
            "Write a key the header lacks in place of failing (default false).",
        ),
        Opt::bool(
            &["RECOVER_SWAPPED_REF_ALT"],
            "Lift a biallelic SNP whose ALT is the target's base with REF and ALT swapped \
             (default false: rejected).",
        ),
        Opt::text(
            &["TAGS_TO_REVERSE"],
            "INFO keys set to 1 - x on a swapped record; each adds to the default AF, null \
             clears.",
        )
        .repeated(),
        Opt::text(
            &["TAGS_TO_DROP"],
            "INFO keys removed from a swapped record; each adds to the default MAX_AF, null \
             clears.",
        )
        .repeated(),
        Opt::bool(
            &["DISABLE_SORT"],
            "Write the lifted records in input order, with no index (default false).",
        ),
        Opt::int(
            &["MAX_RECORDS_IN_RAM"],
            "The runs of Picard's sort, which order records of one place; 1 or more (default \
             500000).",
        ),
        INDEX_OPTION,
        split_vcfs::COMPRESSION_OPTION,
        split_vcfs::MD5_OPTION,
        Opt::path(
            &["TMP_DIR"],
            "Directory for the sorted runs (default: the system temporary directory).",
        )
        .repeated(),
        Opt::text(
            &["VALIDATION_STRINGENCY"],
            "STRICT (default), LENIENT or SILENT: past MAX_RECORDS_IN_RAM a key the header \
             lacks passes the sort; the writers check every key at every level.",
        ),
        Opt::text(
            &["VERBOSITY"],
            "ERROR, WARNING, INFO (default) or DEBUG: the least level of the log lines printed.",
        ),
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
    ],
    run: run_tool,
    collector: None,
    status: None,
};

const INDEX_OPTION: Opt = Opt::bool(
    &["CREATE_INDEX"],
    "true with DISABLE_SORT fails as in Picard; the sorted OUTPUT gets its .tbi or .idx \
     whatever it says (default false).",
);

/// Picard's `MAX_RECORDS_IN_RAM` default.
pub const DEFAULT_RECORDS_IN_RAM: i64 = 500_000;

/// The level of a log line, `VERBOSITY` the least printed.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Level {
    Error,
    Warning,
    Info,
    Debug,
}

impl Level {
    fn parse(text: &str) -> Result<Self> {
        match text {
            "ERROR" => Ok(Self::Error),
            "WARNING" => Ok(Self::Warning),
            "INFO" => Ok(Self::Info),
            "DEBUG" => Ok(Self::Debug),
            other => Err(Error::Usage(format!(
                "VERBOSITY={other}: one of ERROR, WARNING, INFO, DEBUG"
            ))),
        }
    }

    fn name(self) -> &'static str {
        match self {
            Self::Error => "ERROR",
            Self::Warning => "WARNING",
            Self::Info => "INFO",
            Self::Debug => "DEBUG",
        }
    }
}

/// Where the log lines go: standard error, at `VERBOSITY`, none when quiet.
#[derive(Clone, Copy, Debug)]
pub struct Log {
    level: Level,
    quiet: bool,
}

impl Log {
    fn line(&self, level: Level, class: &str, text: &str) {
        if !self.quiet && level <= self.level {
            crate::note!("{}\t{class}\t{text}", level.name());
        }
    }
}

/// Every option the tool takes.
#[derive(Clone, Debug)]
pub struct Options {
    pub input: PathBuf,
    pub output: PathBuf,
    pub chain: PathBuf,
    pub reject: PathBuf,
    pub reference: PathBuf,
    pub warn_on_missing_contig: bool,
    pub log_failed: bool,
    pub min_match: f64,
    pub write_original_position: bool,
    pub write_original_alleles: bool,
    pub allow_missing: bool,
    pub recover_swapped: bool,
    pub reverse: Vec<String>,
    pub drop: Vec<String>,
    pub disable_sort: bool,
    pub records_in_ram: i64,
    pub tmp: Vec<PathBuf>,
    pub stringency: Stringency,
    pub writer: WriterOptions,
    pub log: Log,
}

/// A Picard collection: each value given adds to the default, `null`
/// empties the list so far (Picard 3.5.0 run: `TAGS_TO_REVERSE=AF2` still
/// reverses `AF`).
fn adding(inv: &Invocation, name: &str, default: &str) -> Result<Vec<String>> {
    inv.list(name, vec![default.to_owned()], |v| Ok(v.to_owned()))
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let path = |name: &str| {
            inv.get(name)
                .map(PathBuf::from)
                .ok_or_else(|| Error::Usage(format!("{name} is required")))
        };
        let min_match = match inv.get("LIFTOVER_MIN_MATCH") {
            None => 1.0,
            Some(text) => crate::java::parse_double(text).map_err(|_| {
                Error::Usage(format!("LIFTOVER_MIN_MATCH={text}: not a valid value"))
            })?,
        };
        Ok(Self {
            input: path("INPUT")?,
            // A chain step has none: its VCF is the write step's.
            output: inv.get("OUTPUT").map(PathBuf::from).unwrap_or_default(),
            chain: path("CHAIN")?,
            reject: path("REJECT")?,
            reference: path("REFERENCE_SEQUENCE")?,
            warn_on_missing_contig: inv.flag("WARN_ON_MISSING_CONTIG", false)?,
            log_failed: inv.flag("LOG_FAILED_INTERVALS", true)?,
            min_match,
            write_original_position: inv.flag("WRITE_ORIGINAL_POSITION", false)?,
            write_original_alleles: inv.flag("WRITE_ORIGINAL_ALLELES", false)?,
            allow_missing: inv.flag("ALLOW_MISSING_FIELDS_IN_HEADER", false)?,
            recover_swapped: inv.flag("RECOVER_SWAPPED_REF_ALT", false)?,
            reverse: adding(inv, "TAGS_TO_REVERSE", "AF")?,
            drop: adding(inv, "TAGS_TO_DROP", "MAX_AF")?,
            disable_sort: inv.flag("DISABLE_SORT", false)?,
            records_in_ram: inv.parse("MAX_RECORDS_IN_RAM", DEFAULT_RECORDS_IN_RAM)?,
            tmp: inv.all("TMP_DIR").iter().map(PathBuf::from).collect(),
            stringency: inv.stringency()?,
            writer: WriterOptions::from_invocation_with(inv, false)?,
            log: Log {
                level: inv.get("VERBOSITY").map_or(Ok(Level::Info), Level::parse)?,
                quiet: inv.quiet,
            },
        })
    }

    fn lift_options(&self) -> LiftOptions {
        LiftOptions {
            write_original_position: self.write_original_position,
            write_original_alleles: self.write_original_alleles,
            recover_swapped: self.recover_swapped,
            reverse: self.reverse.clone(),
            drop: self.drop.clone(),
            allow_missing: self.allow_missing,
        }
    }

    /// The `CREATE_INDEX` and `DISABLE_SORT` conflict, as Picard reports it.
    fn check_index(&self) -> Result<()> {
        if self.writer.create_index && self.disable_sort {
            return Err(Error::Metric(
                "CREATE_INDEX=true and DISABLE_SORT=true are mutually exclusive.".to_owned(),
            ));
        }
        Ok(())
    }

    /// The options of `OUTPUT`: an index unless `DISABLE_SORT`.
    fn output_options(&self) -> Result<VcfOptions> {
        let mut options = self.writer.for_output("OUTPUT", &self.output)?;
        options.index = !self.disable_sort;
        Ok(options)
    }

    /// The options of `REJECT`: no index.
    fn reject_options(&self) -> Result<VcfOptions> {
        let mut options = self.writer.for_output("REJECT", &self.reject)?;
        options.index = false;
        Ok(options)
    }
}

/// `File.getAbsolutePath`.
fn absolute(path: &Path) -> PathBuf {
    if path.is_absolute() {
        return path.to_path_buf();
    }
    std::env::current_dir().map_or_else(|_| path.to_path_buf(), |dir| dir.join(path))
}

/// `File.toURI().toString()`: `file:` and the absolute path.
pub fn reference_uri(path: &Path) -> Result<String> {
    let uri = crate::create_sequence_dictionary::file_uri(&absolute(path))?;
    Ok(match uri.strip_prefix("file://") {
        Some(rest) => format!("file:{rest}"),
        None => uri,
    })
}

/// The target: its dictionary and its bases, two contigs held at most
/// when it has a `.fai`, else every contig, as Picard holds them.
pub struct Target {
    path: PathBuf,
    records: Vec<SequenceRecord>,
    bases: Bases,
}

/// The target contigs held through the `.fai`: the two most recently
/// used, so a main contig and its alternates do not reload each other.
const HELD_CONTIGS: usize = 2;

/// Where the target's bases come from.
enum Bases {
    /// Through the `.fai`: the line of each dictionary name, the contigs
    /// read last.
    Indexed {
        places: HashMap<String, usize>,
        reference: Box<Reference>,
        /// The contigs read, least recently used first.
        held: Vec<(String, Vec<u8>)>,
    },
    /// A FASTA without a `.fai`, read whole as Picard's walker reads it.
    Whole(HashMap<String, Vec<u8>>),
}

impl Target {
    /// The target FASTA, its `.dict` (Picard's error without one) and its
    /// `.fai` when there is one.
    pub fn open(path: &Path) -> Result<Self> {
        let Some(dictionary) = crate::indexed_fasta::dictionary_path(path)? else {
            return Err(Error::Metric(format!(
                "Reference {} must have an associated Dictionary .dict file in the same \
                 directory.",
                absolute(path).display()
            )));
        };
        let sequences = crate::update_vcf_sequence_dictionary::extract_dictionary(
            &dictionary,
            Stringency::Silent,
            false,
        )?
        .unwrap_or_default();
        let fai = crate::indexed_fasta::fai_path(path);
        let bases = if fai.exists() {
            let entries = crate::indexed_fasta::read_index(&fai)?;
            let mut by_name: HashMap<&str, usize> = HashMap::with_capacity(entries.len());
            for (at, entry) in entries.iter().enumerate() {
                by_name.entry(entry.name.as_str()).or_insert(at);
            }
            let mut places = HashMap::with_capacity(sequences.len());
            for sequence in &sequences {
                let Some(&at) = by_name.get(sequence.name.as_str()) else {
                    return Err(missing_entry(&sequence.name));
                };
                places.insert(sequence.name.clone(), at);
            }
            Bases::Indexed {
                places,
                reference: Box::new(Reference::open_unchecked(path)?),
                held: Vec::new(),
            }
        } else {
            Bases::Whole(read_whole(path, &sequences)?)
        };
        Ok(Self {
            path: path.to_path_buf(),
            records: crate::update_vcf_sequence_dictionary::sequence_records(&sequences),
            bases,
        })
    }

    /// The dictionary holds `contig`.
    pub fn has(&self, contig: &str) -> bool {
        match &self.bases {
            Bases::Indexed { places, .. } => places.contains_key(contig),
            Bases::Whole(contigs) => contigs.contains_key(contig),
        }
    }

    /// The bases of `contig`, which the dictionary holds.
    pub fn bases(&mut self, contig: &str) -> Result<&[u8]> {
        match &mut self.bases {
            Bases::Whole(contigs) => Ok(contigs.get(contig).map_or(&[][..], Vec::as_slice)),
            Bases::Indexed {
                places,
                reference,
                held,
            } => {
                match held.iter().position(|(name, _)| name == contig) {
                    Some(at) => {
                        let used = held.remove(at);
                        held.push(used);
                    }
                    None => {
                        let bases = reference.load(places[contig])?;
                        if held.len() == HELD_CONTIGS {
                            held.remove(0);
                        }
                        held.push((contig.to_owned(), bases));
                    }
                }
                Ok(&held[held.len() - 1].1)
            }
        }
    }
}

/// `IndexedFastaSequenceFile.getSequence` of a name the `.fai` lacks.
fn missing_entry(name: &str) -> Error {
    Error::Metric(format!("Unable to find entry for contig: {name}"))
}

/// Every sequence of a FASTA without a `.fai`, in dictionary order, as
/// `ReferenceSequenceFileWalker.get` reads them: each cut at the
/// dictionary's length, each name checked against the dictionary's.
fn read_whole(
    path: &Path,
    sequences: &[crate::bed_to_interval_list::Sequence],
) -> Result<HashMap<String, Vec<u8>>> {
    let mut reader = crate::fasta_reader::FastaReader::open(path, true)?;
    let mut contigs = HashMap::with_capacity(sequences.len());
    for sequence in sequences {
        let mut bases = Vec::new();
        let known = u64::try_from(sequence.length).ok();
        let name = reader
            .next_sequence_with(known, |chunk| bases.extend_from_slice(chunk))?
            .ok_or_else(|| missing_entry(&sequence.name))?;
        if name != sequence.name {
            return Err(Error::Metric(format!(
                "Sequence name mismatch at the reference: {name} is not {} of the dictionary",
                sequence.name
            )));
        }
        contigs.insert(name, bases);
    }
    Ok(contigs)
}

/// The header of `OUTPUT`: the input's lines less `##reference`, the target
/// dictionary, the lines the lift adds and `##reference`.
pub fn output_header(input: &VcfHeader, target: &Target, original: bool) -> Result<VcfHeader> {
    let lines = input
        .sorted_lines()
        .map_err(Error::Metric)?
        .into_iter()
        .filter(|line| line.key() != "reference")
        .collect();
    // `getSampleNamesInOrder`: the names sorted (Picard 3.5.0 run on a VCF
    // whose columns are not).
    let mut samples = input.samples().to_vec();
    samples.sort_by(|a, b| vcf::java_compare(a, b));
    let mut header = VcfHeader::from_lines(lines, samples).map_err(Error::Metric)?;
    header
        .set_sequence_dictionary(&target.records)
        .map_err(Error::Metric)?;
    let info = |id: &str, number: Count, ty: &str, description: &str| StructuredLine::Info {
        id: id.to_owned(),
        number,
        ty: ty.to_owned(),
        description: description.to_owned(),
    };
    if original {
        header.add_if_absent(info(
            "OriginalContig",
            Count::Fixed(1),
            "String",
            "The name of the source contig/chromosome prior to liftover.",
        ));
        header.add_if_absent(info(
            "OriginalStart",
            Count::Fixed(1),
            "String",
            "The position of the variant on the source contig prior to liftover.",
        ));
        header.add_if_absent(info(
            "OriginalAlleles",
            Count::R,
            "String",
            "A list of the original alleles (including REF) of the variant prior to liftover.  \
             If the alleles were not changed during liftover, this attribute will be omitted.",
        ));
    }
    header.add_if_absent(info(
        "SwappedAlleles",
        Count::Fixed(0),
        "Flag",
        "The REF and the ALT alleles have been swapped in liftover due to changes in the \
         reference. It is possible that not all INFO annotations reflect this swap, and in the \
         genotypes, only the GT, PL, and AD fields have been modified. You should check the \
         TAGS_TO_REVERSE parameter that was used during the LiftOver to be sure.",
    ));
    header.add_if_absent(info(
        "ReverseComplementedAlleles",
        Count::Fixed(0),
        "Flag",
        "The REF and the ALT alleles have been reverse complemented in liftover since the \
         mapping from the previous reference to the current one was on the negative strand.",
    ));
    header.add_other_if_absent("reference", &reference_uri(&target.path)?);
    Ok(header)
}

/// The header of `REJECT`: the input's, with the four filters and the two
/// `Attempted` keys.
pub fn reject_header(input: &VcfHeader) -> VcfHeader {
    let mut header = input.clone();
    for (id, description) in [
        (
            lift::CANNOT_LIFT_OVER,
            "Liftover of a variant that needed reverse-complementing failed for unknown reasons.",
        ),
        (
            lift::NO_TARGET,
            "Variant could not be lifted between genome builds.",
        ),
        (
            lift::MISMATCHED_REF_ALLELE,
            "Reference allele does not match reference genome sequence after liftover.",
        ),
        (
            lift::INDEL_STRADDLES,
            "Reference allele in Indel is straddling multiple intervals in the chain, and so the \
             results are not well defined.",
        ),
    ] {
        header.add_if_absent(StructuredLine::Filter {
            id: id.to_owned(),
            description: description.to_owned(),
        });
    }
    for (id, description) in [
        (
            "AttemptedLocus",
            "The locus of the variant in the TARGET prior to failing due to reference allele \
             mismatching to the target reference.",
        ),
        (
            "AttemptedAlleles",
            "The alleles of the variant in the TARGET prior to failing due to reference allele \
             mismatching to the target reference.",
        ),
    ] {
        header.add_if_absent(StructuredLine::Info {
            id: id.to_owned(),
            number: Count::Fixed(1),
            ty: "String".to_owned(),
            description: description.to_owned(),
        });
    }
    header
}

/// The counters of the summary.
#[derive(Debug, Default)]
pub struct Summary {
    pub total: u64,
    pub failed_liftover: u64,
    pub failed_allele_check: u64,
    pub swaps: u64,
    lifted_by_source: BTreeMap<JavaKey, u64>,
    lifted_by_target: BTreeMap<JavaKey, u64>,
    rejects_by_contig: BTreeMap<JavaKey, u64>,
}

/// A contig name in `String.compareTo` order.
#[derive(Clone, Debug, PartialEq, Eq)]
struct JavaKey(String);

impl PartialOrd for JavaKey {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for JavaKey {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        vcf::java_compare(&self.0, &other.0)
    }
}

fn bump(map: &mut BTreeMap<JavaKey, u64>, key: &str) {
    *map.entry(JavaKey(key.to_owned())).or_default() += 1;
}

/// `DecimalFormat("0.0000%")`: the percent with four decimals, half even;
/// `NaN` for 0/0.
pub fn percent(value: f64) -> String {
    if value.is_nan() {
        return "NaN".to_owned();
    }
    format!("{:.4}%", value * 100.0)
}

impl Summary {
    /// The lines after the last record, with their levels, as Picard logs
    /// them.
    pub fn lines(&self, recovered: bool) -> Vec<(Level, String)> {
        let mut lines = vec![
            (Level::Info, format!("Processed {} variants.", self.total)),
            (
                Level::Info,
                format!("{} variants failed to liftover.", self.failed_liftover),
            ),
            (
                Level::Info,
                format!(
                    "{} variants lifted over but had mismatching reference alleles after lift \
                     over.",
                    self.failed_allele_check
                ),
            ),
            (
                Level::Info,
                format!(
                    "{} of variants were not successfully lifted over and written to the output.",
                    percent(
                        (self.failed_liftover + self.failed_allele_check) as f64
                            / self.total as f64
                    )
                ),
            ),
            (Level::Info, "liftover success by source contig:".to_owned()),
        ];
        let mut contigs: Vec<&JavaKey> = self
            .lifted_by_source
            .keys()
            .chain(self.rejects_by_contig.keys())
            .collect();
        contigs.sort();
        contigs.dedup();
        for contig in contigs {
            let success = self.lifted_by_source.get(contig).copied().unwrap_or(0);
            let fail = self.rejects_by_contig.get(contig).copied().unwrap_or(0);
            lines.push((
                Level::Info,
                format!(
                    "{}: {success} / {} ({})",
                    contig.0,
                    success + fail,
                    percent(success as f64 / (success + fail) as f64)
                ),
            ));
        }
        lines.push((Level::Info, "lifted variants by target contig:".to_owned()));
        for (contig, count) in &self.lifted_by_target {
            lines.push((Level::Info, format!("{}: {count}", contig.0)));
        }
        if self.lifted_by_target.is_empty() {
            lines.push((Level::Info, "no successfully lifted variants".to_owned()));
        }
        if recovered {
            lines.push((
                Level::Info,
                format!(
                    "{} variants were lifted by swapping REF/ALT alleles.",
                    self.swaps
                ),
            ));
        } else {
            lines.push((
                Level::Warning,
                format!(
                    "{} variants with a swapped REF/ALT were identified, but were not recovered.  \
                     See RECOVER_SWAPPED_REF_ALT and associated caveats.",
                    self.swaps
                ),
            ));
        }
        lines
    }
}

/// What one record became.
pub enum Outcome {
    /// A lifted line, every key the output header lacks kept.
    Lifted(String),
    /// A line of the reject file.
    Rejected(String),
    /// A line the codec skips.
    Skip,
}

/// The lift of one run: the chains, the target, the headers and the
/// counters.
pub struct Liftover {
    chains: ChainSet,
    target: Target,
    lifting: Lifting,
    output: Arc<VcfHeader>,
    reject: Arc<VcfHeader>,
    min_match: f64,
    warn_on_missing_contig: bool,
    log_failed: bool,
    pub log: Log,
    pub summary: Summary,
    pub recover_swapped: bool,
}

impl Liftover {
    /// The run of `opts` on records read under `input`, the chains and the
    /// target read first.
    pub fn new(opts: &Options, input: Arc<VcfHeader>) -> Result<Self> {
        let chains = ChainSet::read(&opts.chain)?;
        opts.log.line(
            Level::Info,
            "LiftoverVcf",
            "Loading up the target reference genome.",
        );
        let target = Target::open(&opts.reference)?;
        Self::with(opts, input, chains, target)
    }

    fn with(
        opts: &Options,
        input: Arc<VcfHeader>,
        chains: ChainSet,
        target: Target,
    ) -> Result<Self> {
        let output = Arc::new(output_header(
            &input,
            &target,
            opts.write_original_position,
        )?);
        let reject = Arc::new(reject_header(&input));
        Ok(Self {
            chains,
            target,
            lifting: Lifting::new(
                input,
                Arc::clone(&output),
                Arc::clone(&reject),
                opts.lift_options(),
            ),
            output,
            reject,
            min_match: opts.min_match,
            warn_on_missing_contig: opts.warn_on_missing_contig,
            log_failed: opts.log_failed,
            log: opts.log,
            summary: Summary::default(),
            recover_swapped: opts.recover_swapped,
        })
    }

    pub fn output_header(&self) -> &Arc<VcfHeader> {
        &self.output
    }

    pub fn reject_header(&self) -> &Arc<VcfHeader> {
        &self.reject
    }

    /// Lift one record line.
    pub fn process(&mut self, line: &str) -> Result<Outcome> {
        self.process_with(line, None)
    }

    /// [`Run::process`] of a line read from a BCF with its side record.
    pub fn process_with(
        &mut self,
        line: &str,
        side: Option<Arc<crate::bcf::SideRecord>>,
    ) -> Result<Outcome> {
        self.lifting.set_side(side);
        let Some(source) = self.lifting.read(line).map_err(Error::Metric)? else {
            return Ok(Outcome::Skip);
        };
        self.summary.total += 1;
        let contig = source.site.contig.clone();
        let name = format!("{contig}:{}-{}", source.site.start, source.site.end);
        let query = Query {
            contig: &contig,
            start: source.site.start,
            end: source.site.end,
            negative: false,
            name: Some(&name),
        };
        let log = self.log;
        let mut lifter = Lifter::new(&self.chains, move |text: &str| {
            log.line(Level::Info, "LiftOver", text);
        });
        lifter.log_failed = self.log_failed;
        let lifted = lifter.lift(&query, self.min_match)?;
        drop(lifter);
        let reject = |this: &mut Self, reason: &str| -> Result<Outcome> {
            this.summary.failed_liftover += 1;
            bump(&mut this.summary.rejects_by_contig, &contig);
            Ok(Outcome::Rejected(
                this.lifting
                    .reject(&source, reason)
                    .map_err(Error::Metric)?,
            ))
        };
        let Some(target) = lifted else {
            return reject(self, lift::NO_TARGET);
        };
        let length = i64::from(target.end) - i64::from(target.start) + 1;
        if source.reference().len() as i64 != length {
            return reject(self, lift::INDEL_STRADDLES);
        }
        if !self.target.has(&target.contig) {
            let outcome = reject(self, lift::NO_TARGET)?;
            let message = format!(
                "Encountered a contig, {} that is not part of the target reference.",
                target.contig
            );
            if !self.warn_on_missing_contig {
                return Err(Error::Metric(message));
            }
            self.log.line(Level::Warning, "LiftoverVcf", &message);
            return Ok(outcome);
        }
        let bases = self.target.bases(&target.contig)?;
        match self
            .lifting
            .lift(&source, &target, bases)
            .map_err(Error::Metric)?
        {
            Lift::Lifted {
                line,
                contig: destination,
                swapped,
                warnings,
            } => {
                for warning in &warnings {
                    self.log.line(Level::Warning, "LiftoverUtils", warning);
                }
                if swapped {
                    self.summary.swaps += 1;
                }
                bump(&mut self.summary.lifted_by_source, &contig);
                bump(&mut self.summary.lifted_by_target, &destination);
                Ok(Outcome::Lifted(line))
            }
            Lift::Rejected {
                line,
                cannot,
                swap_seen,
            } => {
                if swap_seen {
                    self.summary.swaps += 1;
                }
                if cannot {
                    self.summary.failed_liftover += 1;
                } else {
                    self.summary.failed_allele_check += 1;
                }
                bump(&mut self.summary.rejects_by_contig, &contig);
                Ok(Outcome::Rejected(line))
            }
        }
    }

    /// Print the summary lines.
    pub fn log_summary(&self) {
        for (level, text) in self.summary.lines(self.recover_swapped) {
            self.log.line(level, "LiftoverVcf", &text);
        }
    }
}

/// The checks before any file is opened: readable inputs, writable
/// outputs that are no input and not each other.
fn check_files(opts: &Options) -> Result<()> {
    VcfFormat::of(&opts.output)?;
    VcfFormat::of(&opts.reject)?;
    crate::gather_bam_files::check_readable(&[
        opts.input.clone(),
        opts.reference.clone(),
        opts.chain.clone(),
    ])?;
    let outputs = opts.output_options()?.files(&opts.output);
    let rejects = opts.reject_options()?.files(&opts.reject);
    for a in &outputs {
        if let Some(b) = rejects
            .iter()
            .find(|b| *b == a || crate::mark_duplicates::same_file(a, b))
        {
            return Err(Error::Usage(format!(
                "OUTPUT and REJECT both write {} ({}): give each its own file",
                a.display(),
                b.display()
            )));
        }
    }
    let mut read = vec![opts.input.clone(), opts.chain.clone()];
    read.extend(crate::indexed_fasta::files_read(&opts.reference));
    if let Ok(Some(dictionary)) = crate::indexed_fasta::dictionary_path(&opts.reference) {
        read.push(dictionary);
    }
    registry::check_writable(outputs.iter().chain(&rejects).map(PathBuf::as_path), &read)
}

/// The sort of the lifted lines, its directory with it.
struct Sort {
    pushing: Pushing<'static>,
    _dir: Arc<TempDir>,
}

impl Sort {
    /// True when the lifted records keep their side records to the
    /// writer: Picard's sort holds at most `records_in_ram` records in
    /// memory and writes more as VCF text, read back
    /// ([`crate::sort_vcf::Encoding::keeps_side`]).
    fn keeps_side(&self, records_in_ram: i64) -> bool {
        u64::try_from(records_in_ram).is_ok_and(|max| self.pushing.count() <= max)
    }

    fn new(opts: &Options, output: &VcfHeader) -> Result<Self> {
        let comparator = crate::sort_vcf::sort_checks_of(output, opts.records_in_ram)?;
        let dir = Arc::new(vcf::sort::temp_dir(&opts.tmp));
        let limit = usize::try_from(opts.records_in_ram)
            .unwrap_or(crate::sort_vcf::SORT_RECORDS)
            .min(crate::sort_vcf::SORT_RECORDS);
        Ok(Self {
            pushing: Pushing::new(
                VcfSorter::shared(Arc::clone(&dir), limit, opts.writer.threads),
                DirRef::Shared(Arc::clone(&dir)),
                comparator,
                opts.records_in_ram,
            ),
            _dir: dir,
        })
    }
}

/// The writer's encoder of the lifted lines: every key checked under the
/// output header unless `ALLOW_MISSING_FIELDS_IN_HEADER`.
fn writer_encoder(output: &VcfHeader, allow_missing: bool) -> Encoder {
    let mut encoder = Encoder::new(output);
    encoder.allow_missing_fields(allow_missing);
    encoder
}

/// Encode a lifted `line` for the writer.
fn encoded(encoder: &Encoder, output: &VcfHeader, line: &str) -> Result<String> {
    let mut out = String::with_capacity(line.len());
    encoder
        .encode(output, line, &mut out)
        .map_err(Error::Metric)?;
    Ok(out)
}

/// Run the tool: the summary's counters.
pub fn liftover(opts: &Options) -> Result<Summary> {
    if opts.output.as_os_str().is_empty() {
        return Err(Error::Usage("OUTPUT is required".to_owned()));
    }
    check_files(opts)?;
    opts.check_index()?;
    let mut lines = VcfLines::open(&opts.input)?;
    let input = lines.take_header()?;
    let mut run = Liftover::new(opts, input)?;
    let output = Arc::clone(run.output_header());
    let mut reject = VcfWriter::create_shared(
        &opts.reject,
        Arc::clone(run.reject_header()),
        opts.reject_options()?,
    )?;
    let encoder = writer_encoder(&output, opts.allow_missing);
    let mut direct = if opts.disable_sort {
        Some(VcfWriter::create_shared(
            &opts.output,
            Arc::clone(&output),
            opts.output_options()?,
        )?)
    } else {
        None
    };
    let mut sort = if opts.disable_sort {
        None
    } else {
        Some(Sort::new(opts, &output)?)
    };
    opts.log.line(
        Level::Info,
        "LiftoverVcf",
        if opts.disable_sort {
            "Lifting variants over and writing the output file. Variants will not be sorted."
        } else {
            "Lifting variants over and sorting (not yet writing the output file.)"
        },
    );
    let mut line = String::new();
    let mut side = None;
    while lines.next_line_with_side(&mut line, &mut side)? {
        let side = side.take();
        match run.process_with(&line, side.clone())? {
            Outcome::Skip => {}
            Outcome::Rejected(text) => reject.write_encoded_with(&text, side.as_deref())?,
            Outcome::Lifted(text) => match (&mut direct, &mut sort) {
                (Some(writer), _) => writer
                    .write_encoded_with(&encoded(&encoder, &output, &text)?, side.as_deref())?,
                (None, Some(sort)) => sort.pushing.push_with(0, &text, side)?,
                (None, None) => unreachable!("a lift sorts or writes"),
            },
        }
    }
    run.log_summary();
    let reject = reject.stage()?;
    let writer = match (direct, sort) {
        (Some(writer), _) => writer,
        (None, Some(sort)) => {
            opts.log.line(
                Level::Info,
                "LiftoverVcf",
                "Writing out sorted records to final VCF.",
            );
            sort.pushing.check(false)?;
            let keeps_side = sort.keeps_side(opts.records_in_ram);
            let mut writer = VcfWriter::create_shared(
                &opts.output,
                Arc::clone(&output),
                opts.output_options()?,
            )?;
            let sorted: SortedItems<'static> = sort.pushing.finish()?;
            for item in sorted {
                let item = item?;
                let side = item.side.as_deref().filter(|_| keeps_side);
                writer.write_encoded_with(&encoded(&encoder, &output, &item.line)?, side)?;
            }
            writer
        }
        (None, None) => unreachable!("a lift sorts or writes"),
    };
    let output_files = writer.stage()?;
    let mut files = output_files.files;
    files.extend(reject.files);
    crate::split_sam::commit_all(files)?;
    Ok(run.summary)
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    liftover(&Options::from_invocation(inv)?)?;
    Ok(ToolOutput::NONE)
}

/// The options of a transform of a chain that belong to the chain's
/// `write` step.
const WRITE_STEP_OPTIONS: [&str; 3] = ["OUTPUT", "CREATE_INDEX", "COMPRESSION_LEVEL"];

/// Lines a [`LiftTransform`] hands on per call of `finish`.
const FINISH_BATCH: usize = crate::stage::BATCH_RECORDS;

/// The tool as a transform of a variant stream (stream `lifted`): each line
/// lifted as the tool lifts it, the rejects into the step's `REJECT`, the
/// lifted lines held until the stream ends and handed on sorted, or as
/// lifted under `DISABLE_SORT`. The VCF is the chain's `write` step's.
pub fn variant_transform(inv: &Invocation) -> Result<BuildVariantTransform> {
    if let Some(name) = WRITE_STEP_OPTIONS.iter().find(|n| inv.get(n).is_some()) {
        return Err(Error::Usage(format!(
            "{name} belongs to the VCF a write step writes: a transform of a chain writes \
             none (-o r.vcf.gz or write PATH)"
        )));
    }
    let opts = step_options(inv)?;
    if opts.records_in_ram <= 0 {
        return Err(Error::Usage(format!(
            "MAX_RECORDS_IN_RAM={}: expected 1 or more",
            opts.records_in_ram
        )));
    }
    VcfFormat::of(&opts.reject)?;
    let chains = ChainSet::read(&opts.chain)?;
    let target = Target::open(&opts.reference)?;
    Ok(Box::new(move |header: &mut Arc<VcfHeader>| {
        let run = Liftover::with(&opts, Arc::clone(header), chains, target)?;
        let output = Arc::clone(run.output_header());
        let reject = VcfWriter::create_shared(
            &opts.reject,
            Arc::clone(run.reject_header()),
            opts.reject_options()?,
        )?;
        let sort = if opts.disable_sort {
            None
        } else {
            Some(Sort::new(&opts, &output)?)
        };
        Ok(Box::new(LiftTransform {
            encoder: writer_encoder(&output, opts.allow_missing),
            output,
            run,
            reject: Some(reject),
            sort,
            sorted: None,
            counters: Counters::default(),
            summarized: false,
            records_in_ram: opts.records_in_ram,
            keeps_side: false,
        }) as Box<dyn VariantTransform>)
    }))
}

/// The options of the step: `INPUT` and `OUTPUT` are the chain's.
fn step_options(inv: &Invocation) -> Result<Options> {
    let opts = Options::from_invocation(inv)?;
    if opts.writer.create_index && opts.disable_sort {
        return Err(Error::Usage(
            "CREATE_INDEX=true and DISABLE_SORT=true are mutually exclusive.".to_owned(),
        ));
    }
    Ok(opts)
}

/// The files a step writes beside the stream it leaves: `REJECT`.
pub fn step_files(inv: &Invocation) -> Result<Vec<PathBuf>> {
    let reject = inv
        .get("REJECT")
        .map(PathBuf::from)
        .ok_or_else(|| Error::Usage("REJECT is required".to_owned()))?;
    VcfFormat::of(&reject)?;
    Ok(vec![reject])
}

/// The transform of [`variant_transform`].
struct LiftTransform {
    run: Liftover,
    output: Arc<VcfHeader>,
    encoder: Encoder,
    reject: Option<VcfWriter>,
    sort: Option<Sort>,
    sorted: Option<SortedItems<'static>>,
    counters: Counters,
    summarized: bool,
    /// Picard's `MAX_RECORDS_IN_RAM` ([`Sort::keeps_side`]).
    records_in_ram: i64,
    /// The sorted lines keep their side records.
    keeps_side: bool,
}

impl LiftTransform {
    /// The summary lines, once.
    fn summarize(&mut self) {
        if !self.summarized {
            self.summarized = true;
            self.run.log_summary();
        }
    }

    fn reject(&mut self) -> Result<&mut VcfWriter> {
        self.reject
            .as_mut()
            .ok_or_else(|| Error::Metric("the lift took a line after the stream ended".to_owned()))
    }
}

impl VariantTransform for LiftTransform {
    fn header(&self, _up: &Arc<VcfHeader>) -> Result<Arc<VcfHeader>> {
        Ok(Arc::clone(&self.output))
    }

    fn apply(&mut self, batch: &mut Vec<VcfLine>) -> Result<()> {
        let mut kept = Vec::new();
        for line in batch.drain(..) {
            self.counters.records_in += 1;
            match self.run.process_with(&line.text, line.side.clone())? {
                Outcome::Skip => {}
                Outcome::Rejected(text) => self
                    .reject()?
                    .write_encoded_with(&text, line.side.as_deref())?,
                Outcome::Lifted(text) => match &mut self.sort {
                    Some(sort) => sort.pushing.push_with(0, &text, line.side)?,
                    None => {
                        let text = encoded(&self.encoder, &self.output, &text)?;
                        self.counters.records_out += 1;
                        kept.push(VcfLine {
                            text,
                            side: line.side,
                        });
                    }
                },
            }
        }
        *batch = kept;
        Ok(())
    }

    fn finish(&mut self, out: &mut Vec<VcfLine>) -> Result<()> {
        if let Some(sort) = self.sort.take() {
            self.summarize();
            sort.pushing.check(false)?;
            self.keeps_side = sort.keeps_side(self.records_in_ram);
            self.sorted = Some(sort.pushing.finish()?);
        }
        let Some(sorted) = &mut self.sorted else {
            return Ok(());
        };
        while out.len() < FINISH_BATCH {
            let Some(item) = sorted.next() else {
                self.sorted = None;
                break;
            };
            let item = item?;
            let text = encoded(&self.encoder, &self.output, &item.line)?;
            self.counters.records_out += 1;
            let side = if self.keeps_side { item.side } else { None };
            out.push(VcfLine { text, side });
        }
        Ok(())
    }

    fn counters(&self) -> Counters {
        self.counters
    }

    fn products(&mut self) -> Result<Products> {
        let Some(reject) = self.reject.take() else {
            return Ok(Products::default());
        };
        self.summarize();
        Ok(Products {
            files: reject.finish()?,
            ..Products::default()
        })
    }
}

#[cfg(test)]
mod tests;
