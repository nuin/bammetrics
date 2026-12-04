//! Picard 3.5.0 `UpdateVcfSequenceDictionary`: every record of a VCF
//! unchanged under a header whose `##contig` lines are those of
//! `SEQUENCE_DICTIONARY` (`VCFHeader.setSequenceDictionary`).
//!
//! - The dictionary comes from the file's extension, as
//!   `SAMSequenceDictionaryExtractor` tells it: a FASTA (its `.dict`), a
//!   `.dict`, a CRAM, SAM or BAM header, a VCF or an interval list.
//! - A contig line keeps its `ID`, its `length` (0 when unknown) and its
//!   `assembly` (`AS`); `M5`, `SP`, `UR` and the rest are dropped, and so
//!   are the input's own contig lines.
//! - `CREATE_INDEX` defaults to false. `VALIDATION_STRINGENCY` reaches
//!   only a SAM or BAM dictionary: the tool clears the writer options that
//!   would let a key the header lacks through.
//! - No record is checked against the new dictionary; only an index asked
//!   for fails on a contig the dictionary lacks.
//! - `OUTPUT` and its index are renamed into place after the last record;
//!   a failed run leaves none (Picard leaves partial files).

use std::collections::HashSet;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::bed_to_interval_list::Sequence;
use crate::error::{Error, Result};
use crate::metric::{MetricsOutput, ToolOutput, Value};
use crate::registry::{self, Invocation, Opt, Tool};
use crate::sam_text::Stringency;
use crate::split_vcfs::{self, WriterOptions};
use crate::stage::Counters;
use crate::stage::variant::{BuildVariantTransform, VariantTransform, VcfLine};
use crate::vcf::{SequenceRecord, VcfHeader, VcfLines};
use crate::vcf_writer::VcfWriter;

pub const TOOL: Tool = Tool {
    name: "UpdateVcfSequenceDictionary",
    summary: "writes OUTPUT: every record of the VCF under a header whose ##contig lines are \
              those of SEQUENCE_DICTIONARY (ID, length and assembly only). Returns one row: \
              the records written.",
    options: &[
        Opt::path(
            &["INPUT", "I"],
            "The VCF to read (plain, gzip or BGZF by its first bytes).",
        )
        .required(),
        Opt::path(
            &["OUTPUT", "O"],
            "The VCF to write: block-compressed for a name ending in .gz, .gzip, .bgz or \
             .bgzf, plain for .vcf.",
        )
        .written()
        .required(),
        Opt::path(
            &["SEQUENCE_DICTIONARY", "SD"],
            "The dictionary, told by the file name: a FASTA with its .dict, a .dict, a CRAM, \
             SAM or BAM, a VCF or an interval list.",
        )
        .required(),
        split_vcfs::INDEX_OPTION_FALSE,
        split_vcfs::MD5_OPTION,
        split_vcfs::COMPRESSION_OPTION,
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
        registry::REFERENCE_NOT_DECODED,
        Opt::text(
            &["VALIDATION_STRINGENCY"],
            "STRICT (default), LENIENT or SILENT: read only for a SAM dictionary. A key the \
             header lacks fails at every level.",
        ),
    ],
    run: run_tool,
    collector: None,
    status: None,
};

/// The columns of the one row the tool returns.
pub const COLUMNS: [&str; 1] = ["records"];

/// Every option the tool takes.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Options {
    pub input: PathBuf,
    pub output: PathBuf,
    pub sequence_dictionary: PathBuf,
    pub stringency: Stringency,
    pub writer: WriterOptions,
    pub quiet: bool,
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let path = |name: &str| {
            inv.get(name)
                .map(PathBuf::from)
                .ok_or_else(|| Error::Usage(format!("{name} is required")))
        };
        Ok(Self {
            input: inv.input.clone(),
            output: path("OUTPUT")?,
            sequence_dictionary: path("SEQUENCE_DICTIONARY")?,
            stringency: inv.stringency()?,
            writer: WriterOptions::from_invocation_with(inv, false)?,
            quiet: inv.quiet,
        })
    }
}

/// The most `@SQ` lines a dictionary text may hold.
const MAX_CONTIGS: usize = split_vcfs::MAX_DICTIONARY_CONTIGS;

/// The type of a dictionary file by its name, in the order of
/// `SAMSequenceDictionaryExtractor.TYPE`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    Fasta,
    Dictionary,
    Cram,
    Sam,
    Vcf,
    IntervalList,
    /// A FASTA index, read only when the caller accepts one.
    Fai,
}

const KINDS: &[(Kind, &[&str])] = &[
    (
        Kind::Fasta,
        &[
            ".fasta",
            ".fasta.gz",
            ".fas",
            ".fas.gz",
            ".fa",
            ".fa.gz",
            ".fna",
            ".fna.gz",
            ".txt",
            ".txt.gz",
        ],
    ),
    (Kind::Dictionary, &[".dict"]),
    (Kind::Cram, &[".cram"]),
    (Kind::Sam, &[".sam", ".bam"]),
    (Kind::Vcf, &[".vcf", ".vcf.gz", ".vcf.bgz", ".bcf"]),
    (Kind::IntervalList, &[".interval_list", ".interval_list.gz"]),
];

fn kind_of(path: &Path, accept_fai: bool) -> Result<Kind> {
    let name = path.to_string_lossy();
    if accept_fai && name.ends_with(".fai") {
        return Ok(Kind::Fai);
    }
    for (kind, suffixes) in KINDS {
        if suffixes.iter().any(|s| name.ends_with(s)) {
            return Ok(*kind);
        }
    }
    Err(Error::Metric(format!(
        "Cannot figure out type of file {} from extension. Current implementation understands \
         the following types: [FASTA: [.fa.gz, .fna.gz, .txt, .fasta.gz, .fa, .fas, .fasta, \
         .fna, .txt.gz, .fas.gz], DICTIONARY: [.dict], CRAM: [.cram], SAM: [.bam, .sam], VCF: \
         [.bcf, .vcf.gz, .vcf.bgz, .vcf], INTERVAL_LIST: [.interval_list.gz, .interval_list]]",
        crate::create_sequence_dictionary::file_uri(path)?
    )))
}

/// `SAMSequenceDictionaryExtractor.extractDictionary`: the `@SQ` records
/// of the dictionary at `path`, each with its name, length and every other
/// field; `None` only for a VCF with no `##contig` line. With
/// `accept_fai` a `.fai` gives names and lengths; Picard's extractor
/// refuses one.
pub fn extract_dictionary(
    path: &Path,
    stringency: Stringency,
    accept_fai: bool,
) -> Result<Option<Vec<Sequence>>> {
    let records = match kind_of(path, accept_fai)? {
        Kind::Fasta => {
            let dict = crate::indexed_fasta::dictionary_path(path)?.ok_or_else(|| {
                Error::Metric(format!(
                    "Could not find dictionary next to reference file {}",
                    crate::create_sequence_dictionary::file_uri(path).unwrap_or_default()
                ))
            })?;
            read_text(&dict, Stringency::Silent)?
        }
        Kind::Dictionary | Kind::IntervalList => read_text(path, Stringency::Silent)?,
        Kind::Sam if path.to_string_lossy().ends_with(".sam") => read_text(path, stringency)?,
        Kind::Sam | Kind::Cram => from_binary_header(path)?,
        Kind::Fai => crate::reorder_sam::read_fai(path)?,
        Kind::Vcf => match from_vcf(path)? {
            Some(records) => records,
            None => return Ok(None),
        },
    };
    check_records(&records)?;
    Ok(Some(records))
}

/// The name, length and assembly (`AS`) of each record: what a VCF
/// `##contig` line keeps.
pub fn sequence_records(sequences: &[Sequence]) -> Vec<SequenceRecord> {
    sequences
        .iter()
        .map(|s| SequenceRecord {
            name: s.name.clone(),
            length: i32::try_from(s.length).unwrap_or(i32::MAX),
            assembly: s
                .other_fields
                .iter()
                .find_map(|f| f.strip_prefix("AS:"))
                .map(str::to_owned),
        })
        .collect()
}

/// A BAM or CRAM header's `@SQ` lines.
fn from_binary_header(path: &Path) -> Result<Vec<Sequence>> {
    crate::bed_to_interval_list::read_sequences(path)?
        .into_iter()
        .map(|s| {
            i32::try_from(s.length).map_err(|_| number_error(&s.length.to_string()))?;
            Ok(Sequence {
                name: truncate(&s.name).to_owned(),
                length: s.length,
                other_fields: s.other_fields,
            })
        })
        .collect()
}

/// A VCF's `##contig` lines as `getSAMSequenceRecord` makes them: the
/// name, the length (0 when absent) and the assembly.
fn from_vcf(path: &Path) -> Result<Option<Vec<Sequence>>> {
    if path
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("bcf"))
    {
        return Err(Error::Usage(format!(
            "SEQUENCE_DICTIONARY={}: a BCF is not read; convert it with bcftools view -Ov first",
            path.display()
        )));
    }
    let reader =
        crate::vcf::SiteReader::open(path, crate::vcf::MAX_LINE_BYTES, u64::MAX, u64::MAX)?;
    let contigs = &reader.header().contigs;
    if contigs.is_empty() {
        return Ok(None);
    }
    contigs
        .iter()
        .map(|c| {
            let length = match &c.length {
                None => 0,
                Some(text) => crate::java::parse_integer(text, 32)
                    .map_err(|_| number_error(text))
                    .and_then(|n| i32::try_from(n).map_err(|_| number_error(text)))?,
            };
            Ok(Sequence {
                name: c.id.clone(),
                length: i64::from(length),
                other_fields: c.assembly.iter().map(|a| format!("AS:{a}")).collect(),
            })
        })
        .collect::<Result<Vec<_>>>()
        .map(Some)
}

fn number_error(text: &str) -> Error {
    Error::Metric(format!(
        "NumberFormatException: For input string: \"{text}\""
    ))
}

/// `SAMSequenceRecord.truncateSequenceName`: the name up to the first
/// whitespace.
fn truncate(name: &str) -> &str {
    name.find(char::is_whitespace)
        .map_or(name, |at| &name[..at])
}

/// The `@SQ` lines of a text header as `SAMTextHeaderCodec` decodes them:
/// reading stops at the first line that does not start with `@`; a line
/// without `SN` or `LN` is dropped (at `STRICT` it fails), `LN` is a Java
/// `int`.
fn read_text(path: &Path, stringency: Stringency) -> Result<Vec<Sequence>> {
    let input = |source| Error::Input {
        path: path.to_path_buf(),
        source,
    };
    let failed = |message: String| Error::Intervals {
        path: path.to_path_buf(),
        message,
    };
    let cap = crate::bed_to_interval_list::MAX_DICTIONARY_BYTES;
    let file = std::fs::File::open(path).map_err(input)?;
    let reader: Box<dyn Read> = if path.to_string_lossy().ends_with(".gz") {
        Box::new(crate::gzip::GzipReader::new(std::io::BufReader::new(file)))
    } else {
        Box::new(file)
    };
    let mut reader = std::io::BufReader::new(reader.take(cap + 1));
    let mut records = Vec::new();
    let mut raw = Vec::new();
    let mut read = 0u64;
    let mut after_cr = false;
    loop {
        let n = split_vcfs::read_any_line(&mut reader, &mut raw, &mut after_cr).map_err(input)?;
        if n == 0 {
            break;
        }
        read += n as u64;
        if read > cap {
            return Err(failed(format!(
                "the header holds more than {cap} bytes, the most a SEQUENCE_DICTIONARY file \
                 may hold"
            )));
        }
        if raw.first() != Some(&b'@') {
            break;
        }
        if !raw.starts_with(b"@SQ\t") {
            continue;
        }
        let line = crate::java::decode_utf8(&raw);
        if let Some(record) = sq_line(&line, stringency).map_err(failed)? {
            records.push(record);
        }
        if records.len() > MAX_CONTIGS {
            return Err(failed(format!(
                "more than {MAX_CONTIGS} @SQ lines, the most a SEQUENCE_DICTIONARY may hold"
            )));
        }
    }
    records.shrink_to_fit();
    Ok(records)
}

/// One `@SQ` line: `SN`, `LN`, then every other `TAG:value` field in the
/// order read; the first of a repeated tag counts, a field without a colon
/// is dropped (`SAMTextHeaderCodec.ParsedHeaderLine` reports both).
fn sq_line(line: &str, stringency: Stringency) -> std::result::Result<Option<Sequence>, String> {
    let (mut name, mut length) = (None, None);
    let mut other: Vec<String> = Vec::new();
    for field in line[4..].split('\t') {
        if let Some(value) = field.strip_prefix("SN:") {
            name.get_or_insert(value);
        } else if let Some(value) = field.strip_prefix("LN:") {
            if length.is_none() {
                length = Some(
                    crate::java::parse_integer(value, 32)
                        .ok()
                        .and_then(|n| i32::try_from(n).ok())
                        .ok_or_else(|| {
                            format!("NumberFormatException: For input string: \"{value}\"")
                        })?,
                );
            }
        } else if let Some((tag, _)) = field.split_once(':')
            && !other
                .iter()
                .any(|f| f.split_once(':').is_some_and(|(t, _)| t == tag))
        {
            other.push(field.to_owned());
        }
    }
    match (name, length) {
        (Some(name), Some(length)) => Ok(Some(Sequence {
            name: truncate(name).to_owned(),
            length: i64::from(length),
            other_fields: other,
        })),
        _ if stringency == Stringency::Strict => {
            Err(format!("@SQ line is missing its SN or LN tag: {line}"))
        }
        _ => Ok(None),
    }
}

/// `new SAMSequenceRecord` and `SAMSequenceDictionary.addSequence`: each
/// name legal, none twice.
fn check_records(records: &[Sequence]) -> Result<()> {
    let mut seen = HashSet::with_capacity(records.len());
    for record in records {
        if !crate::create_sequence_dictionary::legal_name(&record.name) {
            return Err(Error::Metric(format!(
                "Sequence name '{}' doesn't match regex: '{}' ",
                record.name,
                crate::create_sequence_dictionary::NAME_PATTERN
            )));
        }
        if !seen.insert(record.name.as_str()) {
            return Err(Error::Metric(format!(
                "Cannot add sequence that already exists in SAMSequenceDictionary: {}",
                record.name
            )));
        }
    }
    Ok(())
}

/// The `NullPointerException` of `VCFHeader.setSequenceDictionary(null)`:
/// a VCF dictionary with no `##contig` line.
fn missing_dictionary(path: &Path) -> Error {
    Error::Metric(format!(
        "{}: NullPointerException: Cannot invoke \
         \"htsjdk.samtools.SAMSequenceDictionary.getSequences()\" because \"dictionary\" is null",
        path.display()
    ))
}

/// `VCFWriter.rejectVCFV43Headers`: htsjdk 5.0.0 writes the header of the input as it
/// is, and cannot write a `VCFv4.3` one.
fn refuse_version(header: &VcfHeader) -> Result<()> {
    if header.minor() >= 3 {
        return Err(Error::Metric(format!(
            "Writing VCF version VCF4_{} is not implemented",
            header.minor()
        )));
    }
    Ok(())
}

/// Run the tool: the records written.
pub fn update(opts: &Options) -> Result<u64> {
    split_vcfs::refuse_bcf(&opts.input)?;
    split_vcfs::must_exist(&opts.input)?;
    split_vcfs::must_exist(&opts.sequence_dictionary)?;
    let options = opts.writer.for_output("OUTPUT", &opts.output)?;
    let files = options.files(&opts.output);
    registry::check_writable(
        files.iter().map(PathBuf::as_path),
        &[opts.input.clone(), opts.sequence_dictionary.clone()],
    )?;
    let dictionary = extract_dictionary(&opts.sequence_dictionary, opts.stringency, false)?
        .map(|sequences| sequence_records(&sequences))
        .ok_or_else(|| missing_dictionary(&opts.sequence_dictionary))?;
    let mut lines = VcfLines::open(&opts.input)?;
    refuse_version(lines.header())?;
    Arc::make_mut(lines.header_mut())
        .set_sequence_dictionary(&dictionary)
        .map_err(Error::Metric)?;
    // An empty dictionary is not a missing one: htsjdk builds a plain VCF's `.idx` with no
    // `DICT:` line, and a `.tbi` fails on the first record, whose contig it cannot find.
    let given = dictionary
        .is_empty()
        .then(|| Arc::new(crate::vcf::Dictionary::new()));
    let mut writer =
        VcfWriter::create_indexed_by(&opts.output, lines.shared_header(), options, given)?;
    let mut line = String::new();
    while lines.next_line(&mut line)? {
        writer.write_line(&line)?;
    }
    let records = writer.records();
    writer.finish()?;
    Ok(records)
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let opts = Options::from_invocation(inv)?;
    let records = update(&opts)?;
    let rows = vec![vec![Value::from(records as i64)]];
    Ok(MetricsOutput::text(&COLUMNS, rows, String::new()).into())
}

/// The options a transform of a chain leaves to its `write` step.
const WRITE_STEP_OPTIONS: [&str; 3] = ["OUTPUT", "CREATE_INDEX", "COMPRESSION_LEVEL"];

/// The tool as a transform of a variant stream (docs/chaining.md section
/// 34): the header's contig lines become the dictionary's and no record
/// changes. The VCF is the chain's `write` step's.
pub fn variant_transform(inv: &Invocation) -> Result<BuildVariantTransform> {
    if let Some(name) = WRITE_STEP_OPTIONS.iter().find(|n| inv.get(n).is_some()) {
        return Err(Error::Usage(format!(
            "{name} belongs to the VCF a write step writes: a transform of a chain writes \
             none (-o r.vcf.gz or write PATH)"
        )));
    }
    let path = inv
        .get("SEQUENCE_DICTIONARY")
        .map(PathBuf::from)
        .ok_or_else(|| Error::Usage("SEQUENCE_DICTIONARY is required".to_owned()))?;
    let dictionary = extract_dictionary(&path, inv.stringency()?, false)?
        .map(|sequences| sequence_records(&sequences))
        .ok_or_else(|| missing_dictionary(&path))?;
    Ok(Box::new(move |header: &mut Arc<VcfHeader>| {
        refuse_version(header)?;
        Arc::make_mut(header)
            .set_sequence_dictionary(&dictionary)
            .map_err(Error::Metric)?;
        Ok(Box::new(Updated {
            header: Arc::clone(header),
            counters: Counters::default(),
        }) as Box<dyn VariantTransform>)
    }))
}

/// The transform of [`variant_transform`].
struct Updated {
    header: Arc<VcfHeader>,
    counters: Counters,
}

impl VariantTransform for Updated {
    fn header(&self, _up: &Arc<VcfHeader>) -> Result<Arc<VcfHeader>> {
        Ok(Arc::clone(&self.header))
    }

    fn apply(&mut self, batch: &mut Vec<VcfLine>) -> Result<()> {
        let n = batch.len() as u64;
        self.counters.records_in += n;
        self.counters.records_out += n;
        self.counters.changed += n;
        Ok(())
    }

    fn counters(&self) -> Counters {
        self.counters
    }
}

#[cfg(test)]
mod tests;
