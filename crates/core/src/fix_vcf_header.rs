//! Picard 3.5.0 `FixVcfHeader`: every record of a VCF written under a
//! header other than the one it was read under, as htsjdk 5.0.0's
//! `VCFWriter` writes it ([`crate::vcf_writer`]).
//!
//! - With `HEADER` (replace mode) the output header is that file's header.
//!   `ENFORCE_SAME_SAMPLES` (default true) keeps it whole after checking
//!   that its sample names, sorted, are the input's, sorted; false takes
//!   its lines with the input's sample names in sorted order.
//! - Without `HEADER` (rebuild mode) the input is read twice. The first
//!   read, cut after `CHECK_FIRST_N_RECORDS` records when that is above 0,
//!   collects each `FILTER` name, `INFO` key and extended `FORMAT` key the
//!   input header lacks; each gets a line whose description says Picard's
//!   FixVCFHeader added it. The six standard `FORMAT` lines of
//!   `Genotype.PRIMARY_KEYS` are added too, beside any line of the same
//!   `ID` and other text. The sample names are sorted.
//! - Each record is read under the input header and written under the
//!   output header ([`crate::vcf::Encoder::new_for`]): a key alone the
//!   input does not declare stays a flag. Genotypes the codec decodes (the
//!   input's samples out of sorted order) are written by the output's
//!   names; text it does not decode goes through as read, so with sorted
//!   input names a `HEADER` of the same names in another order puts each
//!   genotype under another name, as Picard does.
//! - The index is always written: a `.tbi` beside a `.vcf.gz` (the record
//!   contigs at length 0 when the output header has no `##contig` line),
//!   an `.idx` beside a plain `.vcf`, which needs `##contig` lines.
//!   `CREATE_INDEX` and `CREATE_MD5_FILE` change nothing.
//! - A failed run leaves no file and keeps an earlier `OUTPUT`.

use std::collections::HashSet;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::error::{Error, Result};
use crate::metric::{MetricsOutput, ToolOutput, Value};
use crate::registry::{self, Invocation, Opt, Tool};
use crate::split_vcfs::{self, WriterOptions};
use crate::stage::Counters;
use crate::stage::variant::{BuildVariantTransform, VariantTransform, VcfLine};
use crate::vcf::{Count, Dictionary, Encoder, StructuredLine, VcfHeader, VcfLines, java_compare};
use crate::vcf_writer::{self, VcfFormat, VcfOptions, VcfWriter};

pub use crate::vcf_writer::index_path;

pub const TOOL: Tool = Tool {
    name: "FixVcfHeader",
    summary: "writes OUTPUT: every record of the VCF under the header of HEADER, or under its \
              own header with a line added for each FILTER, INFO and FORMAT key it lacks, and \
              an index beside it. Returns one row: the records written.",
    options: &[
        Opt::path(
            &["INPUT", "I"],
            "The VCF to read (plain, gzip or BGZF by its first bytes).",
        )
        .required(),
        Opt::path(
            &["OUTPUT", "O"],
            "The VCF to write: block-compressed with a .tbi for a name ending in .gz, else \
             plain text with an .idx.",
        )
        .written()
        .required(),
        Opt::path(
            &["HEADER", "H"],
            "A VCF whose header replaces the input's; without it the header is rebuilt from \
             the records.",
        ),
        Opt::bool(
            &["ENFORCE_SAME_SAMPLES"],
            "With HEADER: require its sample names to be the input's (default true); false \
             takes its lines with the input's samples.",
        ),
        Opt::int(
            &["CHECK_FIRST_N_RECORDS", "N"],
            "Without HEADER: read only this many records for missing keys (default -1, every \
             record; 0 and below read every record).",
        ),
        Opt::ignored_bool(
            &["CREATE_INDEX"],
            "Picard always indexes this tool's output",
        ),
        split_vcfs::MD5_OPTION,
        split_vcfs::COMPRESSION_OPTION,
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
        registry::REFERENCE_NOT_DECODED,
        registry::STRINGENCY_NO_RECORDS,
    ],
    run: run_tool,
    collector: None,
    status: None,
};

/// The columns of the one row the tool returns.
pub const COLUMNS: [&str; 1] = ["records"];

/// The `FORMAT` keys whose standard lines a rebuilt header gets
/// (`Genotype.PRIMARY_KEYS`).
const PRIMARY_KEYS: [&str; 6] = ["FT", "GT", "GQ", "DP", "AD", "PL"];

/// Every option the tool takes.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Options {
    pub input: PathBuf,
    pub output: PathBuf,
    pub header: Option<PathBuf>,
    pub enforce_same_samples: bool,
    pub check_first_n_records: i64,
    pub compression_level: u8,
    pub threads: usize,
}

/// `HEADER`, `ENFORCE_SAME_SAMPLES` and `CHECK_FIRST_N_RECORDS`, with
/// Picard's check of the last against the first.
fn mode(inv: &Invocation) -> Result<(Option<PathBuf>, bool, i64)> {
    let header = inv.get("HEADER").map(PathBuf::from);
    let n: i64 = inv.parse("CHECK_FIRST_N_RECORDS", -1)?;
    if header.is_some() && n >= 0 {
        return Err(Error::Usage(
            "CHECK_FIRST_N_RECORDS should no be specified when HEADER is specified".to_owned(),
        ));
    }
    Ok((header, inv.flag("ENFORCE_SAME_SAMPLES", true)?, n))
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let output = inv
            .get("OUTPUT")
            .map(PathBuf::from)
            .ok_or_else(|| Error::Usage("OUTPUT is required".to_owned()))?;
        let (header, enforce_same_samples, check_first_n_records) = mode(inv)?;
        let writer = WriterOptions::from_invocation_with(inv, true)?;
        Ok(Self {
            input: inv.input.clone(),
            output,
            header,
            enforce_same_samples,
            check_first_n_records,
            compression_level: writer.compression_level,
            threads: writer.threads,
        })
    }
}

/// `names` in `String.compareTo` order (`getSampleNamesInOrder`).
fn sorted(names: &[String]) -> Vec<String> {
    let mut names = names.to_vec();
    names.sort_by(|a, b| java_compare(a, b));
    names
}

/// The header of the VCF at `path`.
fn read_header(path: &Path) -> Result<VcfHeader> {
    let mut lines = VcfLines::open(path)?;
    let header = lines.take_header()?;
    Ok(Arc::unwrap_or_clone(header))
}

/// The output header of replace mode and whether it keeps the version of
/// `HEADER`, which htsjdk then checks: `ENFORCE_SAME_SAMPLES` true checks
/// the sorted names and keeps the header whole; false takes its lines with
/// the input's names sorted, a new header with no version.
fn replacement(input: &VcfHeader, path: &Path, enforce: bool) -> Result<(VcfHeader, bool)> {
    let header = read_header(path)?;
    let names = sorted(input.samples());
    if !enforce {
        return Ok((header.with_samples(names), false));
    }
    let wanted = sorted(header.samples());
    if names.len() != wanted.len() {
        return Err(Error::Metric(
            "The input VCF had a different # of samples than the input VCF header.".to_owned(),
        ));
    }
    if let Some((i, (have, want))) = names
        .iter()
        .zip(&wanted)
        .enumerate()
        .find(|(_, (a, b))| a != b)
    {
        return Err(Error::Metric(format!(
            "Mismatch in the {i}th sample: '{have}' != '{want}'"
        )));
    }
    Ok((header, true))
}

/// The line rebuild mode adds for a key `kind` lacks.
fn missing(kind: &str, id: &str) -> StructuredLine {
    let description =
        format!("Missing description: this {kind} line was added by Picard's FixVCFHeader");
    let (id, ty) = (id.to_owned(), "String".to_owned());
    match kind {
        "FILTER" => StructuredLine::Filter { id, description },
        "INFO" => StructuredLine::Info {
            id,
            number: Count::Unbounded,
            ty,
            description,
        },
        _ => StructuredLine::Format {
            id,
            number: Count::Unbounded,
            ty,
            description,
        },
    }
}

/// Keys met in a first read, each once in the order met.
#[derive(Default)]
struct Missing {
    seen: HashSet<(&'static str, String)>,
    lines: Vec<StructuredLine>,
}

impl Missing {
    fn add(&mut self, kind: &'static str, id: &str) {
        if self.seen.insert((kind, id.to_owned())) {
            self.lines.push(missing(kind, id));
        }
    }
}

/// The output header of rebuild mode: the first read of `path` under
/// `input`, cut after `n` records when `n` is above 0.
fn rebuilt(path: &Path, input: &VcfHeader, n: i64) -> Result<VcfHeader> {
    let mut lines = VcfLines::open(path)?;
    let encoder = Encoder::new(input);
    let mut found = Missing::default();
    let mut line = String::new();
    let mut read = 0i64;
    while lines.next_line(&mut line)? {
        let keys = encoder.keys(input, &line).map_err(|message| {
            Error::Metric(format!(
                "{}: record {}: {message}",
                path.display(),
                read + 1
            ))
        })?;
        let Some(keys) = keys else { continue };
        read += 1;
        for name in &keys.filters {
            if !input.has_filter(name) {
                found.add("FILTER", name);
            }
        }
        for key in &keys.info {
            if input.info(key).is_none() {
                found.add("INFO", key);
            }
        }
        for key in &keys.format {
            if input.format(key).is_none() {
                found.add("FORMAT", key);
            }
        }
        if n > 0 && read >= n {
            break;
        }
    }
    let mut added: Vec<StructuredLine> = PRIMARY_KEYS
        .iter()
        .filter_map(|id| StructuredLine::standard_format(id))
        .collect();
    added.extend(found.lines);
    Ok(input
        .with_added(&added)
        .with_samples(sorted(input.samples())))
}

/// The dictionary of the index of a rebuilt header: its contigs in the
/// order `new VCFHeader(HashSet, samples)` holds them, the iteration order
/// of Picard's `HashSet` of the header lines. The set starts as
/// `new HashSet<>(input lines)` (JDK 21: room for `max(n, 12)` lines at
/// load factor 0.75) and doubles while it holds more than three quarters
/// of its slots; the contig lines come out by slot, two in one slot in
/// file order. `None` when the header has no `##contig` line.
fn java_dictionary(input: &VcfHeader, out: &VcfHeader) -> Option<Dictionary> {
    let contigs = out.dictionary()?;
    let first = input.java_line_count().max(12);
    let mut slots = first.saturating_mul(4).div_ceil(3).next_power_of_two();
    while out.java_line_count() > slots / 4 * 3 {
        slots *= 2;
    }
    let mask = (slots - 1) as u32;
    let mut hashes = out.contig_hashes();
    let mut order: Vec<usize> = (0..hashes.len()).collect();
    order.sort_by_key(|&i| {
        let hash = hashes[i].1 as u32;
        (hash ^ (hash >> 16)) & mask
    });
    let mut dictionary = Dictionary::with_capacity(contigs.len());
    for at in order {
        let name = std::mem::take(&mut hashes[at].0);
        // The dictionary keeps the first line of each name.
        if dictionary
            .iter()
            .all(|c: &crate::vcf::Contig| c.name != name)
            && let Some(contig) = contigs.iter().find(|c| c.name == name)
        {
            dictionary.push(contig.clone());
        }
    }
    Some(dictionary)
}

/// The column of `input` each sample of `output` takes its genotype from,
/// when the codec decodes the genotypes (the input's names out of sorted
/// order) and the two orders differ; `None` when the text goes through.
fn picks(input: &VcfHeader, output: &VcfHeader) -> Option<Vec<usize>> {
    let names = input.samples();
    let decoded = !names.windows(2).all(|w| java_compare(&w[0], &w[1]).is_le());
    if !decoded || names == output.samples() {
        return None;
    }
    Some(
        output
            .samples()
            .iter()
            .map(|name| names.iter().position(|n| n == name).unwrap_or(usize::MAX))
            .collect(),
    )
}

/// `rejectVCFV43Headers` for a header written with its own version.
fn check_version(header: &VcfHeader, keeps_version: bool) -> Result<()> {
    if keeps_version && header.minor() >= 3 {
        return Err(Error::Metric(format!(
            "Writing VCF version VCF4_{} is not implemented",
            header.minor()
        )));
    }
    Ok(())
}

/// Run the tool: the records written.
pub fn fix_vcf_header(opts: &Options) -> Result<u64> {
    split_vcfs::refuse_bcf(&opts.input)?;
    if let Some(header) = &opts.header {
        split_vcfs::refuse_bcf(header)?;
    }
    let options = VcfOptions {
        compression_level: opts.compression_level,
        threads: opts.threads,
        index: true,
        md5: false,
    };
    options.check(&opts.output)?;
    split_vcfs::must_exist(&opts.input)?;
    let mut inputs = vec![opts.input.clone()];
    if let Some(header) = &opts.header {
        split_vcfs::must_exist(header)?;
        inputs.push(header.clone());
    }
    let files = options.files(&opts.output);
    registry::check_writable(files.iter().map(PathBuf::as_path), &inputs)?;
    let mut lines = VcfLines::open(&opts.input)?;
    let input = lines.shared_header();
    let (out, keeps_version) = match &opts.header {
        Some(path) => replacement(&input, path, opts.enforce_same_samples)?,
        None => (
            rebuilt(&opts.input, &input, opts.check_first_n_records)?,
            false,
        ),
    };
    out.check_contig_names()
        .map_err(|message| Error::Metric(format!("{}: {message}", opts.output.display())))?;
    if VcfFormat::of(&opts.output)? == VcfFormat::Plain && out.dictionary().is_none() {
        return Err(vcf_writer::no_reference_dictionary(&opts.output));
    }
    check_version(&out, keeps_version)?;
    let picks = picks(&input, &out);
    // A rebuilt header is a new VCFHeader over a HashSet of lines: its
    // dictionary, which the index names, is in the set's order.
    let dictionary = if opts.header.is_none() {
        java_dictionary(&input, &out).map(Arc::new)
    } else {
        None
    };
    let mut writer =
        VcfWriter::create_indexed_by(&opts.output, Arc::new(out), options, dictionary)?;
    writer.read_under(&input, picks);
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
    let records = fix_vcf_header(&opts)?;
    let rows = vec![vec![Value::from(records as i64)]];
    Ok(MetricsOutput::text(&COLUMNS, rows, String::new()).into())
}

/// The options a transform of a chain leaves to its `write` step.
const WRITE_STEP_OPTIONS: [&str; 3] = ["OUTPUT", "CREATE_INDEX", "COMPRESSION_LEVEL"];

/// The tool as a transform of a variant stream in replace mode
/// (docs/chaining.md section 34): each record read under the header in
/// front and written under `HEADER`'s. Rebuild mode reads the VCF twice,
/// so it is refused. The VCF is the chain's `write` step's.
pub fn variant_transform(inv: &Invocation) -> Result<BuildVariantTransform> {
    if let Some(name) = WRITE_STEP_OPTIONS.iter().find(|n| inv.get(n).is_some()) {
        return Err(Error::Usage(format!(
            "{name} belongs to the VCF a write step writes: a transform of a chain writes \
             none (-o r.vcf.gz or write PATH)"
        )));
    }
    let (header, enforce, _) = mode(inv)?;
    let Some(header) = header else {
        return Err(Error::Usage(
            "FixVcfHeader without HEADER reads the VCF twice; run it on its own".to_owned(),
        ));
    };
    split_vcfs::refuse_bcf(&header)?;
    split_vcfs::must_exist(&header)?;
    Ok(Box::new(move |up: &mut Arc<VcfHeader>| {
        let (out, keeps_version) = replacement(up, &header, enforce)?;
        out.check_contig_names().map_err(Error::Metric)?;
        check_version(&out, keeps_version)?;
        let picks = picks(up, &out);
        let out = Arc::new(out);
        let mut encoder = Encoder::new_for(up, &out);
        if let Some(picks) = picks {
            encoder.reorder(picks);
        }
        Ok(Box::new(Fixing {
            out,
            encoder,
            counters: Counters::default(),
            line: String::new(),
        }) as Box<dyn VariantTransform>)
    }))
}

/// The transform of [`variant_transform`].
struct Fixing {
    out: Arc<VcfHeader>,
    encoder: Encoder,
    counters: Counters,
    line: String,
}

impl VariantTransform for Fixing {
    fn header(&self, _up: &Arc<VcfHeader>) -> Result<Arc<VcfHeader>> {
        Ok(Arc::clone(&self.out))
    }

    fn apply(&mut self, batch: &mut Vec<VcfLine>) -> Result<()> {
        let mut failure = None;
        let counters = &mut self.counters;
        batch.retain_mut(|line| {
            if failure.is_some() {
                return false;
            }
            counters.records_in += 1;
            self.line.clear();
            match self.encoder.encode(&self.out, &line.text, &mut self.line) {
                Ok(Some(_)) => {
                    if self.line != line.text {
                        counters.changed += 1;
                        std::mem::swap(&mut line.text, &mut self.line);
                    }
                    counters.records_out += 1;
                    true
                }
                Ok(None) => false,
                Err(message) => {
                    failure = Some(Error::Metric(format!(
                        "record {}: {message}",
                        counters.records_in
                    )));
                    false
                }
            }
        });
        failure.map_or(Ok(()), Err)
    }

    fn counters(&self) -> Counters {
        self.counters
    }
}

#[cfg(test)]
mod tests;
