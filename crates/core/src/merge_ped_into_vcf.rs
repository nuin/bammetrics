//! Picard 3.5.0 `MergePedIntoVcf`: a single-sample arrays VCF whose
//! genotype is replaced by the one a zCall PED holds for each marker.
//!
//! - `PED_FILE` is one line of zCall alleles (`A`, `B` or `0`, two per
//!   marker in `MAP_FILE` order, [`crate::pedigree::ZCallPed`]);
//!   `ZCALL_THRESHOLDS_FILE` gives each marker's X and Y thresholds
//!   ([`crate::pedigree::read_thresholds`]).
//! - Each record is edited as [`crate::vcf::zcall`] lists: `GT` and `GTZ`
//!   hold the zCall alleles as indexes, `GTA` the original genotype, `AN`,
//!   `AC` and `AF` are recomputed, `zthresh_X` and `zthresh_Y` set.
//! - The header gains `##zcallVersion`, `##zcallThresholds` (the file's
//!   name), the two `zthresh` INFO lines and the `GTA` and `GTZ` FORMAT
//!   lines; a line of the same key or ID already there stays.
//! - The index is always written (`.tbi` beside a `.vcf.gz`, `.idx` beside
//!   a plain VCF, which needs `##contig` lines); no `.md5`. Records are
//!   written in input order, unsorted input included.
//! - Picard catches every exception after its file checks, prints the
//!   stack trace, exits 0 and leaves the records written so far. Here a
//!   failure exits 1 with the exception's class and message, writes no
//!   file and keeps an earlier `OUTPUT`. An `OUTPUT` that is an input is
//!   refused.

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::compare_metrics::JavaFile;
use crate::error::{Error, Result};
use crate::metric::{MetricsOutput, ToolOutput, Value};
use crate::pedigree::{self, ZCallPed};
use crate::registry::{self, Invocation, Opt, Tool};
use crate::split_vcfs;
use crate::stage::Counters;
use crate::stage::variant::{BuildVariantTransform, VariantTransform, VcfLine};
use crate::vcf::zcall::{Sides, ZCallEdit};
use crate::vcf::{Count, StructuredLine, VcfHeader, VcfLines};
use crate::vcf_writer::{self, VcfFormat, VcfOptions, VcfWriter};

pub const TOOL: Tool = Tool {
    name: "MergePedIntoVcf",
    summary: "writes OUTPUT: the single-sample VCF with each genotype replaced by the zCall \
              alleles of PED_FILE (GT, GTZ), the original one kept as GTA, and zthresh_X and \
              zthresh_Y from the thresholds file. Returns one row: the records written.",
    options: &[
        Opt::path(
            &["ORIGINAL_VCF", "VCF"],
            "The single-sample autocall VCF (plain, gzip or BGZF by its first bytes).",
        )
        .required(),
        Opt::path(
            &["PED_FILE", "PED"],
            "The single-sample zCall PED: six ignored fields, then two alleles (A, B or 0) \
             per MAP line.",
        )
        .required(),
        Opt::path(
            &["MAP_FILE", "MAP"],
            "The MAP of the PED: its second field names each marker.",
        )
        .required(),
        Opt::path(
            &["ZCALL_THRESHOLDS_FILE", "ZCALL_T_FILE"],
            "The zCall thresholds, tab separated: marker, X, Y (NA in both for none).",
        )
        .required(),
        Opt::text(
            &["ZCALL_VERSION"],
            "The value of the ##zcallVersion header line.",
        )
        .required(),
        Opt::path(
            &["OUTPUT", "O"],
            "The VCF to write: block-compressed for a name ending in .gz, .gzip, .bgz or .bgzf, \
             else plain text for .vcf.",
        )
        .written()
        .required(),
        Opt::ignored_bool(
            &["CREATE_INDEX"],
            "Picard always indexes this tool's output",
        ),
        split_vcfs::MD5_OPTION,
        split_vcfs::COMPRESSION_OPTION,
        Opt::rejected(&["INPUT", "I"]),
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

/// Every option the tool takes.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Options {
    pub vcf: PathBuf,
    pub ped: PathBuf,
    pub map: PathBuf,
    pub thresholds: PathBuf,
    pub version: String,
    pub output: PathBuf,
    pub compression_level: u8,
    pub threads: usize,
}

fn required<'i>(inv: &'i Invocation, key: &str) -> Result<&'i str> {
    inv.get(key)
        .filter(|v| *v != "null")
        .ok_or_else(|| Error::Usage(format!("Option '{key}' is required.")))
}

/// `ZCALL_VERSION` as Picard's command-line header takes it: a line feed
/// is refused.
fn version_of(inv: &Invocation) -> Result<String> {
    let version = required(inv, "ZCALL_VERSION")?;
    if version.contains('\n') {
        return Err(Error::Usage(format!(
            "ZCALL_VERSION={version:?}: Supplied String contains illegal character '\\n'"
        )));
    }
    Ok(version.to_owned())
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let writer = split_vcfs::WriterOptions::from_invocation(inv)?;
        Ok(Self {
            vcf: PathBuf::from(required(inv, "ORIGINAL_VCF")?),
            ped: PathBuf::from(required(inv, "PED_FILE")?),
            map: PathBuf::from(required(inv, "MAP_FILE")?),
            thresholds: PathBuf::from(required(inv, "ZCALL_THRESHOLDS_FILE")?),
            version: version_of(inv)?,
            output: PathBuf::from(required(inv, "OUTPUT")?),
            compression_level: writer.compression_level,
            threads: writer.threads,
        })
    }
}

/// `IOUtil.assertFileIsReadable`.
pub(crate) fn assert_readable(path: &Path) -> Result<()> {
    let file = JavaFile::new(&path.to_string_lossy());
    let on_disk = Path::new(&file.absolute);
    let message = if !on_disk.exists() {
        "Cannot read non-existent file"
    } else if on_disk.is_dir() {
        "Cannot read file because it is a directory"
    } else if std::fs::File::open(on_disk).is_err() {
        "File exists but is not readable"
    } else {
        return Ok(());
    };
    Err(Error::Metric(format!("{message}: {}", file.uri())))
}

/// The header lines `addAdditionalHeaderFields` adds, each kept out when
/// the header already holds its key or ID.
pub fn add_header_lines(header: &mut VcfHeader, version: &str, thresholds: &Path) {
    let name = thresholds
        .file_name()
        .map_or_else(String::new, |n| n.to_string_lossy().into_owned());
    header.add_other_if_absent("zcallVersion", version);
    header.add_other_if_absent("zcallThresholds", &name);
    for (id, description) in [
        ("zthresh_X", "zCall X threshold"),
        ("zthresh_Y", "zCall Y threshold"),
    ] {
        header.add_if_absent(StructuredLine::Info {
            id: id.to_owned(),
            number: Count::Fixed(1),
            ty: "Float".to_owned(),
            description: description.to_owned(),
        });
    }
    for (id, description) in [
        ("GTA", "Illumina Autocall Genotype"),
        ("GTZ", "zCall Genotype"),
    ] {
        header.add_if_absent(StructuredLine::Format {
            id: id.to_owned(),
            number: Count::Fixed(1),
            ty: "String".to_owned(),
            description: description.to_owned(),
        });
    }
}

/// The single-sample check of `doWork`.
fn check_single_sample(header: &VcfHeader) -> Result<()> {
    if header.samples().len() > 1 {
        return Err(Error::Metric(
            "picard.PicardException: MergePedIntoVCF only works with single-sample VCFs."
                .to_owned(),
        ));
    }
    Ok(())
}

/// Run the tool: the records written.
pub fn merge(opts: &Options) -> Result<u64> {
    for file in [&opts.ped, &opts.map, &opts.thresholds] {
        assert_readable(file)?;
    }
    crate::compare_metrics::check_writable(&opts.output.to_string_lossy())?;
    let options = VcfOptions {
        compression_level: opts.compression_level,
        threads: opts.threads,
        index: true,
        md5: false,
    };
    options.check(&opts.output)?;
    let files = options.files(&opts.output);
    let inputs = [
        opts.vcf.clone(),
        opts.ped.clone(),
        opts.map.clone(),
        opts.thresholds.clone(),
    ];
    registry::check_writable(files.iter().map(PathBuf::as_path), &inputs)?;
    let thresholds = pedigree::read_thresholds(&opts.thresholds)?;
    let ped = ZCallPed::read(&opts.ped, &opts.map)?;
    if !opts.vcf.exists() {
        let file = JavaFile::new(&opts.vcf.to_string_lossy());
        return Err(Error::Metric(format!(
            "htsjdk.tribble.TribbleException$MalformedFeatureFile: Unable to parse header with \
             error: {}, for input source: {}",
            file.absolute,
            file.uri()
        )));
    }
    let mut lines = VcfLines::open(&opts.vcf)?;
    check_single_sample(lines.header())?;
    let input = lines.shared_header();
    {
        let header = Arc::make_mut(lines.header_mut());
        add_header_lines(header, &opts.version, &opts.thresholds);
    }
    let output = lines.shared_header();
    output
        .check_contig_names()
        .map_err(|message| Error::Metric(format!("{}: {message}", opts.vcf.display())))?;
    if VcfFormat::of(&opts.output)? == VcfFormat::Plain && output.dictionary().is_none() {
        return Err(vcf_writer::no_reference_dictionary(&opts.output));
    }
    let edit = ZCallEdit::new(&input, &output);
    let sides = Sides {
        ped: &ped,
        thresholds: &thresholds,
    };
    let bcf = VcfFormat::of(&opts.output)? == VcfFormat::Bcf;
    let mut writer = VcfWriter::create_shared(&opts.output, output, options)?;
    let mut line = String::new();
    let mut edited = String::new();
    let mut side = None;
    while lines.next_line_with_side(&mut line, &mut side)? {
        edited.clear();
        if edit
            .edit(&line, &sides, &mut edited)
            .map_err(Error::Metric)?
        {
            if bcf && sets_thresholds(&edited) {
                return Err(Error::Metric(THRESHOLD_TEXT_IN_BCF.to_owned()));
            }
            writer.write_encoded_with(&edited, side.as_deref())?;
        }
    }
    let records = writer.records();
    writer.finish()?;
    Ok(records)
}

/// What `BCF2FieldEncoder.Float` throws on the `zthresh_X` value Picard
/// sets as the text of the thresholds file: a BCF `OUTPUT` fails at the
/// first record with a threshold row (Picard prints the trace, exits 0
/// and leaves the records before it).
const THRESHOLD_TEXT_IN_BCF: &str = "java.lang.ClassCastException: class java.lang.String \
     cannot be cast to class java.lang.Double (java.lang.String and java.lang.Double are in \
     module java.base of loader 'bootstrap')";

/// True when the encoded record `line` sets `zthresh_X` or `zthresh_Y`.
fn sets_thresholds(line: &str) -> bool {
    line.split('\t')
        .nth(7)
        .is_some_and(|info| info.split(';').any(|kv| kv.starts_with("zthresh_")))
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let opts = Options::from_invocation(inv)?;
    let records = merge(&opts)?;
    let rows = vec![vec![Value::from(records as i64)]];
    Ok(MetricsOutput::text(&COLUMNS, rows, String::new()).into())
}

/// The options a transform of a chain leaves to its `write` step.
const WRITE_STEP_OPTIONS: [&str; 3] = ["OUTPUT", "CREATE_INDEX", "COMPRESSION_LEVEL"];

/// The tool as a transform of a variant stream (docs/chaining.md section
/// 34): each record edited as the tool edits it. The three side files are
/// read when the step is built, so their errors come before the first
/// read; the VCF is the chain's `write` step's.
pub fn variant_transform(inv: &Invocation) -> Result<BuildVariantTransform> {
    if let Some(name) = WRITE_STEP_OPTIONS.iter().find(|n| inv.get(n).is_some()) {
        return Err(Error::Usage(format!(
            "{name} belongs to the VCF a write step writes: a transform of a chain writes \
             none (-o r.vcf.gz or write PATH)"
        )));
    }
    let version = version_of(inv)?;
    let path = |key: &str| required(inv, key).map(PathBuf::from);
    let (ped_file, map_file, thresholds_file) = (
        path("PED_FILE")?,
        path("MAP_FILE")?,
        path("ZCALL_THRESHOLDS_FILE")?,
    );
    for file in [&ped_file, &map_file, &thresholds_file] {
        assert_readable(file)?;
    }
    let thresholds = pedigree::read_thresholds(&thresholds_file)?;
    let ped = ZCallPed::read(&ped_file, &map_file)?;
    Ok(Box::new(move |header: &mut Arc<VcfHeader>| {
        header.check_contig_names().map_err(Error::Metric)?;
        check_single_sample(header)?;
        let input = Arc::clone(header);
        add_header_lines(Arc::make_mut(header), &version, &thresholds_file);
        Ok(Box::new(Zcalled {
            edit: ZCallEdit::new(&input, header),
            output: Arc::clone(header),
            ped,
            thresholds,
            counters: Counters::default(),
            edited: String::new(),
        }) as Box<dyn VariantTransform>)
    }))
}

/// The transform of [`variant_transform`].
struct Zcalled {
    edit: ZCallEdit,
    output: Arc<VcfHeader>,
    ped: ZCallPed,
    thresholds: HashMap<String, (String, String)>,
    counters: Counters,
    edited: String,
}

impl VariantTransform for Zcalled {
    fn header(&self, _up: &Arc<VcfHeader>) -> Result<Arc<VcfHeader>> {
        Ok(Arc::clone(&self.output))
    }

    fn apply(&mut self, batch: &mut Vec<VcfLine>) -> Result<()> {
        let sides = Sides {
            ped: &self.ped,
            thresholds: &self.thresholds,
        };
        let counters = &mut self.counters;
        let mut failure = None;
        batch.retain_mut(|line| {
            if failure.is_some() {
                return false;
            }
            counters.records_in += 1;
            self.edited.clear();
            match self.edit.edit(&line.text, &sides, &mut self.edited) {
                Ok(true) => {
                    std::mem::swap(&mut line.text, &mut self.edited);
                    counters.records_out += 1;
                    counters.changed += 1;
                    true
                }
                Ok(false) => false,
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
