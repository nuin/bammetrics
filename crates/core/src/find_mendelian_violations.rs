//! Picard 3.5.0 `FindMendelianViolations`: per trio of a PED file, the
//! variant sites of a VCF where the trio could be judged and the
//! violations of Mendelian inheritance found there, by type.
//!
//! - The PED is read as `PedFile.fromFile` reads it
//!   ([`crate::pedigree::PedFile`]): a line without six fields is skipped
//!   with Picard's `ERROR` line, rows in `String.compareTo` order of the
//!   individual id. A row whose mother, father or offspring is not a sample
//!   of the VCF is dropped with Picard's `WARNING` line, the missing names
//!   in `HashSet` order; a founder row (`0 0`) is one of them.
//! - Each record is judged as `MendelianViolationDetector.accumulate`
//!   judges it ([`detector`]): filtered and non-variant records and the
//!   contigs of `SKIP_CHROMS` are skipped; a trio is skipped at a record
//!   where any of its genotypes holds a no-call, an allele that is not one
//!   base or two different alternates, more than two alleles in all, no
//!   variant, an offspring het under `MIN_HET_FRACTION`, a quality under
//!   `MIN_GQ` (`PL[0]` for a de novo candidate) or a depth under `MIN_DP`.
//!   `FEMALE_CHROMS` outside `PSEUDO_AUTOSOMAL_REGIONS` are haploid for a
//!   male offspring, `MALE_CHROMS` for a male one (others skipped there).
//! - The input is read whole and needs no index (docs/07; Picard reads it
//!   by `##contig` segments through its index): only records on a
//!   `##contig` line with a length, at a position from 1 to that length,
//!   are judged, as Picard's segment queries find them. `THREAD_COUNT`
//!   is checked and changes nothing.
//! - The metrics rows come out in the order of the `HashMap` that
//!   `Collectors.groupingBy` fills with the keys
//!   `FAMILY|FATHER|MOTHER|OFFSPRING` ([`crate::java::compute_if_absent_order`]).
//! - `VCF_DIR` gets one VCF per family ([`family_vcf`]): the violations of
//!   the family's trios, `MV` and `AC_Orig`, `AF_Orig`, `AN_Orig` added,
//!   under the input's header lines plus four `##INFO` lines and the
//!   samples mother, father, offspring. Files are written only for PED
//!   rows whose three samples are in the VCF and differ (docs/07: Picard
//!   3.5.0 also builds one for every other row and fails on a founder row,
//!   `BUG: VCF header has duplicate sample names`, after the metrics file).
//!   Every byte is computed before the first file is written; the family
//!   files are renamed into place as one set, then the metrics file is
//!   written.

mod detector;
pub mod family_vcf;

use std::collections::HashSet;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::error::{Error, Result};
use crate::java::{StringHashSet, compute_if_absent_order, string_hash_code};
use crate::metric::{MetricRow, MetricsOutput, ToolOutput, Value};
use crate::pedigree::{PedFile, Sex};
use crate::registry::{self, Invocation, Opt, Tool};
use crate::vcf::{VcfHeader, VcfLines};

pub use detector::{Counts, Detector, Par, Trio};

/// The extension of the metrics file of the tool as a chain tap.
pub const EXTENSION: &str = "mendelian_violation_metrics";

const COLUMNS: [&str; 14] = [
    "FAMILY_ID",
    "MOTHER",
    "FATHER",
    "OFFSPRING",
    "OFFSPRING_SEX",
    "NUM_VARIANT_SITES",
    "NUM_DIPLOID_DENOVO",
    "NUM_HOMVAR_HOMVAR_HET",
    "NUM_HOMREF_HOMVAR_HOM",
    "NUM_HOM_HET_HOM",
    "NUM_HAPLOID_DENOVO",
    "NUM_HAPLOID_OTHER",
    "NUM_OTHER",
    "TOTAL_MENDELIAN_VIOLATIONS",
];

/// One `MendelianViolationMetrics` row.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Row {
    pub family: String,
    pub mother: String,
    pub father: String,
    pub offspring: String,
    pub sex: Sex,
    pub counts: Counts,
}

impl MetricRow for Row {
    const CLASS: &'static str = "picard.vcf.MendelianViolations.MendelianViolationMetrics";
    const COLUMNS: &'static [&'static str] = &COLUMNS;

    fn values(&self) -> Vec<Value> {
        let c = &self.counts;
        vec![
            self.family.clone().into(),
            self.mother.clone().into(),
            self.father.clone().into(),
            self.offspring.clone().into(),
            self.sex.name().to_owned().into(),
            c.variant_sites.into(),
            c.diploid_denovo.into(),
            c.homvar_homvar_het.into(),
            c.homref_homvar_hom.into(),
            c.hom_het_hom.into(),
            c.haploid_denovo.into(),
            c.haploid_other.into(),
            c.other.into(),
            c.total_violations().into(),
        ]
    }
}

/// The default `PSEUDO_AUTOSOMAL_REGIONS`.
const DEFAULT_PAR: [&str; 4] = [
    "X:60001-2699520",
    "X:154931044-155260560",
    "chrX:10001-2781479",
    "chrX:155701383-156030895",
];

pub const TOOL: Tool = Tool {
    name: "FindMendelianViolations",
    summary: "one row per trio of the PED whose three samples are in the VCF: the variant \
              sites where the trio could be judged and the Mendelian violations by type; \
              VCF_DIR gets one VCF of violations per family.",
    options: &[
        Opt::path(
            &["INPUT", "I"],
            "The VCF to read (plain, gzip or BGZF by its first bytes); no index is needed.",
        )
        .required(),
        Opt::path(
            &["TRIOS", "PED"],
            "The PED file of trios (a name ending in .gz, .gzip or .bfq is gunzipped).",
        )
        .required(),
        Opt::output(&["OUTPUT", "O"])
            .with_help("The metrics file.")
            .required(),
        Opt::int(
            &["MIN_GQ", "GQ"],
            "The least genotype quality (default 30).",
        ),
        Opt::int(&["MIN_DP", "DP"], "The least depth (default 0)."),
        Opt::float(
            &["MIN_HET_FRACTION", "MINHET"],
            "The least allele balance of a het offspring (default 0.3).",
        ),
        Opt::path(
            &["VCF_DIR"],
            "An existing directory for one VCF of violations per family.",
        )
        .written(),
        Opt::text(
            &["SKIP_CHROMS"],
            "A contig skipped; repeat for each, each adds to MT and chrM, null clears.",
        )
        .repeated(),
        Opt::text(
            &["MALE_CHROMS"],
            "A male sex chromosome; repeat for each, each adds to Y and chrY, null clears.",
        )
        .repeated(),
        Opt::text(
            &["FEMALE_CHROMS"],
            "A female sex chromosome; repeat for each, each adds to X and chrX, null clears.",
        )
        .repeated(),
        Opt::text(
            &["PSEUDO_AUTOSOMAL_REGIONS", "PAR"],
            "A pseudo-autosomal region as chr:start-end; repeat for each, each adds to the \
             GRCh37 and GRCh38 regions of X, null clears.",
        )
        .repeated(),
        Opt::int(
            &["THREAD_COUNT"],
            "At least 1; the output does not depend on it (default 1).",
        ),
        Opt::bool(
            &["TAB_MODE"],
            "The PED fields are split at each tab, not at whitespace (default false).",
        ),
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
        registry::REFERENCE_NOT_DECODED,
        Opt::text(
            &["VALIDATION_STRINGENCY"],
            "STRICT (default) fails on an INFO, FILTER or FORMAT key the header lacks when a \
             violation is written to VCF_DIR; LENIENT or SILENT writes it as read.",
        ),
    ],
    run: run_tool,
    collector: None,
    status: None,
};

/// Every option the tool takes.
#[derive(Clone, Debug)]
pub struct Options {
    pub trios: PathBuf,
    pub min_gq: i32,
    pub min_dp: i32,
    pub min_het_fraction: f64,
    pub vcf_dir: Option<PathBuf>,
    pub skip: HashSet<String>,
    pub male: HashSet<String>,
    pub female: HashSet<String>,
    /// `PSEUDO_AUTOSOMAL_REGIONS` as given, parsed with the PED.
    pub par: Vec<String>,
    pub tab_mode: bool,
    /// `VALIDATION_STRINGENCY` is not `STRICT`: a key the header lacks is
    /// written to a family VCF as read.
    pub allow_missing: bool,
}

/// A `Set<String>` option: each value added to `default`, `null` clearing.
fn set_option(inv: &Invocation, key: &str, default: &[&str]) -> Result<Vec<String>> {
    registry::picard_list(
        default.iter().map(|s| (*s).to_owned()).collect(),
        inv.all(key),
        |value| Ok(value.to_owned()),
    )
}

/// `customCommandLineValidation`: the names both sex chromosome lists hold,
/// in the order of `new HashSet<>(FEMALE_CHROMS)` after `retainAll`.
fn overlap(female: &[String], male: &[String]) -> Vec<String> {
    let mut given = StringHashSet::new();
    for name in female {
        given.insert(name);
    }
    let mut both = StringHashSet::copy_of(given.iter());
    for name in given.iter() {
        if !male.iter().any(|m| m == name) {
            both.remove(name);
        }
    }
    both.iter().into_iter().map(str::to_owned).collect()
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let female = set_option(inv, "FEMALE_CHROMS", &["X", "chrX"])?;
        let male = set_option(inv, "MALE_CHROMS", &["Y", "chrY"])?;
        let both = overlap(&female, &male);
        if !both.is_empty() {
            return Err(Error::Usage(format!(
                "The following chromosomes were listed as both male and female sex chromosomes: \
                 [{}]",
                both.join(", ")
            )));
        }
        let threads: i64 = inv.parse("THREAD_COUNT", 1)?;
        if threads < 1 {
            return Err(Error::Usage(
                "Multithreading value must exceed 0.".to_owned(),
            ));
        }
        let trios = inv
            .get("TRIOS")
            .map(PathBuf::from)
            .ok_or_else(|| Error::Usage("TRIOS is required".to_owned()))?;
        Ok(Self {
            trios,
            min_gq: inv.parse("MIN_GQ", 30)?,
            min_dp: inv.parse("MIN_DP", 0)?,
            min_het_fraction: inv.parse("MIN_HET_FRACTION", 0.3)?,
            vcf_dir: inv
                .get("VCF_DIR")
                .filter(|v| *v != "null")
                .map(PathBuf::from),
            skip: set_option(inv, "SKIP_CHROMS", &["MT", "chrM"])?
                .into_iter()
                .collect(),
            male: male.into_iter().collect(),
            female: female.into_iter().collect(),
            par: set_option(inv, "PSEUDO_AUTOSOMAL_REGIONS", &DEFAULT_PAR)?,
            tab_mode: inv.flag("TAB_MODE", false)?,
            allow_missing: inv.stringency()? != crate::sam_text::Stringency::Strict,
        })
    }
}

/// `String.split` by one character that is no regex metacharacter: the
/// whole text when it holds none, else the pieces less trailing empty ones.
fn java_split(text: &str, separator: char) -> Vec<&str> {
    if !text.contains(separator) {
        return vec![text];
    }
    let mut parts: Vec<&str> = text.split(separator).collect();
    while parts.last().is_some_and(|p| p.is_empty()) {
        parts.pop();
    }
    parts
}

/// `parseIntervalLists`: each region `contig:start-end` through
/// `String.split` and `Integer.parseInt`, failing as they fail.
pub fn parse_par(regions: &[String]) -> Result<Vec<Par>> {
    let java = |class: &str, message: String| Error::Metric(format!("{class}: {message}"));
    let index = |at: usize, length: usize| {
        java(
            "java.lang.ArrayIndexOutOfBoundsException",
            format!("Index {at} out of bounds for length {length}"),
        )
    };
    let number = |text: &str| {
        crate::java::parse_integer(text, 32)
            .map(|n| n as i32)
            .map_err(|message| java("java.lang.NumberFormatException", message))
    };
    regions
        .iter()
        .map(|region| {
            let parts = java_split(region, ':');
            if parts.len() < 2 {
                return Err(index(1, parts.len()));
            }
            let range = java_split(parts[1], '-');
            if range.len() < 2 {
                return Err(index(1, range.len()));
            }
            Ok(Par {
                contig: parts[0].to_owned(),
                start: number(range[0])?,
                end: number(range[1])?,
            })
        })
        .collect()
}

/// `generateTrioMetricsBase`: a trio per PED row, in the PED's order, less
/// the rows with a name the VCF's samples lack (each noted as Picard's
/// `WARNING` line).
pub fn trios(ped: &PedFile, samples: &[String]) -> Vec<Trio> {
    let column = |name: &str| samples.iter().position(|s| s == name);
    let mut kept = Vec::new();
    for row in ped.values() {
        let names = [&row.maternal, &row.paternal, &row.individual];
        let mut missing = StringHashSet::copy_of(names.iter().map(|n| n.as_str()));
        for name in names {
            if column(name).is_some() {
                missing.remove(name);
            }
        }
        if !missing.is_empty() {
            crate::note!(
                "WARNING FindMendelianViolations Removing trio due to the following missing \
                 samples in VCF: [{}]",
                missing.iter().join(", ")
            );
            continue;
        }
        kept.push(Trio {
            family: row.family.clone(),
            mother: row.maternal.clone(),
            father: row.paternal.clone(),
            offspring: row.individual.clone(),
            sex: row.sex,
            columns: [
                column(&row.maternal).expect("checked"),
                column(&row.paternal).expect("checked"),
                column(&row.individual).expect("checked"),
            ],
        });
    }
    kept
}

/// `PedFile.fromFile` with Picard's `ERROR` line per skipped line.
pub fn read_ped(path: &Path, tab_mode: bool) -> Result<PedFile> {
    let (ped, skipped) = PedFile::read(path, tab_mode)?;
    for line in skipped {
        crate::note!(
            "ERROR PedFile Ped file line contained invalid number of fields, skipping: {line}"
        );
    }
    Ok(ped)
}

/// The rows of `trios` with their counts, in the order of the `HashMap`
/// `Collectors.groupingBy` fills with the keys `FAMILY|FATHER|MOTHER|OFFSPRING`
/// (`computeIfAbsent`: a new key first in its bin).
pub fn rows(trios: &[Trio], counts: &[Counts]) -> Result<Vec<Row>> {
    let hashes: Vec<i32> = trios
        .iter()
        .map(|t| {
            string_hash_code(&format!(
                "{}|{}|{}|{}",
                t.family, t.father, t.mother, t.offspring
            ))
        })
        .collect();
    let order = compute_if_absent_order(&hashes).ok_or_else(|| {
        Error::Metric(
            "the trio keys fill one HashMap bin past 8 entries, whose order (a tree bin) is \
             not modelled"
                .to_owned(),
        )
    })?;
    Ok(order
        .into_iter()
        .map(|i| Row {
            family: trios[i].family.clone(),
            mother: trios[i].mother.clone(),
            father: trios[i].father.clone(),
            offspring: trios[i].offspring.clone(),
            sex: trios[i].sex,
            counts: counts[i].clone(),
        })
        .collect())
}

/// The detector of `opts` over a VCF with `header`: the PED read, the trios
/// filtered, the regions parsed, in Picard's order.
pub fn detector(
    opts: &Options,
    header: &Arc<VcfHeader>,
    keep_violations: bool,
) -> Result<Detector> {
    let ped = read_ped(&opts.trios, opts.tab_mode)?;
    let trios = trios(&ped, header.samples());
    let par = parse_par(&opts.par)?;
    Detector::new(opts, header, trios, par, keep_violations)
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let opts = Options::from_invocation(inv)?;
    crate::split_vcfs::must_exist(&inv.input)?;
    crate::split_vcfs::must_exist(&opts.trios)?;
    if let Some(dir) = &opts.vcf_dir {
        crate::split_sam::check_directory(dir)?;
    }
    // No OUTPUT under `--format json` alone: the registry writes the form.
    if let Some(output) = &inv.output {
        registry::check_writable([output.as_path()], &inv.inputs)?;
    }
    let mut lines = VcfLines::open(&inv.input)?;
    let header = Arc::clone(lines.header_mut());
    let mut detector = detector(&opts, &header, opts.vcf_dir.is_some())?;
    let families = match &opts.vcf_dir {
        Some(dir) => {
            let plan = family_vcf::plan(dir, detector.trios(), &header, opts.allow_missing)?;
            let paths: Vec<&Path> = plan.paths().collect();
            registry::check_writable(paths, &inv.inputs)?;
            Some(plan)
        }
        None => None,
    };
    let mut line = String::new();
    let mut side = None;
    while lines.next_line_with_side(&mut line, &mut side)? {
        detector
            .accept_line_with_side(&line, side.as_deref())
            .map_err(|message| Error::Metric(format!("{}: {message}", inv.input.display())))?;
    }
    let (trios, counts, violations) = detector.finish();
    if let Some(plan) = families {
        plan.write(&violations)?;
    }
    Ok(ToolOutput::file(MetricsOutput::from_rows(
        &rows(&trios, &counts)?,
        None,
    )))
}

/// The tool as a tap of a variant stream (docs/chaining.md section 33):
/// the trios judged on the lines at its position. In a chain `OUTPUT` is
/// the prefix the chain gives, the file `PREFIX.mendelian_violation_metrics`.
/// `VCF_DIR` is refused: its files depend on the PED and cannot be planned
/// before the read.
pub fn variant_tap(inv: &Invocation) -> Result<crate::stage::variant::BuildVariantSink> {
    use crate::stage::variant::VariantSink;
    let opts = Options::from_invocation(inv)?;
    if opts.vcf_dir.is_some() {
        return Err(Error::Usage(
            "VCF_DIR writes one VCF per family of the PED, which a chain cannot plan before it \
             reads: run find-mendelian-violations on its own for VCF_DIR"
                .to_owned(),
        ));
    }
    crate::split_vcfs::must_exist(&opts.trios)?;
    parse_par(&opts.par)?;
    let prefix = inv
        .output
        .clone()
        .ok_or_else(|| Error::Usage("OUTPUT is required".to_owned()))?;
    let path = crate::variant_calling_metrics::output_path(&prefix, EXTENSION);
    Ok(Box::new(move |header| {
        let detector = detector(&opts, header, false)?;
        Ok(Box::new(Tap {
            detector,
            path,
            lines: 0,
        }) as Box<dyn VariantSink>)
    }))
}

/// [`variant_tap`]'s sink.
struct Tap {
    detector: Detector,
    path: PathBuf,
    lines: u64,
}

impl crate::stage::variant::VariantSink for Tap {
    fn accept_batch(
        &mut self,
        _header: &VcfHeader,
        batch: &[crate::stage::variant::VcfLine],
    ) -> Result<()> {
        for line in batch {
            self.lines += 1;
            self.detector
                .accept_line_with_side(&line.text, line.side.as_deref())
                .map_err(|message| Error::Metric(format!("record {}: {message}", self.lines)))?;
        }
        Ok(())
    }

    fn finish(self: Box<Self>) -> Result<crate::stage::Products> {
        let (trios, counts, _) = self.detector.finish();
        let rows = rows(&trios, &counts)?;
        Ok(crate::stage::Products::metrics(ToolOutput {
            main: None,
            extra: vec![(self.path, MetricsOutput::from_rows(&rows, None))],
            status: 0,
        }))
    }
}

#[cfg(test)]
mod tests;
