//! `bammetrics report`: verdicts, sample pages and the run index from a
//! directory of Picard metrics files (docs/05 phase 6). No BAM is read.

use std::fmt::Write as _;
use std::fs;
use std::io::Write as _;
use std::path::{Path, PathBuf};

use bammetrics_core::cleanup::AtomicFile;
use bammetrics_core::metrics_file::CivilTime;
use bammetrics_report::{Options, SampleSummary, Tally, page_name, verdict_name};
use bammetrics_verdict::{Band, Preset, Status, evaluate};
use clap::Args;

use crate::discover::{self, SAMPLE_RULE, Sample, Skipped};
use crate::error::{Error, Result};
use crate::pdf::{Pdf, PdfArgs, pdf_name};

/// The preset option both verbs share.
pub const PRESET_HELP: &str = "A shipped preset (generic, clinical-panel, wgs, rna-seq) or the \
path of a preset TOML file (docs/verdict.md).";

/// What `report --help` says under the options.
fn after_help() -> String {
    format!(
        "Files: OUT/SAMPLE.verdict.json, OUT/SAMPLE.report.html and OUT/index.html, each \
written whole and renamed into place; --pdf adds OUT/SAMPLE.report.pdf, and --pdf-only writes \
the verdict and the PDF of each sample and no page or index. The PDF needs a binary built with \
the cargo feature pdf. A failed verdict still exits 0 (1 on an error, 2 on a usage error); \
bammetrics check gates on the verdict.\n\n{FILE_RULE}\n\n{SAMPLE_RULE}"
    )
}

/// What counts as a metrics file, as `--help` prints it.
pub const FILE_RULE: &str = "A metrics file is any file whose text holds a ## METRICS CLASS \
block (or a ## HISTOGRAM section under a Picard header), whatever its name, at any depth. A \
file that looks like one and does not parse is listed on stderr and left out.";

#[derive(Args)]
#[command(after_help = after_help())]
pub struct ReportArgs {
    /// Directories holding Picard metrics files, searched at any depth.
    #[arg(required = true, value_name = "DIR")]
    pub dirs: Vec<PathBuf>,
    #[arg(long, default_value = "generic", value_name = "NAME|FILE", help = PRESET_HELP)]
    pub preset: String,
    /// Where the files go (default: DIR, when one directory is given).
    #[arg(short = 'o', short_alias = 'O', long, value_name = "OUT")]
    pub output: Option<PathBuf>,
    /// Draw every plot family the files have data for, under passing checks too.
    #[arg(long)]
    pub all_plots: bool,
    /// The date printed on every page (default: now, as 2026-01-02 03:04:05 UTC).
    #[arg(long, value_name = "ISO")]
    pub date: Option<String>,
    /// Write SAMPLE.report.pdf beside each page: the page's content as a
    /// tagged PDF (cargo feature pdf).
    #[arg(long)]
    pub pdf: bool,
    /// Write SAMPLE.verdict.json and SAMPLE.report.pdf only: no HTML page and
    /// no index.html.
    #[arg(long)]
    pub pdf_only: bool,
    /// Write a single stateless cohort report (OUT/cohort.html, and OUT/cohort.pdf
    /// with --pdf or --pdf-only) over the explicit directories passed in, with
    /// strip plots, MAD outliers, heat table, and non-passing sample details.
    #[arg(long)]
    pub cohort: bool,
    #[command(flatten)]
    pub pdf_options: PdfArgs,
}

impl ReportArgs {
    /// The option that asked for the PDF, for its errors.
    fn pdf_option(&self) -> &'static str {
        if self.pdf_only { "--pdf-only" } else { "--pdf" }
    }
}

/// Write `contents` to `path` through [`AtomicFile`]: a temporary file
/// beside it, renamed into place, so a reader never sees a partial file. The
/// temporary file is opened with `create_new` (O_EXCL), which refuses an
/// existing path and never follows a symlink, so a pre-placed link cannot
/// redirect the write. A file that is replaced keeps its permissions (a
/// 0600 output stays 0600; its temporary file is 0600 from the start), and
/// a signal removes the temporary file. A `path` under `/dev`, and a named
/// pipe, device or symbolic link this user owns, are written in place, as
/// `-o` of the tool verbs is; one of those owned by another user is an error.
pub fn write_atomic(path: &Path, contents: impl AsRef<[u8]>) -> Result<()> {
    write_through(AtomicFile::new(path), contents.as_ref())
}

/// [`write_atomic`] through the given file.
fn write_through(file: AtomicFile, contents: &[u8]) -> Result<()> {
    let mut out = file.create().map_err(|e| Error::io(file.writing(), e))?;
    out.write_all(contents)
        .and_then(|()| out.sync_all())
        .map_err(|e| Error::io(file.path(), e))?;
    drop(out);
    let path = file.path().to_path_buf();
    file.commit().map_err(|e| Error::io(&path, e))
}

/// The samples under `dirs`, and one line per file that did not parse
/// (`bammetrics: skipped PATH: REASON`), for the caller to print. An empty
/// result is an error; the skipped lines then go through
/// [`bammetrics_core::log::note`] first, since they say why.
pub fn samples(dirs: &[PathBuf]) -> Result<(Vec<Sample>, Vec<String>)> {
    let (samples, skipped) = discover::samples(dirs)?;
    let skipped: Vec<String> = skipped
        .iter()
        .map(|Skipped { path, reason }| format!("bammetrics: skipped {}: {reason}", path.display()))
        .collect();
    if samples.is_empty() {
        for line in &skipped {
            bammetrics_core::note!("{line}");
        }
        let dirs: Vec<String> = dirs.iter().map(|d| d.display().to_string()).collect();
        return Err(Error::Input(format!(
            "no metrics file under {} (a file with a ## METRICS CLASS block)",
            dirs.join(", ")
        )));
    }
    Ok((samples, skipped))
}

/// What [`write`] wrote: the output directory, every file in write order
/// (verdict, page and PDF per sample, then the index), one summary per
/// sample.
pub struct Written {
    pub out: PathBuf,
    pub files: Vec<PathBuf>,
    pub samples: Vec<SampleSummary>,
    /// One line per metrics file that did not parse, as the command
    /// prints it on standard error.
    pub skipped: Vec<String>,
}

pub fn run(args: ReportArgs) -> Result<u8> {
    let written = write(&args)?;
    for line in &written.skipped {
        bammetrics_core::note!("{line}");
    }
    print!(
        "{}",
        summary(
            &written.samples,
            &written.out,
            written.files.len(),
            !args.pdf_only && !args.cohort
        )
    );
    Ok(0)
}

/// `report` without the summary: every file written.
pub fn write(args: &ReportArgs) -> Result<Written> {
    let pdf = args
        .pdf_options
        .prepare(args.pdf || args.pdf_only, args.pdf_option())?;
    let preset = Preset::resolve(&args.preset)?;
    let out = match (&args.output, args.dirs.as_slice()) {
        (Some(out), _) => out.clone(),
        (None, [one]) => one.clone(),
        (None, _) => {
            return Err(Error::Usage(
                "several directories: say where the files go with -o OUT".to_owned(),
            ));
        }
    };
    // `report DIR -o missing/../DIR` would make `missing` and write
    // through it into the directory it reads.
    if let Some(what) = crate::verbs::unresolved_output(&out) {
        return Err(crate::error::VerbError::usage("report", what)
            .from("-o")
            .hint(crate::verbs::UNRESOLVED_HINT)
            .into());
    }
    let (samples, skipped) = samples(&args.dirs)?;
    // A run that fails after this point still says which files it skipped.
    write_samples(args, pdf.as_ref(), &preset, out, &samples)
        .map(|(out, files, summaries)| Written {
            out,
            files,
            samples: summaries,
            skipped: skipped.clone(),
        })
        .inspect_err(|_| {
            for line in &skipped {
                bammetrics_core::note!("{line}");
            }
        })
}

/// Two samples whose names sanitize to one file stem (`a/b` and `a_b`)
/// would write one page, verdict and PDF; the run is refused before any
/// file is written.
fn refuse_shared_stems(samples: &[Sample]) -> Result<()> {
    let mut seen: std::collections::HashMap<String, &str> = std::collections::HashMap::new();
    for sample in samples {
        let stem = bammetrics_report::index::safe_stem(&sample.name);
        if let Some(first) = seen.insert(stem.clone(), &sample.name) {
            return Err(Error::Input(format!(
                "samples {first:?} and {:?} would both write {}: rename one",
                sample.name,
                page_name(&sample.name)
            )));
        }
    }
    Ok(())
}

/// The files of [`write`] for `samples` under `out`: each sample's
/// verdict, page and PDF, then the index.
fn write_samples(
    args: &ReportArgs,
    pdf: Option<&Pdf>,
    preset: &Preset,
    out: PathBuf,
    samples: &[Sample],
) -> Result<(PathBuf, Vec<PathBuf>, Vec<SampleSummary>)> {
    refuse_shared_stems(samples)?;
    fs::create_dir_all(&out).map_err(|e| Error::io(&out, e))?;
    let html = !args.pdf_only;
    let date = args.date.clone().unwrap_or_else(|| CivilTime::now().iso());
    let options = Options {
        all_plots: args.all_plots,
        date: &date,
    };
    let verdicts: Vec<_> = samples
        .iter()
        .map(|sample| evaluate(preset, &sample.inputs, Some(&sample.name)))
        .collect();
    if args.cohort {
        let cohort_samples: Vec<bammetrics_report::CohortSample<'_>> = samples
            .iter()
            .zip(&verdicts)
            .map(|(s, v)| bammetrics_report::CohortSample {
                verdict: v,
                inputs: &s.inputs,
            })
            .collect();
        let cohort_pdf = match pdf {
            Some(pdf) => Some(pdf.render_cohort(&cohort_samples, &date, args.all_plots)?),
            None => None,
        };
        let mut files = Vec::with_capacity(2);
        if html {
            let page = bammetrics_report::render_cohort(&cohort_samples, &options);
            let cohort_file = out.join("cohort.html");
            write_atomic(&cohort_file, &page)?;
            files.push(cohort_file);
        }
        if let (Some(pdf), Some(bytes)) = (pdf, cohort_pdf) {
            let pdf_file = out.join("cohort.pdf");
            let all_inputs: Vec<_> = samples
                .iter()
                .flat_map(|s| s.inputs.iter().cloned())
                .collect();
            pdf.save(&pdf_file, &bytes, &all_inputs)?;
            files.push(pdf_file);
        }
        let summaries = verdicts
            .into_iter()
            .map(|v| {
                let href = format!(
                    "cohort.html#detail-{}",
                    bammetrics_report::index::safe_stem(&v.sample)
                );
                SampleSummary::new(v, href)
            })
            .collect();
        return Ok((out, files, summaries));
    }

    // Every PDF is rendered before the first file is written: a sample name
    // the fonts cannot set fails the run with nothing written.
    let pdfs = match pdf {
        Some(pdf) => samples
            .iter()
            .zip(&verdicts)
            .map(|(s, v)| pdf.render(v, &s.inputs, &date, args.all_plots).map(Some))
            .collect::<Result<Vec<_>>>()?,
        None => vec![None; samples.len()],
    };
    let mut summaries = Vec::with_capacity(samples.len());
    let mut files = Vec::with_capacity(3 * samples.len() + 1);
    for ((sample, verdict), bytes) in samples.iter().zip(verdicts).zip(pdfs) {
        let verdict_file = out.join(verdict_name(&sample.name));
        write_atomic(&verdict_file, verdict.to_json())?;
        files.push(verdict_file);
        if html {
            let page = bammetrics_report::render(&verdict, &sample.inputs, &options);
            let page_file = out.join(page_name(&sample.name));
            write_atomic(&page_file, &page)?;
            files.push(page_file);
        }
        if let (Some(pdf), Some(bytes)) = (pdf, bytes) {
            let pdf_file = out.join(pdf_name(&sample.name));
            pdf.save(&pdf_file, &bytes, &sample.inputs)?;
            files.push(pdf_file);
        }
        summaries.push(SampleSummary::new(verdict, page_name(&sample.name)));
    }
    if html {
        let index = out.join("index.html");
        write_atomic(
            &index,
            bammetrics_report::render_index(&summaries, &options),
        )?;
        files.push(index);
    }
    Ok((out, files, summaries))
}

/// How many reason lines one sample gets in the summary.
const REASONS_PER_SAMPLE: usize = 3;
/// Above this many samples the summary lists only the ones that did not pass.
const LISTED_SAMPLES: usize = 10;

fn band_word(band: Band) -> &'static str {
    match band {
        Band::Pass => "PASS",
        Band::Warn => "WARN",
        Band::Fail => "FAIL",
        Band::Incomplete => "INCOMPLETE",
    }
}

/// `5 fail, 8 pass, 1 not measured`: the non-zero counts of a verdict.
fn counts_line(counts: bammetrics_verdict::Counts) -> String {
    let mut parts = Vec::new();
    for (n, word) in [
        (counts.fail, "fail"),
        (counts.warn, "warn"),
        (counts.pass, "pass"),
        (counts.not_measured, "not measured"),
    ] {
        if n > 0 {
            parts.push(format!("{n} {word}"));
        }
    }
    parts.join(", ")
}

/// The one-screen summary of docs/05 section 4.10: a header, one line per
/// sample with its fails and warns (collapsed past three), then the files
/// written and the index path (`index_written` false under `--pdf-only`).
pub fn summary(samples: &[SampleSummary], out: &Path, files: usize, index_written: bool) -> String {
    let rows = bammetrics_report::index::sorted(samples);
    let tally = Tally::of(samples);
    let mut text = String::new();
    if let Some(first) = rows.first() {
        let p = &first.verdict.preset;
        let _ = writeln!(
            text,
            "{} sample{}, preset {} v{} ({}), bammetrics {}",
            samples.len(),
            if samples.len() == 1 { "" } else { "s" },
            p.name,
            p.version,
            p.hash.get(..6).unwrap_or(&p.hash),
            first.verdict.tool_version
        );
    }
    let width = rows
        .iter()
        .map(|s| s.verdict.sample.chars().count())
        .max()
        .unwrap_or(0);
    let listed = samples.len() <= LISTED_SAMPLES;
    for row in &rows {
        let v = &row.verdict;
        if !listed && v.status == Band::Pass {
            continue;
        }
        let _ = writeln!(
            text,
            "{:<10}  {:<width$}  {}",
            band_word(v.status),
            v.sample,
            counts_line(v.counts)
        );
        if !listed {
            continue;
        }
        let issues: Vec<_> = [Status::Fail, Status::Warn]
            .into_iter()
            .flat_map(|status| v.checks.iter().filter(move |c| c.status == status))
            .collect();
        for check in issues.iter().take(REASONS_PER_SAMPLE) {
            let _ = writeln!(
                text,
                "  {:<4}  {}",
                check.status.name().to_uppercase(),
                check.reason.as_deref().unwrap_or(&check.label)
            );
        }
        if issues.len() > REASONS_PER_SAMPLE {
            let _ = writeln!(
                text,
                "  +{} more, see {}",
                issues.len() - REASONS_PER_SAMPLE,
                row.href
            );
        }
    }
    if !listed {
        let _ = writeln!(text, "{:<10}  {} samples", "PASS", tally.pass);
    }
    if index_written {
        let _ = writeln!(
            text,
            "wrote {files} files to {}, index {}",
            out.display(),
            out.join("index.html").display()
        );
    } else {
        let _ = writeln!(text, "wrote {files} files to {}", out.display());
    }
    if tally.worst() != Band::Pass {
        text.push_str("the verdict does not change the exit code; bammetrics check gates on it\n");
    }
    text
}

#[cfg(test)]
mod atomic_tests {
    use super::*;

    #[test]
    fn two_names_with_one_file_stem_are_refused() {
        let sample = |name: &str| Sample {
            name: name.to_owned(),
            dir: PathBuf::from("."),
            inputs: Vec::new(),
        };
        let err = refuse_shared_stems(&[sample("a/b"), sample("c"), sample("a_b")])
            .expect_err("a/b and a_b share a_b.report.html");
        assert_eq!(
            err.to_string(),
            "samples \"a/b\" and \"a_b\" would both write a_b.report.html: rename one"
        );
        assert!(refuse_shared_stems(&[sample("a/b"), sample("a.b")]).is_ok());
    }

    fn scratch(name: &str) -> PathBuf {
        let dir =
            std::env::temp_dir().join(format!("bammetrics-atomic-{}-{name}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).expect("scratch directory");
        dir
    }

    #[test]
    fn writes_through_a_fresh_temporary_name_and_overwrites_in_place() {
        let dir = scratch("plain");
        let path = dir.join("a.html");
        write_atomic(&path, "one").expect("first write");
        write_atomic(&path, "two").expect("second write");
        assert_eq!(fs::read_to_string(&path).expect("read"), "two");
        let names: Vec<String> = fs::read_dir(&dir)
            .expect("list")
            .map(|e| e.expect("entry").file_name().to_string_lossy().into_owned())
            .collect();
        assert_eq!(names, ["a.html"], "no temporary file is left behind");
        let _ = fs::remove_dir_all(&dir);
    }

    #[cfg(unix)]
    #[test]
    fn a_symlink_at_the_temporary_path_fails_the_write_instead_of_being_followed() {
        let dir = scratch("symlink");
        let victim = dir.join("victim.txt");
        fs::write(&victim, "keep me").expect("victim");
        let path = dir.join("index.html");
        let file = AtomicFile::new(&path);
        let tmp = file.writing().to_path_buf();
        assert_ne!(tmp, path);
        std::os::unix::fs::symlink(&victim, &tmp).expect("symlink");
        let err = write_through(file, b"overwritten").expect_err("create_new refuses the link");
        let name = tmp
            .file_name()
            .expect("name")
            .to_string_lossy()
            .into_owned();
        assert!(err.to_string().contains(&name), "{err}");
        assert_eq!(fs::read_to_string(&victim).expect("read"), "keep me");
        assert!(!path.exists());
        let _ = fs::remove_dir_all(&dir);
    }

    /// A 0600 output stays 0600 when it is replaced, whatever the umask.
    #[cfg(unix)]
    #[test]
    fn a_replaced_file_keeps_its_mode() {
        use std::os::unix::fs::PermissionsExt;
        let dir = scratch("mode");
        let path = dir.join("s.verdict.json");
        fs::write(&path, "old").expect("old");
        fs::set_permissions(&path, fs::Permissions::from_mode(0o600)).expect("chmod");
        write_atomic(&path, "new").expect("write");
        let mode = fs::metadata(&path).expect("metadata").permissions().mode() & 0o777;
        assert_eq!(mode, 0o600);
        assert_eq!(fs::read_to_string(&path).expect("read"), "new");
        let _ = fs::remove_dir_all(&dir);
    }
}
