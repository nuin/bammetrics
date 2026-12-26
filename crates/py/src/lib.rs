use std::collections::BTreeMap;
use std::path::PathBuf;

use bammetrics_cli::chain::keywords::KwValue;
use bammetrics_core::alignment_summary::{self, DEFAULT_MAX_INSERT_SIZE};
use bammetrics_core::collect::{self, Outputs, Request};
use bammetrics_core::histogram::Histogram;
use bammetrics_core::hs_metrics::{self, COLUMNS};
use bammetrics_core::insert_size::{self, Options};
use bammetrics_core::levels::{Level, parse_levels};
use bammetrics_core::metric::{MetricRow, MetricsOutput, Value};
use bammetrics_core::metrics_file::MetricsDoc;
use bammetrics_core::pass;
use bammetrics_core::quality_yield;
use bammetrics_core::record::Orientation;
use bammetrics_core::registry::{self, Tool};
use bammetrics_verdict::{Preset, evaluate_files};
use pyo3::exceptions::{PyAttributeError, PyTypeError};
use pyo3::prelude::*;
use pyo3::types::{PyCFunction, PyDict, PyList, PyTuple};

mod chain;
mod doctor;
mod fresh_thread;
mod spawn;
mod verbs;

use verbs::{input_error, usage_error};

/// Declares a row class: every field readable as an attribute, `to_dict()`
/// returning them in declaration order, and a `__repr__` that shows the
/// fields named after `repr`.
macro_rules! row_class {
    (
        $(#[$meta:meta])*
        $name:ident { $($field:ident: $ty:ty),+ $(,)? }
        repr [$($shown:ident),+ $(,)?]
    ) => {
        $(#[$meta])*
        #[pyclass(get_all)]
        #[derive(Clone)]
        struct $name {
            $($field: $ty),+
        }

        #[pymethods]
        impl $name {
            /// Every field as {name: value}, in declaration order.
            fn to_dict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
                let dict = PyDict::new(py);
                $(dict.set_item(stringify!($field), &self.$field)?;)+
                Ok(dict)
            }

            fn __repr__(&self) -> String {
                let shown: Vec<String> = vec![$(format!("{}={:?}", stringify!($shown), self.$shown)),+];
                format!("{}({})", stringify!($name), shown.join(", "))
            }
        }
    };
}

row_class! {
    InsertSizeMetrics {
    pair_orientation: String,
    read_pairs: i64,
    min_insert_size: i64,
    max_insert_size: i64,
    median_insert_size: f64,
    mode_insert_size: i64,
    median_absolute_deviation: f64,
    mean_insert_size: f64,
    standard_deviation: f64,
    width_of_10_percent: i64,
    width_of_20_percent: i64,
    width_of_30_percent: i64,
    width_of_40_percent: i64,
    width_of_50_percent: i64,
    width_of_60_percent: i64,
    width_of_70_percent: i64,
    width_of_80_percent: i64,
    width_of_90_percent: i64,
    width_of_95_percent: i64,
    width_of_99_percent: i64,
    sample: Option<String>,
    library: Option<String>,
    read_group: Option<String>,
    }
    repr [pair_orientation, read_pairs, median_insert_size, mean_insert_size, standard_deviation]
}

impl From<insert_size::Row> for InsertSizeMetrics {
    fn from(r: insert_size::Row) -> Self {
        Self {
            pair_orientation: r.orientation.as_str().to_owned(),
            read_pairs: r.read_pairs,
            min_insert_size: r.min_insert_size,
            max_insert_size: r.max_insert_size,
            median_insert_size: r.median_insert_size,
            mode_insert_size: r.mode_insert_size,
            median_absolute_deviation: r.median_absolute_deviation,
            mean_insert_size: r.mean_insert_size,
            standard_deviation: r.standard_deviation,
            width_of_10_percent: r.widths[0],
            width_of_20_percent: r.widths[1],
            width_of_30_percent: r.widths[2],
            width_of_40_percent: r.widths[3],
            width_of_50_percent: r.widths[4],
            width_of_60_percent: r.widths[5],
            width_of_70_percent: r.widths[6],
            width_of_80_percent: r.widths[7],
            width_of_90_percent: r.widths[8],
            width_of_95_percent: r.widths[9],
            width_of_99_percent: r.widths[10],
            sample: r.labels.sample,
            library: r.labels.library,
            read_group: r.labels.read_group,
        }
    }
}

#[pyfunction]
#[pyo3(name = "insert_size", signature = (
    path,
    minimum_pct=0.05,
    deviations=10.0,
    histogram_width=None,
    min_histogram_width=None,
    include_duplicates=false,
    metric_accumulation_level=None,
    reference=None,
))]
#[allow(clippy::too_many_arguments)]
fn py_insert_size(
    py: Python<'_>,
    path: &str,
    minimum_pct: f32,
    deviations: f64,
    histogram_width: Option<i64>,
    min_histogram_width: Option<i64>,
    include_duplicates: bool,
    metric_accumulation_level: Option<Vec<String>>,
    reference: Option<PathBuf>,
) -> PyResult<Vec<InsertSizeMetrics>> {
    let levels = metric_accumulation_level
        .map_or_else(|| Ok(vec![Level::AllReads]), |values| parse_levels(&values));
    let opts = Options {
        minimum_pct,
        deviations,
        histogram_width,
        min_histogram_width,
        include_duplicates,
        levels: levels.map_err(|e| py_error(&e))?,
    };
    let path = path.to_owned();
    let rows = py
        .detach(move || {
            fresh_thread::run(move || insert_size::run_over_bam(&path, reference.as_deref(), &opts))
        })?
        .map_err(|e| py_error(&e))?;
    Ok(rows.into_iter().map(Into::into).collect())
}

row_class! {
    /// One `AlignmentSummaryMetrics` row; field names are Picard's columns in
    /// lower case.
    AlignmentSummaryMetrics {
    category: String,
    total_reads: i64,
    pf_reads: i64,
    pct_pf_reads: f64,
    pf_noise_reads: i64,
    pf_reads_aligned: i64,
    pct_pf_reads_aligned: f64,
    pf_aligned_bases: i64,
    pf_hq_aligned_reads: i64,
    pf_hq_aligned_bases: i64,
    pf_hq_aligned_q20_bases: i64,
    pf_hq_median_mismatches: f64,
    pf_mismatch_rate: f64,
    pf_hq_error_rate: f64,
    pf_indel_rate: f64,
    mean_read_length: f64,
    sd_read_length: f64,
    median_read_length: f64,
    mad_read_length: f64,
    min_read_length: f64,
    max_read_length: f64,
    mean_aligned_read_length: f64,
    reads_aligned_in_pairs: i64,
    pct_reads_aligned_in_pairs: f64,
    pf_reads_improper_pairs: i64,
    pct_pf_reads_improper_pairs: f64,
    bad_cycles: i64,
    strand_balance: f64,
    pct_chimeras: f64,
    pct_adapter: f64,
    pct_softclip: f64,
    pct_hardclip: f64,
    avg_pos_3prime_softclip_length: f64,
    }
    repr [category, total_reads, pf_reads_aligned, pf_mismatch_rate]
}

impl From<alignment_summary::Row> for AlignmentSummaryMetrics {
    fn from(r: alignment_summary::Row) -> Self {
        Self {
            category: r.category.as_str().to_owned(),
            total_reads: r.total_reads,
            pf_reads: r.pf_reads,
            pct_pf_reads: r.pct_pf_reads,
            pf_noise_reads: r.pf_noise_reads,
            pf_reads_aligned: r.pf_reads_aligned,
            pct_pf_reads_aligned: r.pct_pf_reads_aligned,
            pf_aligned_bases: r.pf_aligned_bases,
            pf_hq_aligned_reads: r.pf_hq_aligned_reads,
            pf_hq_aligned_bases: r.pf_hq_aligned_bases,
            pf_hq_aligned_q20_bases: r.pf_hq_aligned_q20_bases,
            pf_hq_median_mismatches: r.pf_hq_median_mismatches,
            pf_mismatch_rate: r.pf_mismatch_rate,
            pf_hq_error_rate: r.pf_hq_error_rate,
            pf_indel_rate: r.pf_indel_rate,
            mean_read_length: r.mean_read_length,
            sd_read_length: r.sd_read_length,
            median_read_length: r.median_read_length,
            mad_read_length: r.mad_read_length,
            min_read_length: r.min_read_length,
            max_read_length: r.max_read_length,
            mean_aligned_read_length: r.mean_aligned_read_length,
            reads_aligned_in_pairs: r.reads_aligned_in_pairs,
            pct_reads_aligned_in_pairs: r.pct_reads_aligned_in_pairs,
            pf_reads_improper_pairs: r.pf_reads_improper_pairs,
            pct_pf_reads_improper_pairs: r.pct_pf_reads_improper_pairs,
            bad_cycles: r.bad_cycles,
            strand_balance: r.strand_balance,
            pct_chimeras: r.pct_chimeras,
            pct_adapter: r.pct_adapter,
            pct_softclip: r.pct_softclip,
            pct_hardclip: r.pct_hardclip,
            avg_pos_3prime_softclip_length: r.avg_pos_3prime_softclip_length,
        }
    }
}

/// `CollectAlignmentSummaryMetrics` at `ALL_READS`. A list given for
/// `expected_pair_orientations` or `adapter_sequences` replaces Picard's
/// default (`["FR"]` and its six Illumina adapters); `None` keeps it.
#[pyfunction]
#[pyo3(name = "alignment_summary", signature = (
    path,
    reference=None,
    max_insert_size=DEFAULT_MAX_INSERT_SIZE,
    expected_pair_orientations=None,
    adapter_sequences=None,
    collect_alignment_information=true,
))]
fn py_alignment_summary(
    py: Python<'_>,
    path: &str,
    reference: Option<PathBuf>,
    max_insert_size: i32,
    expected_pair_orientations: Option<Vec<String>>,
    adapter_sequences: Option<Vec<String>>,
    collect_alignment_information: bool,
) -> PyResult<Vec<AlignmentSummaryMetrics>> {
    let defaults = alignment_summary::Options::default();
    let expected_orientations = match expected_pair_orientations {
        None => defaults.expected_orientations,
        Some(names) => names
            .iter()
            .map(|n| n.parse::<Orientation>())
            .collect::<Result<_, _>>()
            .map_err(|e| usage_error(e.to_string()))?,
    };
    let opts = alignment_summary::Options {
        reference,
        max_insert_size,
        expected_orientations,
        adapter_sequences: adapter_sequences.unwrap_or(defaults.adapter_sequences),
        collect_alignment_information,
        ..defaults
    };
    let path = path.to_owned();
    let report = py
        .detach(move || fresh_thread::run(move || alignment_summary::run_over_bam(&path, &opts)))?
        .map_err(|e| py_error(&e))?;
    Ok(report.rows.into_iter().map(Into::into).collect())
}

row_class! {
    /// The `QualityYieldMetrics` row; field names are Picard's columns in lower case.
    QualityYieldMetrics {
    total_reads: i64,
    pf_reads: i64,
    read_length: i32,
    total_bases: i64,
    pf_bases: i64,
    q20_bases: i64,
    pf_q20_bases: i64,
    q30_bases: i64,
    pf_q30_bases: i64,
    q20_equivalent_yield: i64,
    pf_q20_equivalent_yield: i64,
    }
    repr [total_reads, total_bases, q30_bases]
}

impl From<quality_yield::Row> for QualityYieldMetrics {
    fn from(r: quality_yield::Row) -> Self {
        Self {
            total_reads: r.total_reads,
            pf_reads: r.pf_reads,
            read_length: r.read_length,
            total_bases: r.total_bases,
            pf_bases: r.pf_bases,
            q20_bases: r.q20_bases,
            pf_q20_bases: r.pf_q20_bases,
            q30_bases: r.q30_bases,
            pf_q30_bases: r.pf_q30_bases,
            q20_equivalent_yield: r.q20_equivalent_yield,
            pf_q20_equivalent_yield: r.pf_q20_equivalent_yield,
        }
    }
}

/// `CollectQualityYieldMetrics`: one `QualityYieldMetrics` for the BAM.
#[pyfunction]
#[pyo3(name = "quality_yield", signature = (
    path,
    use_original_qualities=true,
    include_secondary_alignments=false,
    include_supplemental_alignments=false,
    reference=None,
))]
fn py_quality_yield(
    py: Python<'_>,
    path: &str,
    use_original_qualities: bool,
    include_secondary_alignments: bool,
    include_supplemental_alignments: bool,
    reference: Option<PathBuf>,
) -> PyResult<QualityYieldMetrics> {
    let opts = quality_yield::Options {
        use_original_qualities,
        include_secondary_alignments,
        include_supplemental_alignments,
    };
    let path = path.to_owned();
    py.detach(move || {
        fresh_thread::run(move || quality_yield::run_over_bam(&path, reference.as_deref(), &opts))
    })?
    .map(Into::into)
    .map_err(|e| py_error(&e))
}

/// The `HsMetrics` row. Every Picard column is an attribute in lower case
/// (`m.mean_target_coverage`); `HS_LIBRARY_SIZE` and the read-group columns
/// may be None. The two histograms are dicts keyed by depth or quality.
#[pyclass]
struct HsMetrics {
    fields: Vec<(String, Value)>,
    /// `high_quality_coverage_count`: target bases per high-quality depth.
    #[pyo3(get)]
    high_quality_coverage: BTreeMap<i64, f64>,
    /// `unfiltered_baseq_count`: on-target bases above Q2 per base quality.
    #[pyo3(get)]
    unfiltered_base_quality: BTreeMap<i64, f64>,
}

fn histogram_dict(histogram: &Histogram) -> BTreeMap<i64, f64> {
    histogram
        .keys()
        .map(|k| (k, histogram.get(k).unwrap_or(0.0)))
        .collect()
}

#[pymethods]
impl HsMetrics {
    fn __getattr__(&self, py: Python<'_>, name: &str) -> PyResult<Py<PyAny>> {
        let field = self
            .fields
            .iter()
            .find(|(column, _)| column == name)
            .map(|(_, field)| field)
            .ok_or_else(|| PyAttributeError::new_err(format!("HsMetrics has no field {name:?}")))?;
        value_object(py, field)
    }

    /// Every column, in Picard's order, as {lower-case name: value}. The two
    /// histograms are attributes, not entries.
    fn to_dict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let dict = PyDict::new(py);
        for (name, field) in &self.fields {
            dict.set_item(name, value_object(py, field)?)?;
        }
        Ok(dict)
    }

    fn __repr__(&self) -> String {
        let text = |name: &str| {
            self.fields
                .iter()
                .find(|(column, _)| column == name)
                .map_or_else(String::new, |(_, f)| f.picard_text())
        };
        format!(
            "HsMetrics(bait_set={}, mean_target_coverage={}, pct_target_bases_20x={})",
            text("bait_set"),
            text("mean_target_coverage"),
            text("pct_target_bases_20x")
        )
    }
}

impl From<hs_metrics::Report> for HsMetrics {
    /// The `ALL_READS` row: the only one the native `hs_metrics` call makes.
    fn from(report: hs_metrics::Report) -> Self {
        let row = report.hs_rows().into_iter().next().unwrap_or_default();
        Self {
            fields: COLUMNS
                .iter()
                .map(|c| c.to_ascii_lowercase())
                .zip(row.values())
                .collect(),
            high_quality_coverage: histogram_dict(&report.depth),
            unfiltered_base_quality: histogram_dict(&report.base_quality),
        }
    }
}

/// One path or a list of paths, as Picard's repeatable interval options.
fn path_list(value: &Bound<'_, PyAny>) -> PyResult<Vec<PathBuf>> {
    match value.extract::<PathBuf>() {
        Ok(path) => Ok(vec![path]),
        Err(_) => value.extract::<Vec<PathBuf>>(),
    }
}

/// `CollectHsMetrics`: one `HsMetrics` for the BAM. `bait_intervals` and
/// `target_intervals` take a path or a list of paths (interval lists or BED).
/// `per_base_coverage` names a file for Picard's PER_BASE_COVERAGE output.
#[pyfunction]
#[pyo3(name = "hs_metrics", signature = (
    path,
    bait_intervals,
    target_intervals,
    reference=None,
    bait_set_name=None,
    minimum_mapping_quality=hs_metrics::DEFAULT_MINIMUM_MAPPING_QUALITY,
    minimum_base_quality=hs_metrics::DEFAULT_MINIMUM_BASE_QUALITY,
    clip_overlapping_reads=true,
    include_indels=false,
    coverage_cap=hs_metrics::DEFAULT_COVERAGE_CAP,
    near_distance=hs_metrics::DEFAULT_NEAR_DISTANCE,
    sample_size=hs_metrics::DEFAULT_SAMPLE_SIZE,
    per_base_coverage=None,
))]
#[allow(clippy::too_many_arguments)]
fn py_hs_metrics(
    py: Python<'_>,
    path: &str,
    bait_intervals: &Bound<'_, PyAny>,
    target_intervals: &Bound<'_, PyAny>,
    reference: Option<PathBuf>,
    bait_set_name: Option<String>,
    minimum_mapping_quality: i32,
    minimum_base_quality: i32,
    clip_overlapping_reads: bool,
    include_indels: bool,
    coverage_cap: i32,
    near_distance: i32,
    sample_size: usize,
    per_base_coverage: Option<PathBuf>,
) -> PyResult<HsMetrics> {
    let opts = hs_metrics::Options {
        bait_intervals: path_list(bait_intervals)?,
        target_intervals: path_list(target_intervals)?,
        bait_set_name,
        reference,
        minimum_mapping_quality,
        minimum_base_quality,
        clip_overlapping_reads,
        include_indels,
        coverage_cap,
        near_distance,
        sample_size,
        per_base_coverage,
        ..hs_metrics::Options::default()
    };
    let path = path.to_owned();
    py.detach(move || fresh_thread::run(move || hs_metrics::run_over_bam(&path, &opts)))?
        .map(Into::into)
        .map_err(|e| py_error(&e))
}

/// An error from the core as a Python exception: bad arguments as
/// ValueError, everything else as IOError.
fn py_error(e: &bammetrics_core::Error) -> PyErr {
    match e {
        bammetrics_core::Error::Usage(message) => usage_error(message.clone()),
        other => input_error(other.to_string()),
    }
}

/// Several metrics from one pass over the BAM. `metrics` lists any of
/// "quality_yield", "alignment_summary", "insert_size" and "hs_metrics"; by
/// default the first three, plus "hs_metrics" when `hs` is given. `hs` is a
/// list of (bait_intervals, target_intervals) pairs, one `CollectHsMetrics`
/// run each; each side takes a path or a list of paths. `reference` goes to
/// alignment_summary and hs_metrics. Every other option is Picard's default.
/// `threads` is the BGZF worker count (default: cores, at most 8).
///
/// Returns {name: result}, each result as the single-metric function
/// returns it, and a list of HsMetrics for "hs_metrics". With
/// `output_prefix`, every metric is also written as a Picard file, named as
/// by `bammetrics collect -O PREFIX`. `hs_per_base` (needs `output_prefix`)
/// also writes each HS run's per-base coverage, as `--hs-per-base` does. A
/// failed metric raises, after the files of the others are written.
///
/// The form of docs/05 section 5 takes verb names (`metrics=["insert-size",
/// "gc-bias"]`) or `output=PREFIX`, plus the `qc` keywords in
/// [`verbs::COLLECT_KEYWORDS`]: it runs those collectors as `qc` does and
/// returns a `Run` with `.metrics` and `.files`.
#[pyfunction]
#[pyo3(name = "collect", signature = (
    path,
    metrics=None,
    reference=None,
    hs=None,
    output_prefix=None,
    threads=None,
    hs_per_base=false,
    *,
    output=None,
    panel=None,
    ref_flat=None,
    strand=None,
    ribosomal_intervals=None,
))]
#[allow(clippy::too_many_arguments)]
fn py_collect<'py>(
    py: Python<'py>,
    path: Bound<'py, PyAny>,
    metrics: Option<Vec<String>>,
    reference: Option<Bound<'py, PyAny>>,
    hs: Option<Bound<'py, PyAny>>,
    output_prefix: Option<PathBuf>,
    threads: Option<Bound<'py, PyAny>>,
    hs_per_base: bool,
    output: Option<Bound<'py, PyAny>>,
    panel: Option<Bound<'py, PyAny>>,
    ref_flat: Option<Bound<'py, PyAny>>,
    strand: Option<Bound<'py, PyAny>>,
    ribosomal_intervals: Option<Bound<'py, PyAny>>,
) -> PyResult<Py<PyAny>> {
    let verb_names = metrics
        .as_ref()
        .is_some_and(|names| names.iter().any(|n| n.contains('-')));
    let qc_only = [&output, &panel, &ref_flat, &strand, &ribosomal_intervals];
    if !verb_names && qc_only.iter().all(|o| o.is_none()) {
        let reference = reference
            .map(|r| argument::<PathBuf>("reference", &r))
            .transpose()?;
        let hs = hs.map(|h| argument("hs", &h)).transpose()?;
        let threads = threads
            .map(|t| argument::<usize>("threads", &t))
            .transpose()?
            .map(|threads| {
                pass::check_threads(threads).map_err(|e| {
                    usage_error(format!("bammetrics collect: threads={threads} is {e}"))
                })
            })
            .transpose()?;
        let path: PathBuf = argument("path", &path)?;
        return collect_dict(
            py,
            path,
            metrics,
            reference,
            hs,
            output_prefix,
            threads,
            hs_per_base,
        )
        .map(|d| d.into_any().unbind());
    }
    if output_prefix.is_some() || hs_per_base {
        return Err(usage_error(
            "bammetrics collect: output_prefix and hs_per_base belong to the form with \
             snake-case metric names; with verb names, give output",
        ));
    }
    let options = PyDict::new(py);
    for (name, value) in [
        ("output", output),
        ("reference", reference),
        ("hs", hs),
        ("panel", panel),
        ("ref_flat", ref_flat),
        ("strand", strand),
        ("ribosomal_intervals", ribosomal_intervals),
        ("threads", threads),
    ] {
        if let Some(value) = value {
            options.set_item(name, value)?;
        }
    }
    verbs::collect_run(py, &path, metrics, &options).map(Py::into_any)
}

/// An argument of [`py_collect`] taken by hand, as pyo3 takes the others:
/// a wrong type is a `TypeError` that names the argument.
fn argument<'py, T: FromPyObjectOwned<'py>>(name: &str, value: &Bound<'py, PyAny>) -> PyResult<T> {
    value.extract::<T>().map_err(|e| {
        let e: PyErr = e.into();
        let py = value.py();
        let error = PyTypeError::new_err(format!("argument '{name}': {}", e.value(py)));
        error.set_cause(py, Some(e));
        error
    })
}

/// The form of [`py_collect`] with snake-case metric names: a dict of
/// row objects.
#[allow(clippy::too_many_arguments)]
fn collect_dict<'py>(
    py: Python<'py>,
    path: PathBuf,
    metrics: Option<Vec<String>>,
    reference: Option<PathBuf>,
    hs: Option<Vec<(Bound<'py, PyAny>, Bound<'py, PyAny>)>>,
    output_prefix: Option<PathBuf>,
    threads: Option<usize>,
    hs_per_base: bool,
) -> PyResult<Bound<'py, PyDict>> {
    const NAMES: [&str; 4] = [
        "quality_yield",
        "alignment_summary",
        "insert_size",
        "hs_metrics",
    ];
    let hs = hs.unwrap_or_default();
    let wanted = metrics.unwrap_or_else(|| {
        let n = if hs.is_empty() { 3 } else { 4 };
        NAMES[..n].iter().map(|s| (*s).to_owned()).collect()
    });
    if let Some(unknown) = wanted.iter().find(|m| !NAMES.contains(&m.as_str())) {
        return Err(usage_error(format!(
            "unknown metric {unknown:?}; expected one of {NAMES:?}"
        )));
    }
    let has = |name: &str| wanted.iter().any(|m| m == name);
    if has("hs_metrics") == hs.is_empty() {
        return Err(usage_error(
            "\"hs_metrics\" in metrics and a non-empty hs list go together",
        ));
    }
    if hs_per_base && (hs.is_empty() || output_prefix.is_none()) {
        return Err(usage_error(
            "hs_per_base needs a non-empty hs list and output_prefix",
        ));
    }
    let mut request = Request {
        quality_yield: has("quality_yield").then(quality_yield::Options::default),
        alignment_summary: has("alignment_summary").then(|| alignment_summary::Options {
            reference: reference.clone(),
            ..alignment_summary::Options::default()
        }),
        insert_size: has("insert_size").then(Options::default),
        hs_metrics: hs
            .iter()
            .map(|(baits, targets)| {
                Ok(hs_metrics::Options {
                    bait_intervals: path_list(baits)?,
                    target_intervals: path_list(targets)?,
                    reference: reference.clone(),
                    ..hs_metrics::Options::default()
                })
            })
            .collect::<PyResult<_>>()?,
        reference: reference.clone(),
    };
    let outputs = output_prefix
        .as_deref()
        .map(|prefix| Outputs::new(prefix, &request))
        .transpose()
        .map_err(|e| py_error(&e))?;
    if let (true, Some(outputs)) = (hs_per_base, &outputs) {
        for (opts, path) in request.hs_metrics.iter_mut().zip(&outputs.hs_metrics) {
            opts.per_base_coverage = Some(collect::per_base_coverage_path(path));
        }
    }
    let threads = threads.unwrap_or_else(pass::default_threads);
    let (results, request) = py
        .detach(move || {
            fresh_thread::run(move || {
                let results = collect::run_over_bam(&path, &request, threads)?;
                if let Some(outputs) = &outputs {
                    collect::write_files(&request, &results, &path, outputs)?;
                }
                Ok::<_, bammetrics_core::Error>((results, request))
            })
        })?
        .map_err(|e| py_error(&e))?;
    if let Some((tool, e)) = results.errors().first() {
        return Err(input_error(format!("{tool}: {e}")));
    }
    let dict = PyDict::new(py);
    if let Some(Ok(row)) = results.quality_yield {
        dict.set_item("quality_yield", QualityYieldMetrics::from(row))?;
    }
    if let Some(Ok(report)) = results.alignment_summary {
        let rows: Vec<AlignmentSummaryMetrics> = report.rows.into_iter().map(Into::into).collect();
        dict.set_item("alignment_summary", rows)?;
    }
    if let Some(Ok(rows)) = results.insert_size {
        let rows: Vec<InsertSizeMetrics> = rows.into_iter().map(Into::into).collect();
        dict.set_item("insert_size", rows)?;
    }
    if !request.hs_metrics.is_empty() {
        let reports: Vec<HsMetrics> = results
            .hs_metrics
            .into_iter()
            .filter_map(Result::ok)
            .map(Into::into)
            .collect();
        dict.set_item("hs_metrics", reports)?;
    }
    Ok(dict)
}

/// A metrics value as a Python object: int, float, str, bool or None.
fn value_object(py: Python<'_>, value: &Value) -> PyResult<Py<PyAny>> {
    Ok(match value {
        Value::Int(v) => v.into_pyobject(py)?.into_any().unbind(),
        Value::Float(v) => v.into_pyobject(py)?.into_any().unbind(),
        Value::Str(v) => v.into_pyobject(py)?.into_any().unbind(),
        Value::Bool(v) => v.into_pyobject(py)?.to_owned().into_any().unbind(),
        Value::Null => py.None(),
    })
}

/// The generic converter: every registered tool's rows as a list of dicts
/// keyed by Picard's column names, in column order. A tool whose file has no
/// metrics class (`QualityScoreDistribution`, `MeanQualityByCycle`) returns
/// its histogram table instead, one dict per key.
fn rows_as_dicts<'py>(py: Python<'py>, output: &MetricsOutput) -> PyResult<Bound<'py, PyList>> {
    let output = output.materialized();
    if output.is_histogram_only() {
        let records: Vec<Vec<(String, Value)>> =
            output.histogram.iter().flat_map(|h| h.records()).collect();
        return table_as_dicts(
            py,
            records
                .iter()
                .map(|r| r.iter().map(|(column, value)| (column.as_str(), value))),
        );
    }
    table_as_dicts(py, output.records())
}

/// One keyword value as the Picard text the module always gave it: a
/// bool as `true` or `false`, anything else as Python's `str`; a list or
/// tuple as its items, each the same way.
fn picard_value(value: &Bound<'_, PyAny>) -> PyResult<KwValue> {
    let one = |item: &Bound<'_, PyAny>| -> PyResult<KwValue> {
        if item.is_instance_of::<pyo3::types::PyBool>() {
            return Ok(KwValue::Bool(item.extract()?));
        }
        Ok(KwValue::Text(item.str()?.to_string()))
    };
    if value.is_none() {
        return Ok(KwValue::Null);
    }
    if value.is_instance_of::<PyList>() || value.is_instance_of::<PyTuple>() {
        let items = value
            .try_iter()?
            .map(|item| one(&item?))
            .collect::<PyResult<_>>()?;
        return Ok(KwValue::List(items));
    }
    one(value)
}

/// Python keyword arguments as Picard `KEY=VALUE` arguments, through
/// [`bammetrics_cli::python::picard_argv`].
fn keyword_arguments(tool: &Tool, kwargs: Option<&Bound<'_, PyDict>>) -> PyResult<Vec<String>> {
    let mut options = Vec::new();
    for (key, value) in kwargs.into_iter().flat_map(|k| k.iter()) {
        options.push((key.extract::<String>()?, picard_value(&value)?));
    }
    Ok(bammetrics_cli::python::picard_argv(tool, &options))
}

/// Run a registered tool: the input path plus Picard options as keyword
/// arguments (`minimum_pct=0.1`, `metric_accumulation_level=["SAMPLE"]`).
/// Returns one dict per metrics row, empty when Picard would write no file.
/// With `output=` the Picard metrics file is written as well, and a tool
/// with further files (`CollectGcBiasMetrics` `summary_output=`) writes them
/// too. A tool with no `OUTPUT` file of its own (`CollectMultipleMetrics`)
/// returns one dict per file written: `file` and `rows`. The list is a
/// `Rows`, whose `exit_code` is `ToolOutput::status`, the code the command
/// line exits with (`CheckFingerprint` 1 or 2, `LiftOverHaplotypeMap` 101);
/// a status is not raised (docs/07 D460).
fn run_registered<'py>(
    py: Python<'py>,
    tool: &'static Tool,
    args: &Bound<'py, PyTuple>,
    kwargs: Option<&Bound<'py, PyDict>>,
) -> PyResult<Bound<'py, PyAny>> {
    let mut options: Vec<String> = Vec::new();
    if tool.takes_input() {
        // A list of paths is several INPUT options
        // (`accumulate_quality_yield_metrics([a, b])`).
        let first = args.get_item(0)?;
        // Each item goes through `str()`, so a list of `pathlib.Path` works too.
        let inputs: Vec<String> =
            if first.is_instance_of::<PyList>() || first.is_instance_of::<PyTuple>() {
                first
                    .try_iter()?
                    .map(|item| Ok(item?.str()?.to_string()))
                    .collect::<PyResult<_>>()?
            } else {
                vec![first.str()?.to_string()]
            };
        options.extend(inputs.iter().map(|i| format!("INPUT={i}")));
    } else {
        // A tool without INPUT (`genotype_concordance(truth_vcf, call_vcf)`)
        // takes its required value options by position, in the stub's order.
        let positional = tool.positional_options();
        for (value, name) in args.iter().zip(&positional) {
            options.push(format!("{name}={}", value.str()?));
        }
        if args.len() > positional.len() {
            return Err(usage_error(format!(
                "{}: too many positional arguments",
                tool.name
            )));
        }
    }
    options.extend(keyword_arguments(tool, kwargs)?);
    // A tool's own notes stay off standard error, as `Invocation::notes` do.
    let output = py
        .detach(move || {
            fresh_thread::run(move || {
                let mut invocation = tool.parse(&options)?;
                invocation.quiet = true;
                let output = (tool.run)(&invocation)?;
                if invocation.output.is_some() || !output.extra.is_empty() {
                    registry::write_files(&invocation, &output)?;
                }
                Ok::<_, bammetrics_core::Error>(output)
            })
        })?
        .map_err(|e| py_error(&e))?;
    let rows = match &output.main {
        Some(main) => rows_as_dicts(py, main)?,
        None => {
            let files = PyList::empty(py);
            for (path, file) in &output.extra {
                let dict = PyDict::new(py);
                dict.set_item("file", path.to_string_lossy())?;
                dict.set_item("rows", rows_as_dicts(py, file)?)?;
                files.append(dict)?;
            }
            files
        }
    };
    verbs::rows_class(py).call1((rows, output.status))
}

/// Add one function per registered tool, named after its Picard class in
/// snake case.
fn add_registered_tools(m: &Bound<'_, PyModule>) -> PyResult<()> {
    for &tool in registry::TOOLS {
        let function = PyCFunction::new_closure(
            m.py(),
            None,
            None,
            move |args: &Bound<'_, PyTuple>, kwargs: Option<&Bound<'_, PyDict>>| {
                run_registered(args.py(), tool, args, kwargs).map(Bound::unbind)
            },
        )?;
        m.add(registry::snake_case(tool.name).as_str(), function)?;
    }
    Ok(())
}

/// A table of the parsed file (a class block or the histogram) as a list of
/// dicts keyed by its column names.
fn table_as_dicts<'c, 'v, 'py>(
    py: Python<'py>,
    records: impl Iterator<Item = impl Iterator<Item = (&'c str, &'v Value)>>,
) -> PyResult<Bound<'py, PyList>> {
    let list = PyList::empty(py);
    for record in records {
        let dict = PyDict::new(py);
        for (column, value) in record {
            dict.set_item(column, value_object(py, value)?)?;
        }
        list.append(dict)?;
    }
    Ok(list)
}

/// Read a Picard metrics file, written by Picard or bammetrics. Returns
/// {"headers": [str], "classes": [{"class", "columns", "rows"}],
/// "histogram": {"key_class", "columns", "rows"} or None}; every row is a
/// dict keyed by column, with cells typed from their text (int, float, str
/// or None; `?` is nan).
#[pyfunction]
fn read_metrics<'py>(py: Python<'py>, path: PathBuf) -> PyResult<Bound<'py, PyDict>> {
    if starts_as_parquet(&path) {
        return Err(input_error(format!(
            "{} is a Parquet file; read_table reads it",
            path.display()
        )));
    }
    let doc = py
        .detach(move || fresh_thread::run(move || MetricsDoc::read(&path)))?
        .map_err(|e| py_error(&e))?;
    doc_dict(py, &doc)
}

/// True when the file at `path` starts with the Parquet magic `PAR1`.
fn starts_as_parquet(path: &std::path::Path) -> bool {
    use std::io::Read as _;
    let mut head = Vec::with_capacity(4);
    std::fs::File::open(path)
        .and_then(|file| file.take(4).read_to_end(&mut head))
        .is_ok_and(|_| bammetrics_formats::parquet::is_parquet(&head))
}

/// A parsed metrics file in the form [`read_metrics`] returns.
fn doc_dict<'py>(py: Python<'py>, doc: &MetricsDoc) -> PyResult<Bound<'py, PyDict>> {
    let result = PyDict::new(py);
    result.set_item("headers", &doc.headers)?;
    let classes = PyList::empty(py);
    for block in &doc.classes {
        let dict = PyDict::new(py);
        dict.set_item("class", &block.class)?;
        dict.set_item("columns", &block.columns)?;
        dict.set_item("rows", table_as_dicts(py, block.records())?)?;
        classes.append(dict)?;
    }
    result.set_item("classes", classes)?;
    match &doc.histogram {
        Some(histogram) => {
            let dict = PyDict::new(py);
            dict.set_item("key_class", &histogram.key_class)?;
            dict.set_item("columns", &histogram.columns)?;
            dict.set_item("rows", table_as_dicts(py, histogram.records())?)?;
            result.set_item("histogram", dict)?;
        }
        None => result.set_item("histogram", py.None())?,
    }
    Ok(result)
}

/// One table of a document as the Python `Table`: a list per column and
/// the dtype map. A column name the table repeats (Picard repeats the
/// histogram columns of `CollectHsMetrics` once per unit) gets `.1`, `.2`
/// after it (`Table::keys`, the members of a JSON row), so no column is
/// lost in the dict.
fn table_object<'py>(
    py: Python<'py>,
    doc: &bammetrics_formats::Document,
    table: &bammetrics_formats::Table,
    histogram: Option<Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyAny>> {
    let columns = PyDict::new(py);
    let dtypes = PyDict::new(py);
    for (j, (key, (_, ty))) in table.keys().iter().zip(&table.columns).enumerate() {
        let cells = PyList::empty(py);
        for row in &table.rows {
            cells.append(value_object(py, &row[j])?)?;
        }
        columns.set_item(key, cells)?;
        dtypes.set_item(key, ty.name())?;
    }
    let ipc = pyo3::types::PyBytes::new(py, &bammetrics_formats::arrow_ipc::write(table));
    verbs::table_class(py).call1((
        &table.class,
        columns,
        dtypes,
        histogram,
        &doc.headers,
        &doc.tool,
        &doc.sample,
        ipc,
    ))
}

/// Read one table of a metrics file with the glossary's column types. The
/// file is Picard text, the JSON `--format json` writes, or the main file
/// `--format parquet` writes (its histogram companion read from beside it,
/// in a build with the feature `parquet`, as the wheel is). `table` names
/// the table: "metrics" (the first class), "histogram", or a class name;
/// by default the metrics class, or the histogram of a file without one.
/// Returns a `Table`: `columns` ({name: list}), `dtypes` ({name: "int",
/// "float" or "string"}), `histogram` (the file's histogram as a `Table`,
/// or None), `headers`, `tool`, `sample`, and `to_pandas()` and
/// `to_polars()`, which import their library on the first call.
#[pyfunction]
#[pyo3(signature = (path, table = None))]
fn read_table<'py>(
    py: Python<'py>,
    path: PathBuf,
    table: Option<&str>,
) -> PyResult<Bound<'py, PyAny>> {
    let doc = py
        .detach({
            let path = path.clone();
            move || {
                fresh_thread::run(move || {
                    bammetrics_formats::read_path(&path).map_err(|e| match e {
                        bammetrics_formats::Error::Io(message) => message,
                        e => format!("{}: {e}", path.display()),
                    })
                })
            }
        })?
        .map_err(input_error)?;
    let picked = match table {
        Some(name) => doc
            .table(name)
            .ok_or_else(|| usage_error(format!("{} has no table {name:?}", path.display())))?,
        None => doc.main_table().ok_or_else(|| {
            input_error(format!(
                "{}: the file holds header lines and no table",
                path.display()
            ))
        })?,
    };
    let histogram = match &doc.histogram {
        Some(histogram) if !std::ptr::eq(histogram, picked) => {
            Some(table_object(py, &doc, histogram, None)?)
        }
        _ => None,
    };
    table_object(py, &doc, picked, histogram)
}

/// A preset error is a ValueError (the file or name is wrong); a metrics
/// file that cannot be read is an OSError, as elsewhere in the module.
fn verdict_error(e: &bammetrics_verdict::Error) -> PyErr {
    match e {
        bammetrics_verdict::Error::Metrics(inner) => py_error(inner),
        bammetrics_verdict::Error::Input { .. } => input_error(e.to_string()),
        _ => usage_error(e.to_string()),
    }
}

/// Evaluate a preset (a shipped name from `presets()`, or the path of a
/// preset file) over one sample's metrics files. Returns the verdict as
/// the dict form of `verdict.json` (schema bammetrics.verdict/1): the text
/// the Rust crate writes, loaded with the json module, so the two never
/// differ. `sample` names the sample; without it the first SAMPLE cell in
/// the files is used, else the first file's stem.
#[pyfunction]
#[pyo3(signature = (preset, paths, sample = None))]
fn evaluate<'py>(
    py: Python<'py>,
    preset: PathBuf,
    paths: Vec<PathBuf>,
    sample: Option<String>,
) -> PyResult<Bound<'py, PyAny>> {
    let text = py
        .detach(move || {
            fresh_thread::run(move || {
                let preset = Preset::resolve(&preset.to_string_lossy())?;
                let paths: Vec<&std::path::Path> = paths.iter().map(PathBuf::as_path).collect();
                evaluate_files(&preset, &paths, sample.as_deref()).map(|v| v.to_json())
            })
        })?
        .map_err(|e| verdict_error(&e))?;
    py.import("json")?.call_method1("loads", (text,))
}

#[pymodule]
fn bammetrics(m: &Bound<'_, PyModule>) -> PyResult<()> {
    verbs::add_types(m)?;
    add_registered_tools(m)?;
    m.add_function(wrap_pyfunction!(verbs::py_tools, m)?)?;
    m.add_function(wrap_pyfunction!(read_metrics, m)?)?;
    m.add_function(wrap_pyfunction!(read_table, m)?)?;
    m.add_function(wrap_pyfunction!(verbs::py_presets, m)?)?;
    m.add_function(wrap_pyfunction!(evaluate, m)?)?;
    m.add_function(wrap_pyfunction!(verbs::py_qc, m)?)?;
    m.add_function(wrap_pyfunction!(verbs::py_check, m)?)?;
    m.add_function(wrap_pyfunction!(verbs::py_report, m)?)?;
    m.add_function(wrap_pyfunction!(chain::py_chain, m)?)?;
    m.add_function(wrap_pyfunction!(chain::py_step, m)?)?;
    m.add_function(wrap_pyfunction!(chain::py_recipe, m)?)?;
    m.add_function(wrap_pyfunction!(doctor::py_doctor, m)?)?;
    m.add_class::<doctor::Doctor>()?;
    m.add_class::<doctor::DoctorCheck>()?;
    m.add_class::<chain::Step>()?;
    m.add_class::<chain::Stage>()?;
    m.add_class::<verbs::Run>()?;
    m.add_class::<verbs::Verdict>()?;
    m.add_class::<verbs::Check>()?;
    m.add_class::<InsertSizeMetrics>()?;
    m.add_function(wrap_pyfunction!(py_insert_size, m)?)?;
    m.add_class::<AlignmentSummaryMetrics>()?;
    m.add_function(wrap_pyfunction!(py_alignment_summary, m)?)?;
    m.add_class::<QualityYieldMetrics>()?;
    m.add_function(wrap_pyfunction!(py_quality_yield, m)?)?;
    m.add_class::<HsMetrics>()?;
    m.add_function(wrap_pyfunction!(py_hs_metrics, m)?)?;
    m.add_function(wrap_pyfunction!(py_collect, m)?)?;
    // Every public name, so maturin's `from .bammetrics import *` package
    // shim exports exactly these.
    let mut public: Vec<String> = m
        .dict()
        .keys()
        .iter()
        .map(|k| k.extract::<String>())
        .collect::<PyResult<_>>()?;
    public.retain(|name| !name.starts_with('_'));
    public.sort();
    m.add("__all__", public)?;
    Ok(())
}
