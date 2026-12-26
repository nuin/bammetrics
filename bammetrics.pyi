"""Type stubs for the bammetrics Python module (Picard-concordant BAM QC metrics)."""
from os import PathLike
from typing import Any, Generic, Literal, Sequence, TypeVar, TypedDict, overload

_Path = str | PathLike[str]
_Paths = _Path | Sequence[_Path]

_MetricsClass = TypedDict("_MetricsClass", {"class": str, "columns": list[str], "rows": list[dict[str, Any]]})
_MetricsHistogram = TypedDict("_MetricsHistogram", {"key_class": str, "columns": list[str], "rows": list[dict[str, Any]]})
_MetricsDoc = TypedDict("_MetricsDoc", {"headers": list[str], "classes": list[_MetricsClass], "histogram": _MetricsHistogram | None})

class _VerdictPreset(TypedDict):
    name: str
    version: int
    hash: str
    source: str
    note: str

class _VerdictCounts(TypedDict):
    pass_: int
    warn: int
    fail: int
    not_measured: int

class _VerdictFile(TypedDict):
    path: str
    classes: list[str]

class _VerdictCheck(TypedDict):
    rule: str
    label: str
    metric: str
    level: str
    select: str | None
    unit: str | None
    value: float | None
    warn: str | None
    fail: str | None
    status: str
    reason: str | None
    plot: str | None

class _VerdictDict(TypedDict):
    """verdict.json (schema bammetrics.verdict/1) as dicts; see docs/verdict.md.

    status is "pass", "warn", "fail" or "incomplete"; a check's status is
    "pass", "warn", "fail" or "not_measured". counts has the key "pass"
    (spelled pass_ above because pass is a Python keyword)."""
    schema: str
    tool_version: str
    sample: str
    preset: _VerdictPreset
    status: str
    counts: _VerdictCounts
    files: list[_VerdictFile]
    checks: list[_VerdictCheck]

class _BamIndexRow(TypedDict):
    """One row of bam_index_stats() and of build_bam_index(): a reference of the BAM
    header with its length and the aligned and unaligned record counts of the index,
    then a last row whose reference is "*" and whose unaligned count is Picard's
    NoCoordinateCount."""
    reference: str
    length: int
    aligned: int
    unaligned: int

class BammetricsError(Exception):
    """Base of UsageError, InputError and VerdictError."""

class UsageError(BammetricsError, ValueError):
    """The arguments cannot be acted on and nothing ran (the command's exit 2)."""

class InputError(BammetricsError, OSError):
    """An input could not be read, or a collector failed (the command's exit 1).
    After a failed collector, .run holds the run with the other files; it is
    None otherwise."""
    run: Run[Any] | None

class VerdictError(BammetricsError):
    """A verdict reached fail_on (the command's exit 10)."""
    verdicts: list[Verdict]
    run: Run[Verdict] | None
    code: int
    def __init__(self, message: str, verdicts: list[Verdict], run: Run[Verdict] | None = None) -> None: ...

_R = TypeVar("_R")

class Rows(list[_R]):
    """What a function of a registered tool returns: its rows, or one {file, rows}
    entry per file written. .exit_code is the code the command line exits with once
    the files are written: 0, or the tool's own status (CheckFingerprint 1 or 2,
    LiftOverHaplotypeMap 101). A status is not raised."""
    exit_code: int
    def __init__(self, rows: Sequence[_R] = ..., exit_code: int = 0) -> None: ...

class Tool(str):
    """One row of `bammetrics tools`; the string is the Picard class name."""
    picard_class: str
    verb: str
    summary: str
    def __new__(cls, picard_class: str, verb: str, summary: str) -> Tool: ...

class PresetInfo(str):
    """One row of `bammetrics presets`; the string is the preset name."""
    name: str
    version: int
    hash: str
    rules: int
    note: str
    def __new__(cls, name: str, version: int, hash: str, rules: int, note: str) -> PresetInfo: ...

class Table:
    """One table of a metrics file, column by column, as read_table returns it.

    name is the metrics class (for a histogram, the Java class of its key).
    columns maps each column to its values in row order; dtypes maps it to the
    glossary's type for that column. An empty cell is None and "?" is nan.
    histogram is the file's ## HISTOGRAM section as a Table, or None."""
    name: str
    columns: dict[str, list[Any]]
    dtypes: dict[str, Literal["int", "float", "string"]]
    histogram: Table | None
    headers: list[str]
    tool: str | None
    sample: str | None
    def __init__(
        self,
        name: str,
        columns: dict[str, list[Any]],
        dtypes: dict[str, Literal["int", "float", "string"]],
        histogram: Table | None = None,
        headers: Sequence[str] = (),
        tool: str | None = None,
        sample: str | None = None,
        arrow_ipc: bytes | None = None,
    ) -> None: ...
    def __len__(self) -> int: ...
    def rows(self) -> list[dict[str, Any]]:
        """The rows as dicts keyed by column."""
    def to_arrow_ipc(self) -> bytes:
        """Apache Arrow IPC stream bytes (V5) matching the glossary dtypes."""
    def to_pandas(self) -> Any:
        """A pandas DataFrame with Int64, float64 and string columns; pandas is
        imported on the first call."""
    def to_polars(self) -> Any:
        """A polars DataFrame with Int64, Float64 and String columns; polars is
        imported on the first call."""

class Check:
    """One check of a verdict. status is "pass", "warn", "fail" or "not_measured";
    text is the cell's text for a rule with an "is TEXT" bound (value is then None);
    limit is the fail bound of a fail, else the warn bound (or the fail bound
    when the rule has none); why is the reason in plain words, None for a pass."""
    rule: str
    status: str
    value: float | None
    text: str | None
    limit: str | None
    why: str | None
    label: str
    metric: str
    level: str
    unit: str | None
    warn: str | None
    fail: str | None

class Verdict:
    """A sample's verdict, as PREFIX.verdict.json holds it."""
    sample: str
    status: Literal["pass", "warn", "fail", "incomplete"]
    checks: list[Check]
    counts: dict[str, int]
    preset: dict[str, Any]
    def to_json(self) -> str: ...
    def to_dict(self) -> _VerdictDict: ...
    def exit_code(self, fail_on: Literal["warn", "fail"] = "fail") -> int:
        """The exit code bammetrics check gives this verdict: 0, 10 or 11."""

class Step:
    """One step of chain(), as step() returns it: checked when it is made, so an
    unknown verb or keyword raises UsageError here.

    verb is the verb as the command spells it (insert-size, write); role is
    "transform", "tap", "write", "split", "materialize" or "qc"; options holds the
    keywords given, without those that were None; args is what they spell for the
    command (["--minimum-pct=0.1"]). Two steps with the same verb and args are equal."""
    verb: str
    role: Literal["transform", "tap", "write", "split", "materialize", "qc"]
    options: dict[str, Any]
    args: list[str]
    def __init__(self, verb: _StepVerb | str, /, **options: Any) -> None: ...
    def __eq__(self, other: object) -> bool: ...
    def __hash__(self) -> int: ...

class Stage:
    """One step of a chain after the run, in Run.stages.

    status is "ok", "failed", "stopped" (another step of its segment failed while it
    ran), "not_run" (a step in front of it failed) or "skipped" (resume=True found it
    done in PREFIX.manifest.json, its files kept); error says why for a status that is
    not "ok". reads is the stream the step read ("in", or the name a transform in
    front left); leaves is the stream a transform leaves ("marked"), None otherwise.
    records_in, records_out and changed are a transform's record counts, None for a
    tap and for write."""
    number: int
    verb: str
    role: Literal["transform", "tap", "write", "split", "materialize", "qc"]
    status: Literal["ok", "failed", "stopped", "not_run", "skipped"]
    error: str | None
    reads: str
    leaves: str | None
    segment: int
    files: list[str]
    records_in: int | None
    records_out: int | None
    changed: int | None

_V = TypeVar("_V", Verdict, None)

class Run(Generic[_V]):
    """A qc run (Run[Verdict]), or a collect(metrics=[...]) or chain run (Run[None]:
    verdict and manifest None).

    files lists every file written or kept, the manifest last. metrics maps the
    verb of each tool (insert-size, hs-metrics.BAIT_SET for one of several hs
    runs, gc-bias.summary for a further file; in a chain in.insert-size for a tap
    in front of a transform) to the parsed file, as read_metrics returns it.
    stages holds one Stage per step of a chain run, in step order, and is empty
    otherwise. In a notebook a qc run shows the report body."""
    sample: str
    prefix: str
    files: list[str]
    manifest: str | None
    exit_code: int
    errors: dict[str, str]
    metrics: dict[str, _MetricsDoc]
    verdict: _V
    stages: list[Stage]
    def _repr_html_(self) -> str | None: ...

class DoctorCheck:
    """One check of doctor(): name as the command prints it, status "pass", "warn",
    "fail" or "skip", value what was found, reason why that status."""
    name: str
    status: Literal["pass", "warn", "fail", "skip"]
    value: str
    reason: str

class Doctor:
    """What doctor() found in one file. kind is "BAM", "CRAM 3.1", "SAM" and so on
    (empty when the file is none); status is the worst status of any check;
    exit_code is the command's under fail_on (0 or 10). doctor["eof"] is the check
    of that name; to_json() is the text of --format json."""
    path: str
    kind: str
    status: Literal["pass", "warn", "fail"]
    exit_code: int
    checks: list[DoctorCheck]
    def __getitem__(self, name: str) -> DoctorCheck: ...
    def to_json(self) -> str: ...

class InsertSizeMetrics:
    """One CollectInsertSizeMetrics row; fields are Picard's columns in lower case."""
    pair_orientation: str
    read_pairs: int
    min_insert_size: int
    max_insert_size: int
    median_insert_size: float
    mode_insert_size: int
    median_absolute_deviation: float
    mean_insert_size: float
    standard_deviation: float
    width_of_10_percent: int
    width_of_20_percent: int
    width_of_30_percent: int
    width_of_40_percent: int
    width_of_50_percent: int
    width_of_60_percent: int
    width_of_70_percent: int
    width_of_80_percent: int
    width_of_90_percent: int
    width_of_95_percent: int
    width_of_99_percent: int
    sample: str | None
    library: str | None
    read_group: str | None
    def to_dict(self) -> dict[str, Any]: ...
    def __repr__(self) -> str: ...

class AlignmentSummaryMetrics:
    """One CollectAlignmentSummaryMetrics row (a CATEGORY); fields are Picard's columns in lower case."""
    category: str
    total_reads: int
    pf_reads: int
    pct_pf_reads: float
    pf_noise_reads: int
    pf_reads_aligned: int
    pct_pf_reads_aligned: float
    pf_aligned_bases: int
    pf_hq_aligned_reads: int
    pf_hq_aligned_bases: int
    pf_hq_aligned_q20_bases: int
    pf_hq_median_mismatches: float
    pf_mismatch_rate: float
    pf_hq_error_rate: float
    pf_indel_rate: float
    mean_read_length: float
    sd_read_length: float
    median_read_length: float
    mad_read_length: float
    min_read_length: float
    max_read_length: float
    mean_aligned_read_length: float
    reads_aligned_in_pairs: int
    pct_reads_aligned_in_pairs: float
    pf_reads_improper_pairs: int
    pct_pf_reads_improper_pairs: float
    bad_cycles: int
    strand_balance: float
    pct_chimeras: float
    pct_adapter: float
    pct_softclip: float
    pct_hardclip: float
    avg_pos_3prime_softclip_length: float
    def to_dict(self) -> dict[str, Any]: ...
    def __repr__(self) -> str: ...

class QualityYieldMetrics:
    """The CollectQualityYieldMetrics row; fields are Picard's columns in lower case."""
    total_reads: int
    pf_reads: int
    read_length: int
    total_bases: int
    pf_bases: int
    q20_bases: int
    pf_q20_bases: int
    q30_bases: int
    pf_q30_bases: int
    q20_equivalent_yield: int
    pf_q20_equivalent_yield: int
    def to_dict(self) -> dict[str, Any]: ...
    def __repr__(self) -> str: ...

class HsMetrics:
    """The CollectHsMetrics row; fields are Picard's columns in lower case. hs_library_size and the read-group columns are None when Picard leaves them empty."""
    bait_set: str
    bait_territory: int
    bait_design_efficiency: float
    on_bait_bases: int
    near_bait_bases: int
    off_bait_bases: int
    pct_selected_bases: float
    pct_off_bait: float
    on_bait_vs_selected: float
    mean_bait_coverage: float
    pct_usable_bases_on_bait: float
    pct_usable_bases_on_target: float
    fold_enrichment: float
    hs_library_size: int | None
    hs_penalty_10x: float
    hs_penalty_20x: float
    hs_penalty_30x: float
    hs_penalty_40x: float
    hs_penalty_50x: float
    hs_penalty_100x: float
    target_territory: int
    genome_size: int
    total_reads: int
    pf_reads: int
    pf_bases: int
    pf_unique_reads: int
    pf_uq_reads_aligned: int
    pf_bases_aligned: int
    pf_uq_bases_aligned: int
    on_target_bases: int
    pct_pf_reads: float
    pct_pf_uq_reads: float
    pct_pf_uq_reads_aligned: float
    mean_target_coverage: float
    median_target_coverage: float
    max_target_coverage: int
    min_target_coverage: int
    zero_cvg_targets_pct: float
    pct_exc_dupe: float
    pct_exc_adapter: float
    pct_exc_mapq: float
    pct_exc_baseq: float
    pct_exc_overlap: float
    pct_exc_off_target: float
    fold_80_base_penalty: float
    pct_target_bases_1x: float
    pct_target_bases_2x: float
    pct_target_bases_10x: float
    pct_target_bases_20x: float
    pct_target_bases_30x: float
    pct_target_bases_40x: float
    pct_target_bases_50x: float
    pct_target_bases_100x: float
    pct_target_bases_250x: float
    pct_target_bases_500x: float
    pct_target_bases_1000x: float
    pct_target_bases_2500x: float
    pct_target_bases_5000x: float
    pct_target_bases_10000x: float
    pct_target_bases_25000x: float
    pct_target_bases_50000x: float
    pct_target_bases_100000x: float
    at_dropout: float
    gc_dropout: float
    het_snp_sensitivity: float
    het_snp_q: float
    sample: str | None
    library: str | None
    read_group: str | None
    high_quality_coverage: dict[int, float]
    unfiltered_base_quality: dict[int, float]
    def to_dict(self) -> dict[str, Any]: ...
    def __repr__(self) -> str: ...

def insert_size(
    path: _Path,
    minimum_pct: float = 0.05,
    deviations: float = 10.0,
    histogram_width: int | None = None,
    min_histogram_width: int | None = None,
    include_duplicates: bool = False,
    metric_accumulation_level: Sequence[str] | None = None,
    reference: _Path | None = None,
) -> list[InsertSizeMetrics]:
    """CollectInsertSizeMetrics: one row per pair orientation and accumulation unit.

    metric_accumulation_level adds ALL_READS, SAMPLE, LIBRARY or READ_GROUP to the
    default ALL_READS; "null" clears the list, as in Picard."""

def tools() -> list[Tool]:
    """The tool verbs as `bammetrics tools` lists them: each a str equal to its
    Picard class, with verb and summary."""

def read_metrics(path: _Path) -> _MetricsDoc:
    """Read a Picard metrics file written by Picard or bammetrics.

    headers are the StringHeader texts; classes has one entry per
    ## METRICS CLASS block with its rows as dicts keyed by column; histogram
    is the ## HISTOGRAM section (key_class, columns, rows) or None. Cells are
    typed from their text: int, float, str or None for an empty field; "?"
    is nan."""

def read_table(path: _Path, table: str | None = None) -> Table:
    """Read one table of a metrics file with the glossary's column types.

    The file is Picard text, the JSON --format json writes (schema
    bammetrics.metrics/1) or the main file --format parquet writes, its
    histogram companion read from beside it. table is "metrics" (the first class), "histogram" or
    a class name; by default the metrics class, or the histogram of a file
    without one. MEDIAN_INSERT_SIZE prints 310 and is a float here, where
    read_metrics types each cell from its text."""

def presets() -> list[PresetInfo]:
    """The shipped verdict presets as `bammetrics presets` lists them (generic,
    clinical-panel, wgs, rna-seq): each a str equal to its name, with version,
    hash, rules (the rule count) and note."""

def evaluate(preset: str | PathLike[str], paths: Sequence[_Path], sample: str | None = None) -> _VerdictDict:
    """Evaluate a preset over one sample's metrics files and return the verdict.

    preset is a shipped name from presets() or the path of a preset file
    (docs/verdict.md). paths are Picard metrics files written by bammetrics
    or Picard. A bad preset raises ValueError; an unreadable file OSError."""

# BEGIN registry tools: generated from crates/core/src/registry.rs (UPDATE_PYI=1 cargo test -p bammetrics-core python_stubs)
# Each returns its rows as dicts keyed by Picard's column names in a Rows, whose .exit_code is the command's exit code; output= also writes the files.

def collect_insert_size_metrics(
    input: _Path,
    *,
    deviations: float | None = None,
    histogram_width: int | None = None,
    min_histogram_width: int | None = None,
    minimum_pct: float | None = None,
    include_duplicates: bool | None = None,
    metric_accumulation_level: str | Sequence[str] | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
    assume_sorted: bool | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CollectInsertSizeMetrics: one row per pair orientation and accumulation unit, keyed
    by Picard's column names; the metrics file adds the insert size histogram."""

def collect_alignment_summary_metrics(
    input: _Path,
    *,
    reference_sequence: _Path | None = None,
    max_insert_size: int | None = None,
    expected_pair_orientations: str | Sequence[str] | None = None,
    adapter_sequence: str | Sequence[str] | None = None,
    metric_accumulation_level: str | Sequence[str] | None = None,
    is_bisulfite_sequenced: bool | None = None,
    collect_alignment_information: bool | None = None,
    stop_after: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
    assume_sorted: bool | None = None,
) -> Rows[dict[str, Any]]:
    """CollectAlignmentSummaryMetrics: one row per CATEGORY of each accumulation unit,
    keyed by Picard's column names; the metrics file adds the read length histograms."""

def collect_quality_yield_metrics(
    input: _Path,
    *,
    use_original_qualities: bool | None = None,
    include_secondary_alignments: bool | None = None,
    include_supplemental_alignments: bool | None = None,
    flow_mode: bool | None = None,
    stop_after: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
    assume_sorted: bool | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CollectQualityYieldMetrics: one row of read, base and Q20/Q30 totals."""

def quality_score_distribution(
    input: _Path,
    *,
    aligned_reads_only: bool | None = None,
    pf_reads_only: bool | None = None,
    include_no_calls: bool | None = None,
    stop_after: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
    assume_sorted: bool | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """QualityScoreDistribution: the histogram, one row per quality: QUALITY, COUNT_OF_Q
    and COUNT_OF_OQ (only when a counted base has OQ)."""

def mean_quality_by_cycle(
    input: _Path,
    *,
    aligned_reads_only: bool | None = None,
    pf_reads_only: bool | None = None,
    stop_after: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
    assume_sorted: bool | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """MeanQualityByCycle: the histogram, one row per cycle: CYCLE, MEAN_QUALITY and
    MEAN_ORIGINAL_QUALITY (only when a record has OQ; 0 at a cycle without an OQ mean)."""

def collect_base_distribution_by_cycle(
    input: _Path,
    *,
    aligned_reads_only: bool | None = None,
    pf_reads_only: bool | None = None,
    stop_after: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
    assume_sorted: bool | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CollectBaseDistributionByCycle: one row per read end and cycle (READ_END, CYCLE,
    PCT_A, PCT_C, PCT_G, PCT_T, PCT_N on a 0 to 100 scale)."""

def collect_duplicate_metrics(
    input: _Path,
    *,
    output: _Path | None = None,
    stop_after: int | None = None,
    validation_stringency: str | None = None,
    assume_sorted: bool | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CollectDuplicateMetrics: one row per library, from the duplicate flags already in
    the file; the metrics file goes to METRICS_FILE."""

def accumulate_quality_yield_metrics(
    input: _Paths,
    *,
    output: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """AccumulateQualityYieldMetrics: QualityYieldMetrics files (a list of paths) merged
    into one row."""

def collect_gc_bias_metrics(
    input: _Path,
    *,
    summary_output: _Path,
    reference_sequence: _Path,
    scan_window_size: int | None = None,
    minimum_genome_fraction: float | None = None,
    is_bisulfite_sequenced: bool | None = None,
    metric_accumulation_level: str | Sequence[str] | None = None,
    also_ignore_duplicates: bool | None = None,
    stop_after: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
    assume_sorted: bool | None = None,
) -> Rows[dict[str, Any]]:
    """CollectGcBiasMetrics: the detail rows (Picard's OUTPUT file), one row per GC bin,
    accumulation unit and READS_USED value; SUMMARY_OUTPUT gets the GcBiasSummaryMetrics
    file."""

def collect_multiple_metrics(
    input: _Path,
    *,
    output: _Path,
    reference_sequence: _Path | None = None,
    stop_after: int | None = None,
    metric_accumulation_level: str | Sequence[str] | None = None,
    file_extension: str | None = None,
    program: str | Sequence[str] | None = None,
    extra_argument: str | Sequence[str] | None = None,
    intervals: _Path | None = None,
    db_snp: _Path | None = None,
    include_unpaired: bool | None = None,
    validation_stringency: str | None = None,
    assume_sorted: bool | None = None,
) -> Rows[dict[str, Any]]:
    """CollectMultipleMetrics: every PROGRAM on one read of the BAM, each written to OUTPUT
    plus its Picard extension (plus FILE_EXTENSION); Python returns one row per file:
    file and rows."""

def estimate_library_complexity(
    input: _Paths,
    *,
    min_identical_bases: int | None = None,
    max_diff_rate: float | None = None,
    min_mean_quality: int | None = None,
    max_group_ratio: int | None = None,
    barcode_tag: str | None = None,
    read_one_barcode_tag: str | None = None,
    read_two_barcode_tag: str | None = None,
    max_read_length: int | None = None,
    min_group_count: int | None = None,
    read_name_regex: str | None = None,
    optical_duplicate_pixel_distance: int | None = None,
    max_optical_duplicate_set_size: int | None = None,
    tmp_dir: _Path | Sequence[_Path] | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """EstimateLibraryComplexity: one row per library (DuplicationMetrics columns) from
    read sequences alone; the input may be unaligned, or several files. The metrics file
    adds the duplication_group_count histogram."""

def collect_wgs_metrics(
    input: _Path,
    *,
    reference_sequence: _Path,
    minimum_mapping_quality: int | None = None,
    minimum_base_quality: int | None = None,
    coverage_cap: int | None = None,
    locus_accumulation_cap: int | None = None,
    stop_after: int | None = None,
    include_bq_histogram: bool | None = None,
    count_unpaired: bool | None = None,
    sample_size: int | None = None,
    intervals: _Path | None = None,
    use_fast_algorithm: bool | None = None,
    read_length: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """CollectWgsMetrics: one row of the 32 WgsMetrics columns; the metrics file adds the
    coverage histogram."""

def collect_raw_wgs_metrics(
    input: _Path,
    *,
    reference_sequence: _Path,
    minimum_mapping_quality: int | None = None,
    minimum_base_quality: int | None = None,
    coverage_cap: int | None = None,
    locus_accumulation_cap: int | None = None,
    stop_after: int | None = None,
    include_bq_histogram: bool | None = None,
    count_unpaired: bool | None = None,
    sample_size: int | None = None,
    intervals: _Path | None = None,
    use_fast_algorithm: bool | None = None,
    read_length: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """CollectRawWgsMetrics: CollectWgsMetrics with MINIMUM_MAPPING_QUALITY 0,
    MINIMUM_BASE_QUALITY 3, COVERAGE_CAP 100000 and LOCUS_ACCUMULATION_CAP 200000 as
    defaults, and the RawWgsMetrics class name."""

def collect_wgs_metrics_with_non_zero_coverage(
    input: _Path,
    *,
    reference_sequence: _Path,
    minimum_mapping_quality: int | None = None,
    minimum_base_quality: int | None = None,
    coverage_cap: int | None = None,
    locus_accumulation_cap: int | None = None,
    stop_after: int | None = None,
    include_bq_histogram: bool | None = None,
    count_unpaired: bool | None = None,
    sample_size: int | None = None,
    intervals: _Path | None = None,
    use_fast_algorithm: bool | None = None,
    read_length: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """CollectWgsMetricsWithNonZeroCoverage: two rows, CATEGORY WHOLE_GENOME and
    NON_ZERO_REGIONS (the zero-depth loci left out), with the WgsMetrics columns."""

def bed_to_interval_list(
    input: _Path,
    *,
    sequence_dictionary: _Path,
    sort: bool | None = None,
    unique: bool | None = None,
    drop_missing_contigs: bool | None = None,
    keep_length_zero_intervals: bool | None = None,
    output: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """BedToIntervalList: one row per interval written (contig, start, end, strand, name);
    OUTPUT gets the interval list."""

def collect_hs_metrics(
    input: _Path,
    *,
    target_intervals: _Path | Sequence[_Path],
    reference_sequence: _Path | None = None,
    metric_accumulation_level: str | Sequence[str] | None = None,
    per_target_coverage: _Path | None = None,
    per_base_coverage: _Path | None = None,
    near_distance: int | None = None,
    minimum_mapping_quality: int | None = None,
    minimum_base_quality: int | None = None,
    clip_overlapping_reads: bool | None = None,
    include_indels: bool | None = None,
    coverage_cap: int | None = None,
    sample_size: int | None = None,
    theoretical_sensitivity_output: _Path | None = None,
    allele_fraction: float | Sequence[float] | None = None,
    bait_intervals: _Path | Sequence[_Path],
    bait_set_name: str | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """CollectHsMetrics: one row of the 69 HsMetrics columns per accumulation unit; the
    metrics file adds the coverage and base quality histograms."""

def collect_targeted_pcr_metrics(
    input: _Path,
    *,
    target_intervals: _Path | Sequence[_Path],
    reference_sequence: _Path | None = None,
    metric_accumulation_level: str | Sequence[str] | None = None,
    per_target_coverage: _Path | None = None,
    per_base_coverage: _Path | None = None,
    near_distance: int | None = None,
    minimum_mapping_quality: int | None = None,
    minimum_base_quality: int | None = None,
    clip_overlapping_reads: bool | None = None,
    include_indels: bool | None = None,
    coverage_cap: int | None = None,
    sample_size: int | None = None,
    theoretical_sensitivity_output: _Path | None = None,
    allele_fraction: float | Sequence[float] | None = None,
    amplicon_intervals: _Path,
    custom_amplicon_set_name: str | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """CollectTargetedPcrMetrics: one row of the 62 TargetedPcrMetrics columns per
    accumulation unit, from the CollectHsMetrics collector with MINIMUM_MAPPING_QUALITY
    1, MINIMUM_BASE_QUALITY 0 and CLIP_OVERLAPPING_READS false as defaults."""

def collect_rna_seq_metrics(
    input: _Path,
    *,
    ref_flat: _Path,
    ribosomal_intervals: _Path | None = None,
    strand_specificity: str,
    minimum_length: int | None = None,
    ignore_sequence: str | Sequence[str] | None = None,
    rrna_fragment_percentage: float | None = None,
    metric_accumulation_level: str | Sequence[str] | None = None,
    end_bias_bases: int | None = None,
    stop_after: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
    assume_sorted: bool | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CollectRnaSeqMetrics: one row of the 30 RnaSeqMetrics columns per accumulation unit;
    the metrics file adds the normalized_position histogram, one normalized_coverage
    column per unit."""

def collect_variant_calling_metrics(
    input: _Path,
    *,
    output: _Path,
    dbsnp: _Path,
    target_intervals: _Path | None = None,
    sequence_dictionary: _Path | None = None,
    gvcf_input: bool | None = None,
    thread_count: int | None = None,
) -> Rows[dict[str, Any]]:
    """CollectVariantCallingMetrics: the input is a VCF (plain or bgzip). OUTPUT is a
    prefix: PREFIX.variant_calling_summary_metrics and
    PREFIX.variant_calling_detail_metrics; Python returns one row per file: file and
    rows."""

def accumulate_variant_calling_metrics(
    input: _Paths,
    *,
    output: _Path,
) -> Rows[dict[str, Any]]:
    """AccumulateVariantCallingMetrics: the prefixes of CollectVariantCallingMetrics shards
    merged as Picard merges them; OUTPUT is the prefix of the two files. Python returns
    one row per file: file and rows."""

def genotype_concordance(
    truth_vcf: _Path,
    call_vcf: _Path,
    *,
    output: _Path,
    truth_sample: str | None = None,
    call_sample: str | None = None,
    intervals: _Path | Sequence[_Path] | None = None,
    intersect_intervals: bool | None = None,
    min_gq: int | None = None,
    min_dp: int | None = None,
    output_all_rows: bool | None = None,
    use_vcf_index: bool | None = None,
    missing_sites_hom_ref: bool | None = None,
    ignore_filter_status: bool | None = None,
) -> Rows[dict[str, Any]]:
    """GenotypeConcordance: the truth and call VCFs compared by position. OUTPUT is a
    prefix: PREFIX.genotype_concordance_summary_metrics, _detail_metrics and
    _contingency_metrics; Python returns one row per file: file and rows."""

def compare_metrics(
    input: _Paths,
    *,
    output: _Path | None = None,
    output_table: _Path | None = None,
    metrics_to_ignore: str | Sequence[str] | None = None,
    metrics_not_required: str | Sequence[str] | None = None,
    metric_allowable_relative_change: str | Sequence[str] | None = None,
    ignore_histogram_differences: bool | None = None,
    key: str | Sequence[str] | None = None,
    verbosity: str | None = None,
) -> Rows[dict[str, Any]]:
    """CompareMetrics: one row per difference Picard reports between two metrics files:
    KEY, METRIC, VALUE1 and VALUE2 for a value, DIFFERENCE (the line Picard logs) for
    every one; no row when the files are equal. The command line exits 1 when they are
    not."""

def create_sequence_dictionary(
    reference: _Path,
    *,
    genome_assembly: str | None = None,
    uri: str | None = None,
    species: str | None = None,
    truncate_names_at_whitespace: bool | None = None,
    num_sequences: int | None = None,
    alt_names: _Path | None = None,
    create_md5_file: bool | None = None,
    output: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CreateSequenceDictionary: one row per FASTA sequence (name, length, md5, assembly,
    uri, species, alternate_names); OUTPUT gets the .dict."""

def mark_duplicates(
    input: _Paths,
    *,
    output: _Path,
    metrics_file: _Path,
    remove_duplicates: bool | None = None,
    remove_sequencing_duplicates: bool | None = None,
    assume_sorted: bool | None = None,
    assume_sort_order: str | None = None,
    duplicate_scoring_strategy: str | None = None,
    program_record_id: str | None = None,
    program_group_version: str | None = None,
    program_group_command_line: str | None = None,
    program_group_name: str | None = None,
    add_pg_tag_to_reads: bool | None = None,
    comment: str | Sequence[str] | None = None,
    barcode_tag: str | None = None,
    read_one_barcode_tag: str | None = None,
    read_two_barcode_tag: str | None = None,
    tag_duplicate_set_members: bool | None = None,
    tagging_policy: str | None = None,
    clear_dt: bool | None = None,
    duplex_umi: bool | None = None,
    molecular_identifier_tag: str | None = None,
    read_name_regex: str | None = None,
    optical_duplicate_pixel_distance: int | None = None,
    max_optical_duplicate_set_size: int | None = None,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    tmp_dir: _Path | Sequence[_Path] | None = None,
    max_records_in_ram: int | None = None,
    flow_mode: bool | None = None,
    flow_dup_strategy: str | None = None,
    flow_effective_quality_threshold: int | None = None,
    flow_q_is_known_end: bool | None = None,
    flow_skip_first_n_flows: int | None = None,
    flow_unpaired_end_uncertainty: int | None = None,
    flow_unpaired_start_uncertainty: int | None = None,
    flow_use_end_in_unpaired_reads: bool | None = None,
    flow_use_unpaired_clipped_end: bool | None = None,
    reference_sequence: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """MarkDuplicates: one row per library (DuplicationMetrics) plus the set_size
    histograms; OUTPUT gets every record with the duplicate flag set or cleared,
    METRICS_FILE the metrics."""

def collect_sequencing_artifact_metrics(
    input: _Path,
    *,
    output: _Path,
    reference_sequence: _Path,
    intervals: _Path | None = None,
    db_snp: _Path | None = None,
    minimum_quality_score: int | None = None,
    minimum_mapping_quality: int | None = None,
    minimum_insert_size: int | None = None,
    maximum_insert_size: int | None = None,
    include_unpaired: bool | None = None,
    include_duplicates: bool | None = None,
    include_non_pf_reads: bool | None = None,
    tandem_reads: bool | None = None,
    use_oq: bool | None = None,
    context_size: int | None = None,
    contexts_to_print: str | Sequence[str] | None = None,
    file_extension: str | None = None,
    stop_after: int | None = None,
    validation_stringency: str | None = None,
    assume_sorted: bool | None = None,
) -> Rows[dict[str, Any]]:
    """CollectSequencingArtifactMetrics: OUTPUT is a prefix:
    PREFIX.pre_adapter_detail_metrics, .pre_adapter_summary_metrics,
    .bait_bias_detail_metrics, .bait_bias_summary_metrics and .error_summary_metrics
    (plus FILE_EXTENSION); Python returns one row per file: file and rows."""

def convert_sequencing_artifact_to_oxo_g(
    *,
    output: _Path | None = None,
    input_base: _Path | None = None,
    pre_adapter_in: _Path | None = None,
    bait_bias_in: _Path | None = None,
    oxog_out: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """ConvertSequencingArtifactToOxoG: one CpcgMetrics row per library and C-centred
    context, read from the CollectSequencingArtifactMetrics detail files of INPUT_BASE;
    the file is OUTPUT_BASE.oxog_metrics. Python returns one row per file: file and
    rows."""

def collect_oxo_g_metrics(
    input: _Path,
    *,
    reference_sequence: _Path,
    intervals: _Path | None = None,
    db_snp: _Path | None = None,
    minimum_quality_score: int | None = None,
    minimum_mapping_quality: int | None = None,
    minimum_insert_size: int | None = None,
    maximum_insert_size: int | None = None,
    include_non_pf_reads: bool | None = None,
    use_oq: bool | None = None,
    context_size: int | None = None,
    contexts: str | Sequence[str] | None = None,
    stop_after: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """CollectOxoGMetrics: one CpcgMetrics row per sequence context and library: reference
    and alternate base counts at C and G sites split by read and strand, the oxidation
    error rate and its Phred score."""

def collect_coverage_gaps(
    input: _Path,
    *,
    target_intervals: _Path | Sequence[_Path],
    gaps_file: _Path | None = None,
    min_depth: int | None = None,
    minimum_mapping_quality: int | None = None,
    minimum_base_quality: int | None = None,
    clip_overlapping_reads: bool | None = None,
    include_indels: bool | None = None,
    count_unpaired: bool | None = None,
    stop_after: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
    assume_sorted: bool | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CollectCoverageGaps: one row of the 10 CoverageGapMetrics columns: the target bases
    under MIN_DEPTH as maximal runs, with the depth CollectHsMetrics writes per base;
    the metrics file adds a histogram of gap lengths, and GAPS_FILE a BED of the gaps.
    Not a Picard tool (docs/06)."""

def collect_sex_check_metrics(
    input: _Path,
    *,
    expected_sex: str | None = None,
    minimum_mapping_quality: int | None = None,
    target_intervals: _Path | Sequence[_Path] | None = None,
    x_contig: str | None = None,
    y_contig: str | None = None,
    autosomes: str | Sequence[str] | None = None,
    stop_after: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
    assume_sorted: bool | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CollectSexCheckMetrics: one row of the 12 SexCheckMetrics columns: reads per base on
    the X contig, the Y contig and the autosomes, their ratios, the sex they imply
    (FEMALE, MALE or UNKNOWN) and whether it matches EXPECTED_SEX. Not a Picard tool
    (docs/06)."""

def bam_index_stats(
    input: _Path,
    *,
    validation_stringency: str | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[_BamIndexRow]:
    """BamIndexStats: one row per reference of the BAM header (reference, length, aligned,
    unaligned) read from the .bai or .csi beside INPUT, then a * row whose unaligned
    count is the NoCoordinateCount; the command prints the text Picard prints."""

def check_duplicate_marking(
    input: _Path,
    *,
    output: _Path | None = None,
    mode: str | None = None,
    verbosity: str | None = None,
    tmp_dir: _Path | Sequence[_Path] | None = None,
    max_records_in_ram: int | None = None,
    validation_stringency: str | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CheckDuplicateMarking: one row per record whose duplicate flag differs from the
    first record of its queryname (read_name, contig, start); no row when every
    queryname agrees. OUTPUT gets the queryname of each such record, one per line. The
    command line exits 1 when any is found."""

def collect_jumping_library_metrics(
    input: _Paths,
    *,
    minimum_mapping_quality: int | None = None,
    tail_limit: int | None = None,
    chimera_kb_min: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CollectJumpingLibraryMetrics: one row over every input: outward-facing (jump) and
    inward-facing (non-jump) pairs with their duplicate fraction, library size and
    insert size mean and SD, chimeric pairs, fragments and the three fractions; the
    inputs may be several coordinate-sorted BAMs, read in turn."""

def fifo_buffer(
    *,
    buffer_size: int | None = None,
    io_size: int | None = None,
    debug_frequency: int | None = None,
    name: str | None = None,
    verbosity: str | None = None,
) -> Rows[dict[str, Any]]:
    """FifoBuffer: standard input copied to standard output through a memory buffer of
    BUFFER_SIZE bytes, so a producer and a consumer that work in bursts do not wait for
    each other. A command only: it returns no rows, and the Python function raises
    UsageError, because a Python call has no pipe to buffer."""

def view_sam(
    input: _Path,
    *,
    alignment_status: str | None = None,
    pf_status: str | None = None,
    header_only: bool | None = None,
    records_only: bool | None = None,
    interval_list: _Path | None = None,
    validation_stringency: str | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """ViewSam: the header and each record of a SAM, BAM or CRAM as SAM text, as htsjdk
    writes it; one row per record, the 11 SAM fields and the tags."""

def sort_sam(
    input: _Path,
    *,
    output: _Path,
    sort_order: str,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    max_records_in_ram: int | None = None,
    tmp_dir: _Path | Sequence[_Path] | None = None,
    reference_sequence: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """SortSam: no rows; OUTPUT gets every record in SORT_ORDER (queryname, coordinate or
    duplicate) under the input header with SO set: a BAM, SAM text for a name ending in
    .sam, or a CRAM (with REFERENCE_SEQUENCE) for one ending in .cram."""

def build_bam_index(
    input: _Path,
    *,
    output: _Path | None = None,
) -> Rows[_BamIndexRow]:
    """BuildBamIndex: writes the .bai of a coordinate-sorted BAM, byte for byte the index
    Picard writes for the same file: to OUTPUT, or beside INPUT as x.bai for x.bam (the
    BuildBamIndex command without OUTPUT writes that name into the current directory, as
    Picard does). Returns one row per reference of the header (reference, length,
    aligned, unaligned), then a * row whose unaligned count is the records without a
    coordinate."""

def collect_mt_copy_number_metrics(
    input: _Path,
    *,
    mt_contig: str | None = None,
    autosomes: str | Sequence[str] | None = None,
    minimum_mapping_quality: int | None = None,
    minimum_base_quality: int | None = None,
    target_intervals: _Path | Sequence[_Path] | None = None,
    exclude_intervals: _Path | Sequence[_Path] | None = None,
    metric_accumulation_level: str | Sequence[str] | None = None,
    stop_after: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
    assume_sorted: bool | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CollectMtCopyNumberMetrics: one row of the 12 MtCopyNumberMetrics columns per
    accumulation unit: mean depth over the mitochondrial contig and over the autosomes
    from aligned bases, and MT_COPY_NUMBER, 2 x their ratio. Not a Picard tool
    (docs/06)."""

def collect_exon_coverage_metrics(
    input: _Path,
    *,
    annotation: _Path,
    gene: str | Sequence[str] | None = None,
    gene_list: _Path | None = None,
    transcript: str | Sequence[str] | None = None,
    canonical: bool | None = None,
    feature: str | None = None,
    min_depth: int | Sequence[int] | None = None,
    summary_output: _Path | None = None,
    minimum_mapping_quality: int | None = None,
    minimum_base_quality: int | None = None,
    clip_overlapping_reads: bool | None = None,
    include_indels: bool | None = None,
    stop_after: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
    assume_sorted: bool | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CollectExonCoverageMetrics: one ExonCoverageMetrics row per exon of each selected
    transcript: mean, median, minimum and maximum depth and the bases and fraction at or
    above each MIN_DEPTH, with the depth CollectHsMetrics writes per base;
    SUMMARY_OUTPUT adds one GeneCoverageMetrics row per gene and per transcript. Not a
    Picard tool (docs/07 W07)."""

def collect_adapter_content_metrics(
    input: _Path,
    *,
    adapter_sequence: str | Sequence[str] | None = None,
    adapter_kmer: int | None = None,
    pf_reads_only: bool | None = None,
    include_duplicates: bool | None = None,
    metric_accumulation_level: str | Sequence[str] | None = None,
    stop_after: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
    assume_sorted: bool | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CollectAdapterContentMetrics: one row of the 12 AdapterContentMetrics columns per
    adapter, read end and accumulation unit (reads, reads with the adapter's first
    ADAPTER_KMER bases, their mean start, PAIR_READ_THROUGH from TLEN), and a by-cycle
    histogram of the cumulative percent of reads with the adapter, as FastQC's Adapter
    Content module. Not a Picard tool (docs/06)."""

def collect_duplicate_by_tile_metrics(
    input: _Path,
    *,
    read_name_regex: str | None = None,
    outlier_sd: float | None = None,
    stop_after: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
    assume_sorted: bool | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CollectDuplicateByTileMetrics: one DuplicateByTileMetrics row per flowcell lane and
    tile from the read names, one per lane, one for names without a tile and one for
    all: reads, pairs and duplicates from the duplicate flags in the file, optical
    duplicates from MarkDuplicates' DT:Z:SQ tags, and TILE_OUTLIER for a tile whose
    duplication is far above its lane's median. Not a Picard tool (docs/06)."""

def collect_telomere_metrics(
    input: _Path,
    *,
    telomere_repeat_threshold: int | None = None,
    repeat: str | None = None,
    count_duplicates: bool | None = None,
    telomere_ends: int | None = None,
    genome_length_at_gc: int | None = None,
    metric_accumulation_level: str | Sequence[str] | None = None,
    stop_after: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
    assume_sorted: bool | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CollectTelomereMetrics: one row of the 10 TelomereMetrics columns per accumulation
    unit: reads holding at least TELOMERE_REPEAT_THRESHOLD copies of TTAGGG or CCCTAA,
    reads of 48 to 52 percent GC, and TelSeq's telomere length estimate in kb; the
    histogram counts reads by repeat count. Not a Picard tool (docs/telomere.md)."""

def collect_index_depth_metrics(
    input: _Path,
    *,
    read_length: int | None = None,
    read_length_sample: int | None = None,
    output: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CollectIndexDepthMetrics: one row of the 12 IndexDepthMetrics columns per reference,
    per contig group (AUTOSOME, X, Y, MT, ALT, DECOY, HLA, OTHER) and for ALL: the
    mapped and placed unmapped counts of the .bai or .csi, MAPPED x READ_LENGTH / LENGTH
    as the depth, the ratio to the autosomes, and on ALL the sex call, MT_COPY_NUMBER
    and NO_COORDINATE. No whole read. Not a Picard tool (docs/06)."""

def add_comments_to_bam(
    input: _Path,
    *,
    comment: str | Sequence[str] | None = None,
    output: _Path,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    reference_sequence: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """AddCommentsToBam: no rows; OUTPUT gets the input BAM with one @CO line per COMMENT
    after the header's own, every record copied unchanged."""

def replace_sam_header(
    input: _Path,
    *,
    header: _Path,
    output: _Path,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    reference_sequence: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """ReplaceSamHeader: no rows; OUTPUT gets the header of HEADER, then every record of
    the input: a BAM; when the input name does not end in .bam, SAM text for a name
    ending in .sam or a CRAM (with REFERENCE_SEQUENCE) for one ending in .cram."""

def add_o_a_tag(
    input: _Path,
    *,
    interval_list: _Path | None = None,
    output: _Path,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    reference_sequence: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """AddOATag: no rows; OUTPUT gets every record of the input with its alignment appended
    to its OA tag (RNAME,POS,STRAND,CIGAR,MAPQ,NM;), or only the records over
    INTERVAL_LIST: a BAM, SAM text for a name ending in .sam, or a CRAM (with
    REFERENCE_SEQUENCE) for one ending in .cram."""

def clean_sam(
    input: _Path,
    *,
    output: _Path,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    reference_sequence: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """CleanSam: no rows; OUTPUT gets every record of the input, a mapped record past the
    end of its reference soft-clipped at its end, the MC of a mate past the end clipped
    the same way, an unmapped record at MAPQ 0: a BAM, SAM text for a name ending in
    .sam, or a CRAM (with REFERENCE_SEQUENCE) for one ending in .cram."""

def set_nm_md_and_uq_tags(
    input: _Path,
    *,
    is_bisulfite_sequence: bool | None = None,
    set_only_uq: bool | None = None,
    output: _Path,
    reference_sequence: _Path,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """SetNmMdAndUqTags: no rows; OUTPUT gets every record of a coordinate-sorted input,
    each mapped one with MD, NM and UQ computed against REFERENCE_SEQUENCE."""

def set_nm_and_uq_tags(
    input: _Path,
    *,
    is_bisulfite_sequence: bool | None = None,
    set_only_uq: bool | None = None,
    output: _Path,
    reference_sequence: _Path,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """SetNmAndUqTags: deprecated name of SetNmMdAndUqTags, the same options and output: no
    rows; OUTPUT gets every record, each mapped one with MD, NM and UQ."""

def add_or_replace_read_groups(
    input: _Path,
    *,
    rgid: str | None = None,
    rglb: str,
    rgpl: str,
    rgpu: str,
    rgsm: str,
    rgcn: str | None = None,
    rgds: str | None = None,
    rgdt: str | None = None,
    rgpi: int | None = None,
    rgpg: str | None = None,
    rgpm: str | None = None,
    rgks: str | None = None,
    rgfo: str | None = None,
    sort_order: str | None = None,
    output: _Path,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    max_records_in_ram: int | None = None,
    tmp_dir: _Path | Sequence[_Path] | None = None,
    reference_sequence: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """AddOrReplaceReadGroups: no rows; OUTPUT gets every record of the input with its RG
    tag set to RGID under the input header whose @RG lines are replaced by the one read
    group the options give, sorted when SORT_ORDER differs from the input's: a BAM, SAM
    text for a name ending in .sam, or a CRAM (with REFERENCE_SEQUENCE) for one ending
    in .cram."""

def revert_original_base_qualities_and_add_mate_cigar(
    input: _Path,
    *,
    sort_order: str | None = None,
    restore_original_qualities: bool | None = None,
    max_records_to_examine: int | None = None,
    output: _Path,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    max_records_in_ram: int | None = None,
    tmp_dir: _Path | Sequence[_Path] | None = None,
    reference_sequence: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """RevertOriginalBaseQualitiesAndAddMateCigar: no rows; OUTPUT gets every record with
    QUAL restored from OQ, a CIGAR past the end of its reference soft-clipped, and MC,
    MQ and the mate fields set from each mate, in SORT_ORDER: a BAM, SAM text for a name
    ending in .sam, or a CRAM (with REFERENCE_SEQUENCE) for one ending in .cram. A file
    whose first records need nothing is skipped and OUTPUT is not written."""

def split_sam_by_library(
    input: _Path,
    *,
    output: _Path | None = None,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    reference_sequence: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """SplitSamByLibrary: no rows; OUTPUT (a directory) gets one BAM, or SAM text for SAM
    input, per library of the header, and unknown.bam for the records without a library."""

def split_sam_by_number_of_reads(
    input: _Path,
    *,
    output: _Path,
    split_to_n_reads: int | None = None,
    split_to_n_files: int | None = None,
    total_reads_in_input: int | None = None,
    out_prefix: str | None = None,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    reference_sequence: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """SplitSamByNumberOfReads: no rows; OUTPUT (a directory) gets the records in file
    order over files of about the same size, OUT_PREFIX_0001.bam and on, a template
    never cut."""

def gather_bam_files(
    input: _Paths,
    *,
    output: _Path,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    reference_sequence: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """GatherBamFiles: no rows; OUTPUT gets the records of every INPUT in the order given
    under the header of the first: BAM inputs block copied as Picard copies them, byte
    for byte at COMPRESSION_LEVEL=0; with a SAM or CRAM input every record read and
    written again."""

def calculate_read_group_checksum(
    input: _Path,
    *,
    output: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """CalculateReadGroupChecksum: writes the MD5 of the header's read groups as Picard
    computes it (32 hex digits, no line end) to OUTPUT, or beside INPUT as
    INPUT.read_group_md5. Returns one row: the checksum."""

def collect_quality_yield_metrics_s_n_v_q(
    input: _Path,
    *,
    alternate_quality_attribute: str | None = None,
    include_bq_histogram: bool | None = None,
    include_secondary_alignments: bool | None = None,
    include_supplemental_alignments: bool | None = None,
    stop_after: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
    assume_sorted: bool | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CollectQualityYieldMetricsSNVQ: one row of read, base and Q20/Q30/Q40 totals, and
    the same for the SNV qualities of the qa, qc, qg and qt tags (three per A, C, G or T
    base, four per other base); INCLUDE_BQ_HISTOGRAM adds the quality histograms and the
    mean by read index."""

def collect_umi_prevalence_metrics(
    input: _Path,
    *,
    minimum_mq: int | None = None,
    barcode_tag: str | None = None,
    barcode_bq: str | None = None,
    minimum_barcode_bq: int | None = None,
    filter_unpaired_reads: bool | None = None,
    progress_step_interval: int | None = None,
    tmp_dir: _Path | Sequence[_Path] | None = None,
    max_records_in_ram: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CollectUmiPrevalenceMetrics: a histogram of duplicate sets by the number of distinct
    UMIs they hold (numUmis, duplicateSets), over mapped primary records with a UMI; no
    metrics row."""

def collect_rrbs_metrics(
    input: _Path,
    *,
    output: _Path,
    reference: _Path,
    c_quality_threshold: int | None = None,
    next_base_quality_threshold: int | None = None,
    minimum_read_length: int | None = None,
    max_mismatch_rate: float | None = None,
    sequence_names: str | Sequence[str] | None = None,
    metric_accumulation_level: str | Sequence[str] | None = None,
    assume_sorted: bool | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """CollectRrbsMetrics: METRICS_FILE_PREFIX is a prefix: PREFIX.rrbs_summary_metrics,
    one row per accumulation unit, and PREFIX.rrbs_detail_metrics, one row per CpG site
    and unit; Python returns one row per file: file and rows."""

def create_baf_regress_metrics_file(
    input: _Path,
    *,
    output: _Path,
) -> Rows[dict[str, Any]]:
    """CreateBafRegressMetricsFile: one BafRegressMetrics row per sample line of the
    bafRegress output INPUT; the file is OUTPUT.bafregress_metrics. Python returns one
    row per file: file and rows."""

def create_verify_i_d_intensity_contamination_metrics_file(
    input: _Path,
    *,
    output: _Path,
) -> Rows[dict[str, Any]]:
    """CreateVerifyIDIntensityContaminationMetricsFile: one
    VerifyIDIntensityContaminationMetrics row per result line of the VerifyIDIntensity
    output INPUT; the file is OUTPUT.verifyidintensity_metrics. Python returns one row
    per file: file and rows."""

def collect_arrays_variant_calling_metrics(
    input: _Path,
    *,
    output: _Path,
    dbsnp: _Path,
    call_rate_pf_threshold: float | None = None,
    num_processors: int | None = None,
    sequence_dictionary: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CollectArraysVariantCallingMetrics: the input is an arrays VCF as GtcToVcf writes
    it, with its index. OUTPUT is a prefix: PREFIX.arrays_variant_calling_detail_metrics
    (one row per sample), PREFIX.arrays_variant_calling_summary_metrics and
    PREFIX.arrays_control_code_summary_metrics; Python returns one row per file: file
    and rows."""

def interval_list_tools(
    input: _Paths,
    *,
    output: _Path | None = None,
    padding: int | None = None,
    unique: bool | None = None,
    dont_merge_abutting: bool | None = None,
    sort: bool | None = None,
    action: str | None = None,
    second_input: _Path | Sequence[_Path] | None = None,
    comment: str | Sequence[str] | None = None,
    scatter_count: int | None = None,
    scatter_content: int | None = None,
    include_filtered: bool | None = None,
    break_bands_at_multiples_of: int | None = None,
    subdivision_mode: str | None = None,
    invert: bool | None = None,
    output_value: str | None = None,
    count_output: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """IntervalListTools: one row per interval written (list, contig, start, end, strand,
    name; list counts the scatter lists from 1); OUTPUT gets the interval list, or the
    scatter directory when SCATTER_COUNT is above 1."""

def interval_list_to_bed(
    input: _Path,
    *,
    output: _Path,
    score: int | None = None,
    sort: bool | None = None,
) -> Rows[dict[str, Any]]:
    """IntervalListToBed: writes OUTPUT as a BED: one line per interval of the interval
    list (contig, 0-based start, end, name, SCORE, strand). Returns one row per line."""

def vcf_to_interval_list(
    input: _Path,
    *,
    output: _Path,
    include_filtered: bool | None = None,
    variant_id_method: str | None = None,
) -> Rows[dict[str, Any]]:
    """VcfToIntervalList: writes OUTPUT as an interval list: the VCF's ##contig lines as
    @SQ lines, then one interval per record (POS to END), neighbours that overlap or
    abut merged. Returns one row per interval."""

def scatter_intervals_by_ns(
    reference: _Path,
    *,
    output: _Path | None = None,
    output_type: str | None = None,
    max_to_merge: int | None = None,
) -> Rows[dict[str, Any]]:
    """ScatterIntervalsByNs: writes the reference as an interval list of ACGTmer and Nmer
    runs (N, n and . are N; an N run of at most MAX_TO_MERGE bases stays inside the
    ACGTmer around it) to OUTPUT. Returns one row per contig: length, then the ACGTmer
    and Nmer intervals and bases."""

def non_n_fasta_size(
    input: _Path,
    *,
    intervals: _Path | None = None,
    output: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """NonNFastaSize: counts the bases of a FASTA that are not N or n (IUPAC codes and .
    count), inside INTERVALS when given, and writes the number and a line end. Returns
    one row: the count."""

def normalize_fasta(
    input: _Path,
    *,
    output: _Path | None = None,
    line_length: int | None = None,
    truncate_sequence_names_at_whitespace: bool | None = None,
    verbosity: str | None = None,
) -> Rows[dict[str, Any]]:
    """NormalizeFasta: rewrites a FASTA with every sequence in lines of LINE_LENGTH bases
    (default 100), the last line shorter, case kept;
    TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE cuts each name at its first whitespace. A
    .dict beside INPUT sets each sequence's length as Picard reads it. Returns one row
    per sequence: its name and bases."""

def merge_sam_files(
    input: _Paths,
    *,
    output: _Path,
    sort_order: str | None = None,
    assume_sorted: bool | None = None,
    merge_sequence_dictionaries: bool | None = None,
    comment: str | Sequence[str] | None = None,
    intervals: _Path | None = None,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    max_records_in_ram: int | None = None,
    tmp_dir: _Path | Sequence[_Path] | None = None,
    reference_sequence: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """MergeSamFiles: no rows; OUTPUT gets the records of every INPUT under one merged
    header, merged in SORT_ORDER when the inputs are in it, else sorted: a BAM, SAM text
    for a name ending in .sam, or a CRAM (with REFERENCE_SEQUENCE) for one ending in
    .cram."""

def reorder_sam(
    input: _Path,
    *,
    sequence_dictionary: _Path,
    allow_incomplete_dict_concordance: bool | None = None,
    allow_contig_length_discordance: bool | None = None,
    output: _Path,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    max_records_in_ram: int | None = None,
    tmp_dir: _Path | Sequence[_Path] | None = None,
    reference_sequence: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """ReorderSam: no rows; OUTPUT gets every record of the input under the sequence
    dictionary of SEQUENCE_DICTIONARY, references matched by name, a record on a contig
    the dictionary lacks made unplaced, sorted again in the input's order: a BAM, SAM
    text for a name ending in .sam, or a CRAM (with REFERENCE_SEQUENCE) for one ending
    in .cram."""

def fix_mate_information(
    input: _Paths,
    *,
    output: _Path | None = None,
    sort_order: str | None = None,
    assume_sorted: bool | None = None,
    add_mate_cigar: bool | None = None,
    ignore_missing_mates: bool | None = None,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    max_records_in_ram: int | None = None,
    tmp_dir: _Path | Sequence[_Path] | None = None,
    reference_sequence: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """FixMateInformation: no rows; OUTPUT gets every record of every INPUT with the mate
    fields, MQ, MC and TLEN of each pair set from its mate, in SORT_ORDER: a BAM, SAM
    text for a name ending in .sam, or a CRAM (with REFERENCE_SEQUENCE) for one ending
    in .cram. Without OUTPUT the one INPUT is rewritten in place."""

def filter_sam_reads(
    input: _Path,
    *,
    filter: str,
    read_list_file: _Path | None = None,
    interval_list: _Path | None = None,
    tag: str | None = None,
    tag_value: str | Sequence[str] | None = None,
    sort_order: str | None = None,
    write_reads_files: bool | None = None,
    output: _Path,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    max_records_in_ram: int | None = None,
    tmp_dir: _Path | Sequence[_Path] | None = None,
    reference_sequence: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """FilterSamReads: no rows; OUTPUT gets the records of INPUT that FILTER keeps (aligned
    or unmapped reads, a read name list, tag values, pairs over intervals), in
    SORT_ORDER: a BAM, SAM text for a name ending in .sam, or a CRAM (with
    REFERENCE_SEQUENCE) for one ending in .cram."""

def downsample_sam(
    input: _Path,
    *,
    output: _Path,
    metrics_file: _Path | None = None,
    strategy: str | None = None,
    random_seed: str | None = None,
    probability: float | None = None,
    accuracy: float | None = None,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    reference_sequence: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """DownsampleSam: no rows, or the QualityYieldMetrics row of the records kept with
    METRICS_FILE; OUTPUT gets the records of a random part of the templates (a
    template's records kept or dropped together) with a @PG line: a BAM, SAM text for a
    name ending in .sam, or a CRAM (with REFERENCE_SEQUENCE) for one ending in .cram."""

def position_based_downsample_sam(
    input: _Path,
    *,
    output: _Path,
    fraction: float,
    remove_duplicate_information: bool | None = None,
    read_name_regex: str | None = None,
    stop_after: str | None = None,
    allow_multiple_downsampling_despite_warnings: bool | None = None,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    reference_sequence: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """PositionBasedDownsampleSam: no rows; OUTPUT gets the records whose read name places
    them in a circle of area FRACTION on each tile of the flow cell (outside one of area
    1 - FRACTION above 0.5), duplicate flags cleared, with a @PG line: a BAM, SAM text
    for a name ending in .sam, or a CRAM (with REFERENCE_SEQUENCE) for one ending in
    .cram."""

def sam_format_converter(
    input: _Path,
    *,
    output: _Path,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    reference_sequence: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """SamFormatConverter: no rows; OUTPUT gets every record of INPUT unchanged, as SAM
    text for a name ending in .sam, a CRAM for one ending in .cram, else a BAM."""

def compare_s_a_ms(
    input: _Paths,
    *,
    output: _Path | None = None,
    lenient_header: bool | None = None,
    lenient_dup: bool | None = None,
    lenient_low_mq_alignment: bool | None = None,
    lenient_unknown_mq_alignment: bool | None = None,
    low_mq_threshold: int | None = None,
    compare_mq: bool | None = None,
    tmp_dir: _Path | Sequence[_Path] | None = None,
    max_records_in_ram: int | None = None,
    reference_sequence: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """CompareSAMs: one SamComparisonMetric row for two SAM, BAM or CRAM files: the pairs
    of primary records that map to the same place, differ, are unmapped or missing on a
    side, the duplicate flags that differ, and ARE_EQUAL. The command line prints each
    header difference and exits 1 when the files differ."""

def check_terminator_block(
    input: _Path,
) -> Rows[dict[str, Any]]:
    """CheckTerminatorBlock: one row (file, termination) saying how a BGZF file ends:
    HAS_TERMINATOR_BLOCK, HAS_HEALTHY_LAST_BLOCK or DEFECTIVE, from its last 64 KiB; the
    command prints the name and exits 100 on DEFECTIVE."""

def split_vcfs(
    input: _Path,
    *,
    snp_output: _Path,
    indel_output: _Path,
    sequence_dictionary: _Path | None = None,
    strict: bool | None = None,
    create_index: bool | None = None,
    compression_level: int | None = None,
    verbosity: str | None = None,
) -> Rows[dict[str, Any]]:
    """SplitVcfs: writes the SNP records of a VCF to SNP_OUTPUT and its indel records to
    INDEL_OUTPUT, both under the input header; STRICT fails on any other type. Returns
    one row: the records written to each file and those dropped."""

def make_sites_only_vcf(
    input: _Path,
    *,
    output: _Path,
    sample: str | Sequence[str] | None = None,
    create_index: bool | None = None,
    compression_level: int | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """MakeSitesOnlyVcf: writes OUTPUT: every record of the VCF without its genotypes, or
    with those of the SAMPLE names only, the site columns and INFO as read. Returns one
    row: the records written."""

def make_vcf_sample_name_map(
    input: _Paths,
    *,
    output: _Path,
) -> Rows[dict[str, Any]]:
    """MakeVcfSampleNameMap: writes OUTPUT, a TSV of one line per input VCF: the input as
    given, a tab, and the one sample its header names. Returns one row per line."""

def rename_sample_in_vcf(
    input: _Path,
    *,
    output: _Path,
    old_sample_name: str | None = None,
    new_sample_name: str,
    create_index: bool | None = None,
    compression_level: int | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """RenameSampleInVcf: writes OUTPUT: the VCF with its one sample renamed to
    NEW_SAMPLE_NAME, records as read. Returns one row: the records written."""

def update_vcf_sequence_dictionary(
    input: _Path,
    *,
    output: _Path,
    sequence_dictionary: _Path,
    create_index: bool | None = None,
    compression_level: int | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """UpdateVcfSequenceDictionary: writes OUTPUT: every record of the VCF under a header
    whose ##contig lines are those of SEQUENCE_DICTIONARY (ID, length and assembly
    only). Returns one row: the records written."""

def filter_vcf(
    input: _Path,
    *,
    output: _Path,
    min_ab: float | None = None,
    min_dp: int | None = None,
    min_gq: int | None = None,
    max_fs: float | None = None,
    min_qd: float | None = None,
    create_index: bool | None = None,
    compression_level: int | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """FilterVcf: writes OUTPUT: every record of the VCF with its FILTER set from the
    allele balance, strand bias and QD filters and its genotypes filtered by GQ and DP
    (FT). Returns one row: the records written."""

def fix_vcf_header(
    input: _Path,
    *,
    output: _Path,
    header: _Path | None = None,
    enforce_same_samples: bool | None = None,
    check_first_n_records: int | None = None,
    compression_level: int | None = None,
) -> Rows[dict[str, Any]]:
    """FixVcfHeader: writes OUTPUT: every record of the VCF under the header of HEADER, or
    under its own header with a line added for each FILTER, INFO and FORMAT key it
    lacks, and an index beside it. Returns one row: the records written."""

def gather_vcfs(
    input: _Paths,
    *,
    output: _Path,
    comment: str | Sequence[str] | None = None,
    reorder_input_by_first_variant: bool | None = None,
    create_index: bool | None = None,
    compression_level: int | None = None,
) -> Rows[dict[str, Any]]:
    """GatherVcfs: no rows; OUTPUT gets the records of every INPUT VCF in the order given
    under the header of the first, after checking their dictionaries, samples and first
    records; BGZF inputs into a .vcf.gz OUTPUT are block copied as Picard copies them."""

def sort_vcf(
    input: _Paths,
    *,
    output: _Path,
    sequence_dictionary: _Path | None = None,
    create_index: bool | None = None,
    compression_level: int | None = None,
    max_records_in_ram: int | None = None,
    tmp_dir: _Path | Sequence[_Path] | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """SortVcf: no rows; OUTPUT gets the records of every INPUT VCF sorted by contig and
    position under the merged header, the samples in sorted order; the inputs must share
    their dictionary (or take SEQUENCE_DICTIONARY) and their samples."""

def merge_vcfs(
    input: _Paths,
    *,
    output: _Path,
    sequence_dictionary: _Path | None = None,
    comment: str | Sequence[str] | None = None,
    create_index: bool | None = None,
    compression_level: int | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """MergeVcfs: no rows; OUTPUT gets the records of every INPUT VCF merged by contig and
    start under the merged header, the sample columns sorted by name; an input with no
    ##contig lines takes SEQUENCE_DICTIONARY or the first input's."""

def find_mendelian_violations(
    input: _Path,
    *,
    trios: _Path,
    output: _Path,
    min_gq: int | None = None,
    min_dp: int | None = None,
    min_het_fraction: float | None = None,
    vcf_dir: _Path | None = None,
    skip_chroms: str | Sequence[str] | None = None,
    male_chroms: str | Sequence[str] | None = None,
    female_chroms: str | Sequence[str] | None = None,
    pseudo_autosomal_regions: str | Sequence[str] | None = None,
    thread_count: int | None = None,
    tab_mode: bool | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """FindMendelianViolations: one row per trio of the PED whose three samples are in the
    VCF: the variant sites where the trio could be judged and the Mendelian violations
    by type; VCF_DIR gets one VCF of violations per family."""

def combine_genotyping_array_vcfs(
    input: _Paths,
    *,
    output: _Path,
    create_index: bool | None = None,
    compression_level: int | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """CombineGenotypingArrayVcfs: no rows; OUTPUT gets the records of every INPUT arrays
    VCF combined site by site: one sample list, the headers merged less the
    sample-specific lines, genotypes pooled and AC, AF and AN counted anew."""

def merge_ped_into_vcf(
    original_vcf: _Path,
    ped_file: _Path,
    map_file: _Path,
    zcall_thresholds_file: _Path,
    zcall_version: str,
    output: _Path,
    *,
    compression_level: int | None = None,
) -> Rows[dict[str, Any]]:
    """MergePedIntoVcf: writes OUTPUT: the single-sample VCF with each genotype replaced by
    the zCall alleles of PED_FILE (GT, GTZ), the original one kept as GTA, and zthresh_X
    and zthresh_Y from the thresholds file. Returns one row: the records written."""

def lift_over_interval_list(
    input: _Path,
    *,
    output: _Path,
    sequence_dictionary: _Path,
    chain: _Path,
    min_liftover_pct: float | None = None,
    reject: _Path | None = None,
    verbosity: str | None = None,
) -> Rows[dict[str, Any]]:
    """LiftOverIntervalList: one row per lifted interval (contig, start, end, strand,
    name), sorted under the dictionary of SEQUENCE_DICTIONARY; OUTPUT gets the interval
    list and REJECT the intervals no chain lifted. The command line exits 1 when any
    interval was rejected."""

def liftover_vcf(
    input: _Path,
    *,
    output: _Path,
    chain: _Path,
    reject: _Path,
    reference_sequence: _Path,
    warn_on_missing_contig: bool | None = None,
    log_failed_intervals: bool | None = None,
    write_original_position: bool | None = None,
    write_original_alleles: bool | None = None,
    liftover_min_match: float | None = None,
    allow_missing_fields_in_header: bool | None = None,
    recover_swapped_ref_alt: bool | None = None,
    tags_to_reverse: str | Sequence[str] | None = None,
    tags_to_drop: str | Sequence[str] | None = None,
    disable_sort: bool | None = None,
    max_records_in_ram: int | None = None,
    create_index: bool | None = None,
    compression_level: int | None = None,
    tmp_dir: _Path | Sequence[_Path] | None = None,
    validation_stringency: str | None = None,
    verbosity: str | None = None,
) -> Rows[dict[str, Any]]:
    """LiftoverVcf: no rows; OUTPUT gets the records of INPUT lifted over CHAIN onto
    REFERENCE_SEQUENCE, sorted by the target dictionary, and REJECT the records that did
    not lift, each with its reason as a filter."""

def vcf_format_converter(
    input: _Path,
    *,
    output: _Path,
    require_index: bool | None = None,
    create_index: bool | None = None,
    compression_level: int | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """VcfFormatConverter: writes OUTPUT: every record of a VCF, bgzip VCF or BCF in the
    format of the output name (.bcf is a BCF 2.1, .vcf and .vcf.gz are VCF text), with
    an index beside it. Returns one row: the records written."""

def extract_sequences(
    interval_list: _Path,
    output: _Path,
    reference_sequence: _Path,
    *,
    line_length: int | None = None,
) -> Rows[dict[str, Any]]:
    """ExtractSequences: writes the bases of each interval of an interval list as a FASTA
    record named by the interval, in file order, a negative-strand interval
    reverse-complemented (ACGT only), wrapped every LINE_LENGTH bases. Returns one row:
    the number of sequences written."""

def sort_gff(
    input: _Path,
    *,
    output: _Path,
    sequence_dictionary: _Path | None = None,
    nrecordsinmemory: int | None = None,
    tmp_dir: _Path | Sequence[_Path] | None = None,
) -> Rows[dict[str, Any]]:
    """SortGff: writes OUTPUT: the GFF3 features of INPUT sorted by contig
    (SEQUENCE_DICTIONARY order, else by name) and start, ties in Picard's order, after
    the comments and sequence regions, with ### where no later feature links to an
    earlier one. Returns one row: the features written."""

def fastq_to_sam(
    fastq: _Path,
    output: _Path,
    sample_name: str,
    *,
    fastq2: _Path | None = None,
    use_sequential_fastqs: bool | None = None,
    quality_format: str | None = None,
    read_group_name: str | None = None,
    library_name: str | None = None,
    platform_unit: str | None = None,
    platform: str | None = None,
    sequencing_center: str | None = None,
    predicted_insert_size: int | None = None,
    program_group: str | None = None,
    platform_model: str | None = None,
    comment: str | Sequence[str] | None = None,
    description: str | None = None,
    run_date: str | None = None,
    sort_order: str | None = None,
    min_q: int | None = None,
    max_q: int | None = None,
    allow_and_ignore_empty_lines: bool | None = None,
    allow_empty_fastq: bool | None = None,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    max_records_in_ram: int | None = None,
    tmp_dir: _Path | Sequence[_Path] | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """FastqToSam: no rows; OUTPUT gets one unaligned record per FASTQ record (two per pair
    with FASTQ2) under @HD, one @RG line and the COMMENT lines, in SORT_ORDER: a BAM,
    SAM text for a name ending in .sam, or a CRAM for one ending in .cram."""

def sam_to_fastq(
    input: _Path,
    *,
    output: _Path | None = None,
    second_end_fastq: _Path | None = None,
    unpaired_fastq: _Path | None = None,
    output_per_rg: bool | None = None,
    compress_outputs_per_rg: bool | None = None,
    rg_tag: str | None = None,
    output_dir: _Path | None = None,
    re_reverse: bool | None = None,
    interleave: bool | None = None,
    include_non_pf_reads: bool | None = None,
    clipping_attribute: str | None = None,
    clipping_action: str | None = None,
    clipping_min_length: int | None = None,
    read1_trim: int | None = None,
    read1_max_bases_to_write: int | None = None,
    read2_trim: int | None = None,
    read2_max_bases_to_write: int | None = None,
    quality: int | None = None,
    include_non_primary_alignments: bool | None = None,
    compression_level: int | None = None,
    create_md5_file: bool | None = None,
    validation_stringency: str | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """SamToFastq: no rows; FASTQ (and SECOND_END_FASTQ, UNPAIRED_FASTQ), or a FASTQ per
    read group in OUTPUT_DIR, gets the reads of a SAM, BAM or CRAM, pairs as /1 and /2."""

def revert_sam(
    input: _Path,
    *,
    output: _Path | None = None,
    output_map: _Path | None = None,
    output_by_readgroup: bool | None = None,
    output_by_readgroup_file_format: str | None = None,
    sort_order: str | None = None,
    restore_original_qualities: bool | None = None,
    remove_duplicate_information: bool | None = None,
    remove_alignment_information: bool | None = None,
    attribute_to_clear: str | Sequence[str] | None = None,
    attribute_to_reverse: str | Sequence[str] | None = None,
    attribute_to_reverse_complement: str | Sequence[str] | None = None,
    restore_hardclips: bool | None = None,
    sanitize: bool | None = None,
    max_discard_fraction: float | None = None,
    keep_first_duplicate: bool | None = None,
    sample_alias: str | None = None,
    library_name: str | None = None,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    max_records_in_ram: int | None = None,
    tmp_dir: _Path | Sequence[_Path] | None = None,
    reference_sequence: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """RevertSam: no rows; OUTPUT gets every primary record unaligned: QUAL restored from
    OQ, the duplicate flag cleared, reverse-strand reads reverse complemented, no
    placement, CIGAR or mate, hard clips restored from XB and XQ, the alignment tags
    cleared, in SORT_ORDER (default queryname): a BAM, SAM text for a name ending in
    .sam, or a CRAM (with REFERENCE_SEQUENCE) for one ending in .cram. With
    OUTPUT_BY_READGROUP, one file per read group."""

def sam_to_fastq_with_tags(
    input: _Path,
    *,
    output: _Path | None = None,
    second_end_fastq: _Path | None = None,
    unpaired_fastq: _Path | None = None,
    output_per_rg: bool | None = None,
    compress_outputs_per_rg: bool | None = None,
    rg_tag: str | None = None,
    output_dir: _Path | None = None,
    re_reverse: bool | None = None,
    interleave: bool | None = None,
    include_non_pf_reads: bool | None = None,
    clipping_attribute: str | None = None,
    clipping_action: str | None = None,
    clipping_min_length: int | None = None,
    read1_trim: int | None = None,
    read1_max_bases_to_write: int | None = None,
    read2_trim: int | None = None,
    read2_max_bases_to_write: int | None = None,
    quality: int | None = None,
    include_non_primary_alignments: bool | None = None,
    sequence_tag_group: str | Sequence[str] | None = None,
    quality_tag_group: str | Sequence[str] | None = None,
    tag_group_seperator: str | Sequence[str] | None = None,
    compress_outputs_per_tag_group: bool | None = None,
    compression_level: int | None = None,
    create_md5_file: bool | None = None,
    validation_stringency: str | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """SamToFastqWithTags: no rows; the FASTQ files of SamToFastq, and one FASTQ per
    SEQUENCE_TAG_GROUP whose bases are the values of its tags and whose qualities those
    of QUALITY_TAG_GROUP."""

def bam_to_bfq(
    input: _Path,
    *,
    analysis_dir: _Path,
    flowcell_barcode: str | None = None,
    lane: int | None = None,
    output_file_prefix: str | None = None,
    reads_to_align: int | None = None,
    read_chunk_size: int | None = None,
    paired_run: bool,
    run_barcode: str | None = None,
    read_name_prefix: str | None = None,
    include_non_pf_reads: bool | None = None,
    clip_adapters: bool | None = None,
    bases_to_write: int | None = None,
    compression_level: int | None = None,
    reference_sequence: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """BamToBfq: no rows; ANALYSIS_DIR gets <prefix><chunk>.<end>.bfq, a gzip file of
    binary fastq records (name, base count, one byte per base: base << 6 | quality), a
    new chunk every READ_CHUNK_SIZE reads or pairs."""

def mark_illumina_adapters(
    input: _Path,
    *,
    output: _Path | None = None,
    metrics: _Path,
    min_match_bases_se: int | None = None,
    min_match_bases_pe: int | None = None,
    max_error_rate_se: float | None = None,
    max_error_rate_pe: float | None = None,
    adapters: str | Sequence[str] | None = None,
    five_prime_adapter: str | None = None,
    three_prime_adapter: str | None = None,
    adapter_truncation_length: int | None = None,
    prune_adapter_list_after_this_many_adapters_seen: int | None = None,
    num_adapters_to_keep: int | None = None,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    reference_sequence: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """MarkIlluminaAdapters: the clipped_bases histogram (read length less XT plus one, by
    read_count) of the reads given an XT tag; OUTPUT, when given, gets every record with
    XT:i set to the 1-based position of the first adapter base, as Picard's
    MarkIlluminaAdapters does."""

def merge_bam_alignment(
    unmapped_bam: _Path,
    output: _Path,
    reference_sequence: _Path,
    *,
    aligned_bam: _Path | Sequence[_Path] | None = None,
    read1_aligned_bam: _Path | Sequence[_Path] | None = None,
    read2_aligned_bam: _Path | Sequence[_Path] | None = None,
    program_record_id: str | None = None,
    program_group_version: str | None = None,
    program_group_command_line: str | None = None,
    program_group_name: str | None = None,
    jump_size: int | None = None,
    clip_adapters: bool | None = None,
    is_bisulfite_sequence: bool | None = None,
    aligned_reads_only: bool | None = None,
    max_insertions_or_deletions: int | None = None,
    attributes_to_retain: str | Sequence[str] | None = None,
    attributes_to_remove: str | Sequence[str] | None = None,
    attributes_to_reverse: str | Sequence[str] | None = None,
    attributes_to_reverse_complement: str | Sequence[str] | None = None,
    read1_trim: int | None = None,
    read2_trim: int | None = None,
    expected_orientations: str | Sequence[str] | None = None,
    aligner_proper_pair_flags: bool | None = None,
    sort_order: str | None = None,
    primary_alignment_strategy: str | None = None,
    clip_overlapping_reads: bool | None = None,
    hard_clip_overlapping_reads: bool | None = None,
    include_secondary_alignments: bool | None = None,
    add_mate_cigar: bool | None = None,
    unmap_contaminant_reads: bool | None = None,
    min_unclipped_bases: int | None = None,
    matching_dictionary_tags: str | Sequence[str] | None = None,
    unmapped_read_strategy: str | None = None,
    add_pg_tag_to_reads: bool | None = None,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    max_records_in_ram: int | None = None,
    tmp_dir: _Path | Sequence[_Path] | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """MergeBamAlignment: no rows; OUTPUT gets the reads of UNMAPPED_BAM with the
    alignments of ALIGNED_BAM (or READ1_ALIGNED_BAM and READ2_ALIGNED_BAM) matched by
    read name, the uBAM's tags and read groups kept, adapters clipped from XT,
    overlapping mates clipped, mate fields set, and NM, MD and UQ recomputed on
    coordinate output: a BAM, SAM text for a name ending in .sam, or a CRAM for one
    ending in .cram."""

def mark_duplicates_with_mate_cigar(
    input: _Paths,
    *,
    output: _Path,
    metrics_file: _Path,
    minimum_distance: int | None = None,
    skip_pairs_with_no_mate_cigar: bool | None = None,
    block_size: int | None = None,
    max_records_in_ram: int | None = None,
    tmp_dir: _Path | Sequence[_Path] | None = None,
    remove_duplicates: bool | None = None,
    assume_sorted: bool | None = None,
    assume_sort_order: str | None = None,
    duplicate_scoring_strategy: str | None = None,
    program_record_id: str | None = None,
    program_group_version: str | None = None,
    program_group_command_line: str | None = None,
    program_group_name: str | None = None,
    add_pg_tag_to_reads: bool | None = None,
    comment: str | Sequence[str] | None = None,
    read_name_regex: str | None = None,
    optical_duplicate_pixel_distance: int | None = None,
    max_optical_duplicate_set_size: int | None = None,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    reference_sequence: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """MarkDuplicatesWithMateCigar: one row per library (DuplicationMetrics) plus the
    set_size histograms; OUTPUT gets every record in input order with the duplicate flag
    set or cleared, each end decided at its own 5' position with the mate's from MC;
    METRICS_FILE the metrics."""

def simple_mark_duplicates_with_mate_cigar(
    input: _Paths,
    *,
    output: _Path,
    metrics_file: _Path,
    max_records_in_ram: int | None = None,
    tmp_dir: _Path | Sequence[_Path] | None = None,
    remove_duplicates: bool | None = None,
    assume_sorted: bool | None = None,
    assume_sort_order: str | None = None,
    duplicate_scoring_strategy: str | None = None,
    program_record_id: str | None = None,
    comment: str | Sequence[str] | None = None,
    read_name_regex: str | None = None,
    optical_duplicate_pixel_distance: int | None = None,
    max_optical_duplicate_set_size: int | None = None,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    reference_sequence: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """SimpleMarkDuplicatesWithMateCigar: one row per library (DuplicationMetrics) plus the
    set_size histograms; OUTPUT gets every record in coordinate order with the duplicate
    flag of its duplicate set (htsjdk's DuplicateSetIterator over a duplicate-order
    sort); METRICS_FILE the metrics."""

def umi_aware_mark_duplicates_with_mate_cigar(
    input: _Paths,
    *,
    output: _Path,
    metrics_file: _Path,
    umi_metrics_file: _Path,
    max_edit_distance_to_join: int | None = None,
    umi_tag_name: str | None = None,
    allow_missing_umis: bool | None = None,
    molecular_identifier_tag: str | None = None,
    duplex_umi: bool | None = None,
    max_records_in_ram: int | None = None,
    tmp_dir: _Path | Sequence[_Path] | None = None,
    remove_duplicates: bool | None = None,
    assume_sorted: bool | None = None,
    assume_sort_order: str | None = None,
    duplicate_scoring_strategy: str | None = None,
    program_record_id: str | None = None,
    comment: str | Sequence[str] | None = None,
    read_name_regex: str | None = None,
    optical_duplicate_pixel_distance: int | None = None,
    max_optical_duplicate_set_size: int | None = None,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
    reference_sequence: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """UmiAwareMarkDuplicatesWithMateCigar: one row per library (DuplicationMetrics) plus
    the set_size histograms, and one UmiMetrics row per library in UMI_METRICS_FILE;
    OUTPUT gets every record in coordinate order with the duplicate flag of its UMI
    family (each duplicate set of SimpleMarkDuplicatesWithMateCigar cut where UMIs are
    more than MAX_EDIT_DISTANCE_TO_JOIN apart); METRICS_FILE the metrics."""

def collect_independent_replicate_metrics(
    input: _Path,
    *,
    vcf: _Path,
    matrix_output: _Path | None = None,
    minimum_gq: int | None = None,
    minimum_mq: int | None = None,
    minimum_bq: int | None = None,
    sample: str | None = None,
    stop_after: int | None = None,
    barcode_tag: str | None = None,
    barcode_bq: str | None = None,
    minimum_barcode_bq: int | None = None,
    filter_unpaired_reads: bool | None = None,
    progress_step_interval: int | None = None,
    tmp_dir: _Path | Sequence[_Path] | None = None,
    max_records_in_ram: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CollectIndependentReplicateMetrics: one IndependentReplicateMetric row: how many
    reads that look like duplicates are independent replicates, from sets of two and
    three reads over the VCF's heterozygous sites, with three histograms and, with
    MATRIX_OUTPUT, the UMI confusion matrix. Picard 3.5.0 marks this tool experimental."""

def convert_haplotype_database_to_vcf(
    input: _Path,
    *,
    output: _Path,
    reference_sequence: _Path,
    compression_level: int | None = None,
) -> Rows[dict[str, Any]]:
    """ConvertHaplotypeDatabaseToVcf: writes OUTPUT: the haplotype map INPUT (text or VCF
    form) as the VCF form against REFERENCE_SEQUENCE, one record per SNP, blocks of two
    SNPs or more phased with PS the block's first position, with an index beside it.
    Returns no rows."""

def lift_over_haplotype_map(
    input: _Path,
    *,
    output: _Path,
    sequence_dictionary: _Path,
    chain: _Path,
) -> Rows[dict[str, Any]]:
    """LiftOverHaplotypeMap: writes OUTPUT: the haplotype map INPUT (text or VCF form)
    lifted SNP by SNP through CHAIN onto the dictionary of SEQUENCE_DICTIONARY, as the
    text form; alleles, MAF and panels kept, each block's anchor its lowest lifted SNP.
    The command line exits 101 when any SNP did not lift. Returns no rows."""

def check_fingerprint(
    input: _Path,
    *,
    output: _Path | None = None,
    summary_output: _Path | None = None,
    detail_output: _Path | None = None,
    genotypes: _Path,
    haplotype_map: _Path,
    expected_sample_alias: str | None = None,
    observed_sample_alias: str | None = None,
    genotype_lod_threshold: float | None = None,
    ignore_read_groups: bool | None = None,
    exit_code_when_expected_sample_not_found: int | None = None,
    exit_code_when_no_valid_checks: int | None = None,
    validation_stringency: str | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CheckFingerprint: the identity check of INPUT (SAM, BAM or CRAM read groups, or one
    VCF sample) against the expected sample of GENOTYPES over the blocks of
    HAPLOTYPE_MAP: FingerprintingSummaryMetrics (one row per read group) and
    FingerprintingDetailMetrics (one row per block) under the prefix OUTPUT, or
    SUMMARY_OUTPUT and DETAIL_OUTPUT. The command line exits
    EXIT_CODE_WHEN_EXPECTED_SAMPLE_NOT_FOUND (no file) or EXIT_CODE_WHEN_NO_VALID_CHECKS
    (every LOD 0). Python returns one row per file: file and rows."""

def crosscheck_fingerprints(
    input: _Paths,
    *,
    input_index_map: _Path | None = None,
    require_index_files: bool | None = None,
    input_sample_map: _Path | None = None,
    input_sample_file_map: _Path | None = None,
    second_input: _Path | Sequence[_Path] | None = None,
    second_input_index_map: _Path | None = None,
    second_input_sample_map: _Path | None = None,
    sample_individual_map: _Path | None = None,
    crosscheck_mode: str | None = None,
    output: _Path | None = None,
    matrix_output: _Path | None = None,
    haplotype_map: _Path,
    lod_threshold: float | None = None,
    crosscheck_by: str | None = None,
    num_threads: int | None = None,
    calculate_tumor_aware_results: bool | None = None,
    allow_duplicate_reads: bool | None = None,
    output_errors_only: bool | None = None,
    loss_of_het_rate: float | None = None,
    expect_all_groups_to_match: bool | None = None,
    exit_code_when_mismatch: int | None = None,
    exit_code_when_no_valid_checks: int | None = None,
    max_effect_of_each_haplotype_block: float | None = None,
    test_input_readability: bool | None = None,
    validation_stringency: str | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CrosscheckFingerprints: the identity crosscheck of the read groups of SAM, BAM and
    CRAM files and the samples of VCFs over the blocks of HAPLOTYPE_MAP, grouped by
    CROSSCHECK_BY: one CrosscheckMetric row per pair of groups (LOD_SCORE and the two
    tumor-aware LODs, RESULT against LOD_THRESHOLD), with MATRIX_OUTPUT the LODs as a
    matrix. The command line exits EXIT_CODE_WHEN_NO_VALID_CHECKS (every LOD 0, no file)
    or EXIT_CODE_WHEN_MISMATCH (after the files)."""

def crosscheck_read_group_fingerprints(
    input: _Paths,
    *,
    crosscheck_samples: bool | None = None,
    crosscheck_libraries: bool | None = None,
    expect_all_read_groups_to_match: bool | None = None,
    input_index_map: _Path | None = None,
    require_index_files: bool | None = None,
    input_sample_map: _Path | None = None,
    input_sample_file_map: _Path | None = None,
    second_input: _Path | Sequence[_Path] | None = None,
    second_input_index_map: _Path | None = None,
    second_input_sample_map: _Path | None = None,
    sample_individual_map: _Path | None = None,
    crosscheck_mode: str | None = None,
    output: _Path | None = None,
    matrix_output: _Path | None = None,
    haplotype_map: _Path,
    lod_threshold: float | None = None,
    crosscheck_by: str | None = None,
    num_threads: int | None = None,
    calculate_tumor_aware_results: bool | None = None,
    allow_duplicate_reads: bool | None = None,
    output_errors_only: bool | None = None,
    loss_of_het_rate: float | None = None,
    expect_all_groups_to_match: bool | None = None,
    exit_code_when_mismatch: int | None = None,
    exit_code_when_no_valid_checks: int | None = None,
    max_effect_of_each_haplotype_block: float | None = None,
    test_input_readability: bool | None = None,
    validation_stringency: str | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CrosscheckReadGroupFingerprints: deprecated subclass of CrosscheckFingerprints,
    grouped by READGROUP: one CrosscheckMetric row per pair of read groups; with
    CROSSCHECK_SAMPLES or CROSSCHECK_LIBRARIES the LOD matrix of samples or libraries is
    the OUTPUT file and no metrics file is written. The command line exits
    EXIT_CODE_WHEN_NO_VALID_CHECKS (every LOD 0, no file) or EXIT_CODE_WHEN_MISMATCH
    (after the files)."""

def cluster_crosscheck_metrics(
    input: _Path,
    *,
    output: _Path | None = None,
    lod_threshold: float | None = None,
) -> Rows[dict[str, Any]]:
    """ClusterCrosscheckMetrics: the rows of a CrosscheckFingerprints metrics file whose
    two groups fall in one cluster, the clusters the connected groups of the pairs with
    LOD_SCORE above LOD_THRESHOLD: one ClusteredCrosscheckMetric row per such input row,
    with CLUSTER (the cluster's id) and CLUSTER_SIZE (its groups)."""

def extract_fingerprint(
    input: _Path,
    *,
    output: _Path,
    haplotype_map: _Path,
    contamination: float | None = None,
    sample_alias: str | None = None,
    locus_max_reads: int | None = None,
    extract_contamination: bool | None = None,
    test_input_readability: bool | None = None,
    extract_non_representatives_too: bool | None = None,
    reference_sequence: _Path,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """ExtractFingerprint: writes OUTPUT: the fingerprint of the one sample of INPUT over
    the blocks of HAPLOTYPE_MAP as a VCF, one record per block (every SNP with
    EXTRACT_NON_REPRESENTATIVES_TOO) with AD, DP and PL, the genotype likelihoods of the
    contaminated person (of the contaminant with EXTRACT_CONTAMINATION) at the
    contamination CONTAMINATION, with an index beside it. Returns no rows."""

def identify_contaminant(
    input: _Path,
    *,
    output: _Path,
    haplotype_map: _Path,
    contamination: float | None = None,
    sample_alias: str | None = None,
    locus_max_reads: int | None = None,
    extract_contaminated: bool | None = None,
    test_input_readability: bool | None = None,
    reference_sequence: _Path,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """IdentifyContaminant: writes OUTPUT: the fingerprint of the contaminant in INPUT (of
    the contaminated person with EXTRACT_CONTAMINATED) at the contamination
    CONTAMINATION over the blocks of HAPLOTYPE_MAP as a VCF, one record per block with
    AD, DP and PL, with an index beside it. Returns no rows."""

def calculate_fingerprint_metrics(
    input: _Paths,
    *,
    output: _Path | None = None,
    haplotype_map: _Path,
    calculate_by: str | None = None,
    genotype_lod_threshold: float | None = None,
    number_of_sampling: int | None = None,
    test_input_readability: bool | None = None,
    validation_stringency: str | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CalculateFingerprintMetrics: one FingerprintMetrics row per fingerprint of the SAM,
    BAM and VCF inputs (a CRAM is refused) over the blocks of HAPLOTYPE_MAP, grouped by
    CALCULATE_BY: the genotype counts against the map's expectation as chi-squared
    p-values and cross entropies, the LOD of the fingerprint against itself and its
    DISCRIMINATORY_POWER against 100 permutations of itself."""

def validate_sam_file(
    input: _Path,
    *,
    mode: str | None = None,
    max_output: int | None = None,
    ignore: str | Sequence[str] | None = None,
    ignore_warnings: bool | None = None,
    skip_mate_validation: bool | None = None,
    tmp_dir: _Path | Sequence[_Path] | None = None,
    reference_sequence: _Path | None = None,
    is_bisulfite_sequenced: bool | None = None,
    validate_index: bool | None = None,
    index_validation_stringency: str | None = None,
    output: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """ValidateSamFile: the header, record, flag, CIGAR, mate, sort-order, tag and quality
    errors of a BAM, CRAM or SAM text as Picard's ValidateSamFile reports them: one line
    per error (MODE=VERBOSE) or a count per type (MODE=SUMMARY), exit 0 clean, 1
    warnings, 2 errors and warnings, 3 errors."""

def collect_sam_error_metrics(
    input: _Path,
    *,
    output: _Path,
    reference_sequence: _Path,
    error_metrics: str | Sequence[str] | None = None,
    error_value: str | None = None,
    stratifier_value: str | None = None,
    vcf: _Path | None = None,
    intervals: _Path | Sequence[_Path] | None = None,
    min_mapping_q: int | None = None,
    min_base_q: int | None = None,
    prior_q: int | None = None,
    max_loci: int | None = None,
    long_homopolymer: int | None = None,
    location_bin_size: int | None = None,
    probability: float | None = None,
    progress_step_interval: int | None = None,
    interval_iterator: bool | None = None,
    file_extension: str | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """CollectSamErrorMetrics: error rates of the bases of a coordinate-sorted BAM against
    the reference, one file per ERROR_METRICS directive at
    OUTPUT.<error>_by_<stratifiers> plus FILE_EXTENSION (the 26 defaults without
    ERROR_METRICS); Python returns one row per file, its path and its rows."""

def bait_designer(
    targets: _Path,
    design_name: str,
    reference_sequence: _Path,
    *,
    output_directory: _Path | None = None,
    left_primer: str | None = None,
    right_primer: str | None = None,
    design_strategy: str | None = None,
    bait_size: int | None = None,
    minimum_baits_per_target: int | None = None,
    bait_offset: int | None = None,
    padding: int | None = None,
    repeat_tolerance: int | None = None,
    pool_size: int | None = None,
    fill_pools: bool | None = None,
    design_on_target_strand: bool | None = None,
    merge_nearby_targets: bool | None = None,
    output_agilent_files: bool | None = None,
) -> Rows[dict[str, Any]]:
    """BaitDesigner: designs baits for hybrid selection over the targets of an interval
    list against the reference and writes DESIGN_NAME.targets.interval_list,
    .baits.interval_list, .design_parameters.txt, .design.fasta and the pool files into
    OUTPUT_DIRECTORY (default DESIGN_NAME). Returns one row: TARGET_TERRITORY,
    TARGET_COUNT, BAIT_TERRITORY, BAIT_COUNT, BAIT_TARGET_TERRITORY_INTERSECTION,
    ZERO_BAIT_TARGETS and DESIGN_EFFICIENCY."""

def collect_quality_yield_metrics_flow(
    input: _Path,
    *,
    include_bq_histogram: bool | None = None,
    include_secondary_alignments: bool | None = None,
    include_supplemental_alignments: bool | None = None,
    flow_ignore_t0_tag: bool | None = None,
    flow_fill_empty_bins_value: float | None = None,
    stop_after: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
    assume_sorted: bool | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CollectQualityYieldMetricsFlow: one row of read and flow totals of a flow-based
    (Ultima, LS454) BAM: PF flows, flows at flow quality 20 and 30, and the yield;
    INCLUDE_BQ_HISTOGRAM adds the flow quality histogram and the per-cycle quality
    statistics. Best effort (tier D)."""

def collect_illumina_lane_metrics(
    run_directory: _Path,
    output_directory: _Path,
    output_prefix: str,
    *,
    read_structure: str | None = None,
    file_extension: str | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """CollectIlluminaLaneMetrics: reads the InterOp tile metrics of an Illumina run folder
    and writes OUTPUT_PREFIX.illumina_lane_metrics (one row per lane: CLUSTER_DENSITY,
    LANE) and OUTPUT_PREFIX.illumina_phasing_metrics (per lane and template read: LANE,
    TYPE_NAME, PHASING_APPLIED, PREPHASING_APPLIED) into OUTPUT_DIRECTORY; returns each
    file with its rows."""

def check_illumina_directory(
    basecalls_dir: _Path,
    read_structure: str,
    lanes: int | Sequence[int],
    *,
    tile_numbers: int | Sequence[int] | None = None,
    data_types: str | Sequence[str] | None = None,
    fake_files: bool | None = None,
    link_locs: bool | None = None,
    verbosity: str | None = None,
) -> Rows[dict[str, Any]]:
    """CheckIlluminaDirectory: checks that the files of an Illumina BaseCalls directory are
    present and non-empty for each of LANES, as Picard's CheckIlluminaDirectory does:
    the log lines on standard error, ./errors.count and exit 1 on a failed check;
    returns one row per lane (LANE, ERRORS)."""

def collect_hi_seq_x_pf_fail_metrics(
    basecalls_dir: _Path,
    lane: int,
    *,
    output: _Path,
    prob_explicit_reads: float | None = None,
    num_processors: int | None = None,
    n_cycles: int | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """CollectHiSeqXPfFailMetrics: classifies the clusters of one lane of an Illumina
    BaseCalls directory that failed the filter (read 0 of 24T: EMPTY, POLYCLONAL,
    MISALIGNED, UNKNOWN) and writes OUTPUT.pffail_summary_metrics (the All row, then one
    row per tile) and, with PROB_EXPLICIT_READS above 0, OUTPUT.pffail_detailed_metrics
    (one row per sampled cluster); returns each file with its rows. A tile that fails
    while it is read gives exit 4 and no file."""

def extract_illumina_barcodes(
    basecalls_dir: _Path,
    lane: int | Sequence[int],
    read_structure: str,
    *,
    barcode_file: _Path | None = None,
    barcode: str | Sequence[str] | None = None,
    output: _Path | None = None,
    output_dir: _Path | None = None,
    max_mismatches: int | None = None,
    min_mismatch_delta: int | None = None,
    max_no_calls: int | None = None,
    minimum_base_quality: int | None = None,
    compress_outputs: bool | None = None,
    num_processors: int | None = None,
    distance_mode: str | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """ExtractIlluminaBarcodes: matches the barcode reads of every cluster of the given
    lanes of an Illumina BaseCalls directory against BARCODE or BARCODE_FILE, writes one
    s_<lane>_<tile>_barcode.txt per tile into OUTPUT_DIR and METRICS_FILE (one
    BarcodeMetric row per barcode, then the no-match row); returns the rows. A tile that
    fails while it is read gives exit 4 and no file."""

def collect_illumina_basecalling_metrics(
    basecalls_dir: _Path,
    lane: int,
    read_structure: str,
    *,
    barcodes_dir: _Path | None = None,
    input: _Path | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """CollectIlluminaBasecallingMetrics: counts the clusters and PF clusters of one lane
    of an Illumina BaseCalls directory per barcode of the s_<lane>_<tile>_barcode.txt
    files (with INPUT, the barcode list) and for the lane, with their per-tile means and
    SDs; writes OUTPUT (one IlluminaBasecallingMetrics row per barcode, then the lane
    row) and returns the rows."""

def illumina_basecalls_to_fastq(
    basecalls_dir: _Path,
    lane: int | Sequence[int],
    read_structure: str,
    run_barcode: str,
    *,
    barcodes_dir: _Path | None = None,
    output_prefix: _Path | None = None,
    multiplex_params: _Path | None = None,
    machine_name: str | None = None,
    flowcell_barcode: str | None = None,
    read_name_format: str | None = None,
    compress_outputs: bool | None = None,
    adapters_to_check: str | Sequence[str] | None = None,
    five_prime_adapter: str | None = None,
    three_prime_adapter: str | None = None,
    trimming_quality: int | None = None,
    min_trimmed_length: int | None = None,
    num_processors: int | None = None,
    first_tile: int | None = None,
    tile_limit: int | None = None,
    apply_eamss_filter: bool | None = None,
    sort: bool | None = None,
    max_reads_in_ram_per_tile: int | None = None,
    max_records_in_ram: int | None = None,
    include_non_pf_reads: bool | None = None,
    ignore_unexpected_barcodes: bool | None = None,
    match_barcodes_inline: bool | None = None,
    metrics_file: _Path | None = None,
    input_params_file: _Path | None = None,
    distance_mode: str | None = None,
    max_mismatches: int | None = None,
    min_mismatch_delta: int | None = None,
    max_no_calls: int | None = None,
    minimum_base_quality: int | None = None,
    compression_level: int | None = None,
    create_md5_file: bool | None = None,
    tmp_dir: _Path | Sequence[_Path] | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """IlluminaBasecallsToFastq: no rows; reads an Illumina BaseCalls directory for one or
    more lanes and writes FASTQ files per template ({prefix}.{n}.fastq[.gz]), sample
    barcode ({prefix}.barcode_{n}.fastq[.gz]) and molecular index
    ({prefix}.index_{n}.fastq[.gz]) read, either for OUTPUT_PREFIX or demultiplexed by
    MULTIPLEX_PARAMS."""

def illumina_basecalls_to_sam(
    basecalls_dir: _Path,
    lane: int | Sequence[int],
    read_structure: str,
    run_barcode: str,
    *,
    barcodes_dir: _Path | None = None,
    output: _Path | None = None,
    sample_alias: str | None = None,
    read_group_id: str | None = None,
    library_name: str | None = None,
    sequencing_center: str | None = None,
    run_start_date: str | None = None,
    platform: str | None = None,
    include_bc_in_rg_tag: bool | None = None,
    barcode_params: _Path | None = None,
    library_params: _Path | None = None,
    adapters_to_check: str | Sequence[str] | None = None,
    five_prime_adapter: str | None = None,
    three_prime_adapter: str | None = None,
    num_processors: int | None = None,
    first_tile: int | None = None,
    tile_limit: int | None = None,
    process_single_tile: int | None = None,
    apply_eamss_filter: bool | None = None,
    max_reads_in_ram_per_tile: int | None = None,
    max_records_in_ram: int | None = None,
    include_non_pf_reads: bool | None = None,
    ignore_unexpected_barcodes: bool | None = None,
    molecular_index_tag: str | None = None,
    molecular_index_base_quality_tag: str | None = None,
    tag_per_molecular_index: str | Sequence[str] | None = None,
    barcode_population_strategy: str | None = None,
    include_barcode_quality: bool | None = None,
    sort: bool | None = None,
    match_barcodes_inline: bool | None = None,
    metrics_file: _Path | None = None,
    input_params_file: _Path | None = None,
    distance_mode: str | None = None,
    max_mismatches: int | None = None,
    min_mismatch_delta: int | None = None,
    max_no_calls: int | None = None,
    minimum_base_quality: int | None = None,
    compression_level: int | None = None,
    create_md5_file: bool | None = None,
    create_index: bool | None = None,
    reference_sequence: _Path | None = None,
    tmp_dir: _Path | Sequence[_Path] | None = None,
    validation_stringency: str | None = None,
) -> Rows[dict[str, Any]]:
    """IlluminaBasecallsToSam: no rows; reads an Illumina BaseCalls directory for one or
    more lanes and writes unaligned SAM, BAM or CRAM files for OUTPUT or demultiplexed
    by LIBRARY_PARAMS / BARCODE_PARAMS, with @RG headers, XN/BC/QT/RX/QX tags and XT
    adapter marks."""

def bpm_to_normalization_manifest_csv(
    input: _Path,
    *,
    cluster_file: _Path,
    output: _Path,
) -> Rows[dict[str, Any]]:
    """BpmToNormalizationManifestCsv: converts an Illumina Bead Pool Manifest (.bpm) and
    cluster file (.egt) into an Illumina normalization manifest (.bpm.csv) with GenTrain
    scores and normalization IDs, as Picard's BpmToNormalizationManifestCsv does. Best
    effort (tier D)."""

def compare_gtc_files(
    input: _Paths,
    *,
    illumina_bead_pool_manifest_file: _Path,
) -> Rows[dict[str, Any]]:
    """CompareGtcFiles: compares two Illumina GTC files on the same BPM chip manifest,
    ignoring variable dates and sample metadata and comparing float arrays to 3 decimal
    places, as Picard's CompareGtcFiles does: exits 1 when they differ. Best effort
    (tier D)."""

def create_extended_illumina_manifest(
    input: _Path,
    *,
    output: _Path,
    report_file: _Path,
    bad_assays_file: _Path | None = None,
    flag_duplicates: bool | None = None,
    cluster_file: _Path | None = None,
    dbsnp_file: _Path | None = None,
    reference_sequence: _Path,
    target_build: str | None = None,
    supported_build: str | Sequence[str] | None = None,
    supported_reference_file: _Path | Sequence[_Path] | None = None,
    supported_chain_file: _Path | Sequence[_Path] | None = None,
) -> Rows[dict[str, Any]]:
    """CreateExtendedIlluminaManifest: creates an Extended Illumina Manifest
    (.extended.csv), summary report, and optional bad-assays file from a standard
    Illumina text manifest (.csv) for use by GtcToVcf, as Picard's
    CreateExtendedIlluminaManifest does. Best effort (tier D)."""

def gtc_to_vcf(
    input: _Path,
    *,
    output: _Path,
    extended_illumina_manifest: _Path,
    cluster_file: _Path,
    illumina_bead_pool_manifest_file: _Path,
    reference_sequence: _Path,
    sample_alias: str,
    expected_gender: str | None = None,
    pipeline_version: str | None = None,
    analysis_version_number: int | None = None,
    gender_gtc: _Path | None = None,
    fingerprint_genotypes_vcf_file: _Path | None = None,
    do_not_allow_calls_on_zeroed_out_assays: bool | None = None,
    compression_level: int | None = None,
    create_index: bool | None = None,
    create_md5_file: bool | None = None,
) -> Rows[dict[str, Any]]:
    """GtcToVcf: converts an Illumina GTC file into a sorted VCF/VCF.GZ/BCF using an
    Extended Illumina Manifest (.extended.csv), cluster file (.egt), Bead Pool Manifest
    (.bpm), and GRCh37 reference sequence, as Picard's GtcToVcf does. Best effort (tier
    D)."""

def vcf_to_adpc(
    vcf: _Path | Sequence[_Path],
    output: _Path,
    samples_file: _Path,
    num_markers_file: _Path,
) -> Rows[dict[str, Any]]:
    """VcfToAdpc: converts one or more genotyping-array VCFs into an Illumina adpc.bin
    binary intensity file, a samples file, and a marker-count file, as Picard's
    VcfToAdpc does."""

def collect_fastq_metrics(
    fastq: _Path,
    *,
    fastq2: _Path | None = None,
    output: _Path | None = None,
    overrepresented_output: _Path | None = None,
    tile_quality_output: _Path | None = None,
    adapter_sequence: str | Sequence[str] | None = None,
    adapter_kmer: int | None = None,
    quality_format: str | None = None,
    overrepresented_prefix_length: int | None = None,
    overrepresented_min_pct: float | None = None,
    stop_after: int | None = None,
) -> Rows[dict[str, Any]]:
    """CollectFastqMetrics: single-pass FASTQ quality control: yield, Q20/Q30, GC/N
    content, per-cycle quality and base composition, FastQC cumulative adapter content
    by cycle, overrepresented sequences (capped at 100,000 prefixes), and per-tile
    quality drops (not a Picard tool)."""

def collect_variant_qc_metrics(
    input: _Path,
    *,
    output: _Path | None = None,
    pass_only: bool | None = None,
    sample: str | None = None,
    intervals: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CollectVariantQcMetrics: single-pass VCF/BCF quality control matching bcftools stats
    counts (records, SNPs, MNPs, indels, multiallelics, transitions/transversions,
    indel-length distribution, and per-sample het/hom/missing/DP/GQ; not a Picard tool)."""

def collect_stratified_concordance_metrics(
    truth_vcf: _Path,
    call_vcf: _Path,
    *,
    output: _Path | None = None,
    truth_sample: str | None = None,
    call_sample: str | None = None,
    reference_sequence: _Path | None = None,
    confident_regions: _Path | None = None,
    pass_only: bool | None = None,
    match_genotype: bool | None = None,
    match_mode: str | None = None,
    haplotype_window: int | None = None,
) -> Rows[dict[str, Any]]:
    """CollectStratifiedConcordanceMetrics: benchmarks a call VCF against a truth VCF
    stratified by variant type and indel size bin after parsimonious left-alignment and
    trimming (not a Picard tool)."""

def collect_identity_metrics(
    input: _Path,
    *,
    sites: _Path | None = None,
    build: str | None = None,
    sketch_output: _Path | None = None,
    compare_sketch: _Path | None = None,
    sample_name: str | None = None,
    min_mapping_q: int | None = None,
    min_base_q: int | None = None,
    min_depth: int | None = None,
    stop_after: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
    assume_sorted: bool | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CollectIdentityMetrics: computes sample SNP identity counts over common autosomal
    sites, writes a portable SiteCounts sketch for relatedness checks, and optionally
    compares against another sketch (not a Picard tool)."""

def collect_contamination_metrics(
    input: _Path,
    *,
    sites: _Path | None = None,
    build: str | None = None,
    sample_name: str | None = None,
    min_mapping_q: int | None = None,
    min_base_q: int | None = None,
    min_depth: int | None = None,
    min_sites: int | None = None,
    error_rate: float | None = None,
    stop_after: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
    assume_sorted: bool | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CollectContaminationMetrics: estimates DNA sample contamination (FREEMIX) via
    maximum likelihood over common biallelic SNPs; reports INCOMPLETE under MIN_SITES
    (default 5,000; not a Picard tool)."""

def collect_relatedness_metrics(
    input: _Paths,
    *,
    output: _Path | None = None,
    min_depth: int | None = None,
    min_shared_sites: int | None = None,
) -> Rows[dict[str, Any]]:
    """CollectRelatednessMetrics: computes pairwise KING-robust relatedness,
    IBS0/IBS1/IBS2, concordance, and identity LOD across explicitly listed SiteCounts
    sketch files (never discovers directories or stores state; not a Picard tool)."""

def collect_fragment_metrics(
    input: _Path,
    *,
    end_motif_output: _Path | None = None,
    sample_name: str | None = None,
    include_duplicates: bool | None = None,
    short_min: int | None = None,
    short_max: int | None = None,
    long_min: int | None = None,
    long_max: int | None = None,
    dinuc_min: int | None = None,
    dinuc_max: int | None = None,
    stop_after: int | None = None,
    output: _Path | None = None,
    validation_stringency: str | None = None,
    assume_sorted: bool | None = None,
    reference_sequence: _Path | None = None,
) -> Rows[dict[str, Any]]:
    """CollectFragmentMetrics: computes cfDNA fragmentomics metrics: fragment-length
    distribution (reusing CollectInsertSizeMetrics), short/mononucleosome/dinucleosome
    ratios, and 5' 4-mer end-motif diversity (not a Picard tool)."""

# END registry tools

def alignment_summary(
    path: _Path,
    reference: _Path | None = None,
    max_insert_size: int = 100000,
    expected_pair_orientations: Sequence[str] | None = None,
    adapter_sequences: Sequence[str] | None = None,
    collect_alignment_information: bool = True,
) -> list[AlignmentSummaryMetrics]:
    """CollectAlignmentSummaryMetrics at ALL_READS: one row per CATEGORY."""

def quality_yield(
    path: _Path,
    use_original_qualities: bool = True,
    include_secondary_alignments: bool = False,
    include_supplemental_alignments: bool = False,
    reference: _Path | None = None,
) -> QualityYieldMetrics:
    """CollectQualityYieldMetrics. reference decodes a CRAM."""

def hs_metrics(
    path: _Path,
    bait_intervals: _Paths,
    target_intervals: _Paths,
    reference: _Path | None = None,
    bait_set_name: str | None = None,
    minimum_mapping_quality: int = 20,
    minimum_base_quality: int = 20,
    clip_overlapping_reads: bool = True,
    include_indels: bool = False,
    coverage_cap: int = 200,
    near_distance: int = 250,
    sample_size: int = 10000,
    per_base_coverage: _Path | None = None,
) -> HsMetrics:
    """CollectHsMetrics. Interval files are interval lists or BED.

    per_base_coverage writes Picard's PER_BASE_COVERAGE file there.
    """

_Strand = Literal["NONE", "FIRST_READ_TRANSCRIPTION_STRAND", "SECOND_READ_TRANSCRIPTION_STRAND"]
_OldMetric = Literal["quality_yield", "alignment_summary", "insert_size", "hs_metrics"]

@overload
def collect(
    path: _Path,
    metrics: Sequence[_OldMetric] | None = None,
    reference: _Path | None = None,
    hs: Sequence[tuple[_Paths, _Paths]] | None = None,
    output_prefix: _Path | None = None,
    threads: int | None = None,
    hs_per_base: bool = False,
) -> dict[str, Any]:
    """Several metrics in one pass over the BAM.

    Keys are the metric names; values are what the single-metric functions
    return, and a list of HsMetrics for "hs_metrics".
    """

@overload
def collect(
    path: _Path,
    metrics: Sequence[_CollectorVerb],
    reference: _Path | None = None,
    hs: tuple[_Path, _Path] | Sequence[tuple[_Path, _Path]] | None = None,
    *,
    output: _Path | None = None,
    threads: int | None = None,
    panel: _Path | None = None,
    ref_flat: _Path | None = None,
    strand: _Strand | None = None,
    ribosomal_intervals: _Path | None = None,
) -> Run[None]:
    """The collectors qc runs for verb names (insert-size, gc-bias, hs-metrics, ...),
    on one read, files under output (default ./<bam stem>). Taken when a metric
    name holds a dash or a keyword after * is given."""

@overload
def collect(
    path: _Path,
    metrics: Sequence[str] | None = None,
    reference: _Path | None = None,
    hs: tuple[_Path, _Path] | Sequence[tuple[_Path, _Path]] | None = None,
    *,
    output: _Path,
    threads: int | None = None,
    panel: _Path | None = None,
    ref_flat: _Path | None = None,
    strand: _Strand | None = None,
    ribosomal_intervals: _Path | None = None,
) -> Run[None]: ...

@overload
def collect(
    path: _Path,
    metrics: Sequence[str] | None = None,
    reference: _Path | None = None,
    hs: tuple[_Path, _Path] | Sequence[tuple[_Paths, _Paths]] | None = None,
    output_prefix: _Path | None = None,
    threads: int | None = None,
    hs_per_base: bool = False,
    *,
    output: _Path | None = None,
    panel: _Path | None = None,
    ref_flat: _Path | None = None,
    strand: _Strand | None = None,
    ribosomal_intervals: _Path | None = None,
) -> dict[str, Any] | Run[None]:
    """Names held in a variable of type list[str]: the form follows the names at run time."""

# BEGIN verbs: generated from crates/cli/src/python.rs (UPDATE_PYI=1 cargo test -p bammetrics-cli python_stubs)
# Keywords are the command's long flags in snake case; None leaves an option at the command's default.

# The metric names with a dash: collect(metrics=[...]) given one runs the collectors as qc does.
_CollectorVerb = Literal[
    "quality-yield",
    "alignment-summary",
    "insert-size",
    "duplicate-metrics",
    "hs-metrics",
    "gc-bias",
    "rna-seq",
    "sex-check",
    "coverage-gaps",
    "mt-copy-number",
    "adapter-content",
]

def qc(
    bam: _Path,
    *,
    output: _Path | None = None,
    reference: _Path | None = None,
    preset: str | None = "generic",
    hs: tuple[_Path, _Path] | Sequence[tuple[_Path, _Path]] | None = None,
    panel: _Path | None = None,
    ref_flat: _Path | None = None,
    strand: Literal["NONE", "FIRST_READ_TRANSCRIPTION_STRAND", "SECOND_READ_TRANSCRIPTION_STRAND"] | None = None,
    ribosomal_intervals: _Path | None = None,
    sex: Literal["male", "female"] | None = None,
    sample: str | None = None,
    fail_on: Literal["warn", "fail"] | None = None,
    resume: bool = False,
    force: bool = False,
    threads: int | None = None,
    validation_stringency: Literal["STRICT", "LENIENT", "SILENT"] | None = None,
    also: Literal["json", "jsonl", "tsv", "csv", "parquet", "xlsx", "docx", "sql", "markdown", "junit", "multiqc"] | Sequence[Literal["json", "jsonl", "tsv", "csv", "parquet", "xlsx", "docx", "sql", "markdown", "junit", "multiqc"]] | None = None,
    all_plots: bool = False,
    date: str | None = None,
    report: bool | Literal["html", "pdf"] | Sequence[Literal["html", "pdf"]] = True,
    pdf_font: _Path | None = None,
    page_size: Literal["a4", "letter"] | None = None,
) -> Run[Verdict]:
    """bammetrics qc: the collectors the preset needs on one read of the BAM, the verdict
    and the page, the files the command writes. report=False leaves out the report,
    report="pdf" writes PREFIX.report.pdf in place of PREFIX.report.html,
    report=["html", "pdf"] both (the PDF needs a module built with the feature pdf). A
    failed verdict is a value; VerdictError only when fail_on is given and reached. An
    incomplete verdict returns the Run (its exit_code is 11). A failed collector raises
    InputError (its .run holds the rest)."""

def check(
    inputs: _Path | Sequence[_Path],
    *,
    preset: str | None = "generic",
    fail_on: Literal["warn", "fail"] | None = "fail",
) -> Verdict | list[Verdict]:
    """bammetrics check: verdicts from directories of metrics files, verdict.json files or
    qc prefixes. One path with one sample gives a Verdict, else a list. VerdictError
    when a verdict reaches fail_on (fail_on=None never raises). An incomplete verdict is
    returned (its exit_code(fail_on) is 11)."""

def report(
    dirs: _Path | Sequence[_Path],
    *,
    preset: str | None = "generic",
    output: _Path | None = None,
    all_plots: bool = False,
    date: str | None = None,
    pdf: bool = False,
    pdf_only: bool = False,
    cohort: bool = False,
    pdf_font: _Path | None = None,
    page_size: Literal["a4", "letter"] | None = None,
) -> list[str]:
    """bammetrics report: SAMPLE.verdict.json and SAMPLE.report.html per sample and
    index.html, under output (default: the one directory given); pdf=True adds
    SAMPLE.report.pdf, pdf_only=True writes the verdicts and the PDFs alone (the PDF
    needs a module built with the feature pdf). Returns the paths written."""

def doctor(
    path: _Path,
    *,
    reference: _Path | None = None,
    records: int | None = None,
    check_md5: bool = False,
    expect_build: str | None = None,
    expect_sex: Literal["male", "female"] | None = None,
    sample_sheet: _Path | None = None,
    sample: str | None = None,
    fail_on: Literal["warn", "fail"] | None = "fail",
    threads: int | None = None,
) -> Doctor:
    """bammetrics doctor: a pre-flight check of one BAM, CRAM or SAM file (its header, its
    end-of-file marker, its first records). Returns a Doctor: .checks, one DoctorCheck
    per check with status pass, warn, fail or skip, .status, the worst, and .exit_code
    under fail_on. A failed check is a value, never an exception; InputError when the
    file cannot be opened."""

# The steps of chain(): each tool verb that can be a step, in snake case, and write.
_StepVerb = Literal[
    "insert_size",
    "alignment_summary",
    "quality_yield",
    "hs_metrics",
    "gc_bias",
    "quality_score_distribution",
    "mean_quality_by_cycle",
    "base_distribution_by_cycle",
    "duplicate_metrics",
    "library_complexity",
    "multiple_metrics",
    "wgs",
    "raw_wgs",
    "wgs_with_non_zero_coverage",
    "targeted_pcr",
    "rna_seq",
    "variant_calling",
    "genotype_concordance",
    "mark_duplicates",
    "sequencing_artifact",
    "oxo_g",
    "coverage_gaps",
    "sex_check",
    "bam_index_stats",
    "check_duplicate_marking",
    "jumping_library",
    "view_sam",
    "sort_sam",
    "mt_copy_number",
    "exon_coverage",
    "adapter_content",
    "duplicate_by_tile",
    "telomere",
    "index_depth",
    "add_comments_to_bam",
    "replace_sam_header",
    "add_o_a_tag",
    "clean_sam",
    "set_nm_md_and_uq_tags",
    "set_nm_and_uq_tags",
    "add_or_replace_read_groups",
    "revert_original_base_qualities_and_add_mate_cigar",
    "revert_sam",
    "mark_illumina_adapters",
    "mark_duplicates_with_mate_cigar",
    "simple_mark_duplicates_with_mate_cigar",
    "umi_aware_mark_duplicates_with_mate_cigar",
    "independent_replicate",
    "check_fingerprint",
    "crosscheck_fingerprints",
    "crosscheck_read_group_fingerprints",
    "extract_fingerprint",
    "identify_contaminant",
    "calculate_fingerprint",
    "split_sam_by_library",
    "split_sam_by_number_of_reads",
    "gather_bam_files",
    "calculate_read_group_checksum",
    "quality_yield_s_n_v_q",
    "umi_prevalence",
    "rrbs",
    "merge_sam_files",
    "reorder_sam",
    "fix_mate_information",
    "filter_sam_reads",
    "downsample_sam",
    "position_based_downsample_sam",
    "split_vcfs",
    "make_sites_only_vcf",
    "update_vcf_sequence_dictionary",
    "rename_sample_in_vcf",
    "filter_vcf",
    "fix_vcf_header",
    "sort_vcf",
    "liftover_vcf",
    "find_mendelian_violations",
    "merge_ped_into_vcf",
    "fastq_to_sam",
    "sam_to_fastq",
    "sam_to_fastq_with_tags",
    "sam_error",
    "quality_yield_flow",
    "identity",
    "contamination",
    "fragment",
    "write",
    "qc",
]

def step(verb: _StepVerb | str, /, **options: Any) -> Step:
    """One step of chain(): a tool verb in snake case (insert_size), its Picard class, or
    write. The keywords are those of the tool's function (minimum_pct=0.1) without its
    input, plus output (the step's own file, or prefix for a tool that writes several),
    format, panel on hs_metrics (baits and targets in one file), and as_ and keep on a
    transform (the name of the stream it leaves; keep=True writes it as
    PREFIX.STREAM.bam). write takes output, index, md5, compression_level and
    output_format ("bam" or "sam"). qc, the last step, takes preset, report, also,
    fail_on, panel, ref_flat, strand, ribosomal_intervals, sex, all_plots, date,
    pdf_font and page_size. An unknown verb or keyword raises UsageError here, with the
    closest name; so does a float that is NaN or infinite, and a list of texts with an
    item that is not a str."""

@overload
def chain(
    source: _Path | None = None,
    steps: Step | str | Sequence[Step | str] | None = None,
    *,
    output: _Path | None = None,
    reference: _Path | None = None,
    threads: int | None = None,
    tmp_dir: _Path | None = None,
    format: str | Sequence[str] | None = None,
    also: str | Sequence[str] | None = None,
    sample: str | None = None,
    sort_memory: str | None = None,
    force_space: bool | None = None,
    validation_stringency: str | None = None,
    resume: bool | None = None,
    plan: _Path | None = None,
    recipe: str | None = None,
    config: bool = True,
    dry_run: Literal[False] = False,
) -> Run[None]:
    """bammetrics chain: several steps on one BAM in one process, the records handed from
    step to step in memory. steps holds verb names (insert_size) or step(...) objects,
    in order: mark_duplicates and sort_sam are transforms, a one-pass tool is a tap on
    the records of its position, write writes them as a BAM, or as SAM text for a .sam
    name or output_format "sam". plan names a TOML plan file in place of steps; a
    keyword given replaces the file's. Returns a Run: files, metrics (keyed by verb,
    STREAM.verb in front of a transform) and stages (one Stage per step). dry_run=True
    returns the plan text and runs nothing. resume=True skips the steps
    PREFIX.manifest.json proves done. A failed step raises InputError after the other
    steps wrote their files (its .run holds the Run). output ending in .bam on a chain
    with a transform and no write step adds write OUTPUT with its index and names the
    metrics files from OUTPUT without .bam. recipe names a recipe in place of steps.
    config=False leaves the user config file unread."""
@overload
def chain(
    source: _Path | None = None,
    steps: Step | str | Sequence[Step | str] | None = None,
    *,
    output: _Path | None = None,
    reference: _Path | None = None,
    threads: int | None = None,
    tmp_dir: _Path | None = None,
    format: str | Sequence[str] | None = None,
    also: str | Sequence[str] | None = None,
    sample: str | None = None,
    sort_memory: str | None = None,
    force_space: bool | None = None,
    validation_stringency: str | None = None,
    resume: bool | None = None,
    plan: _Path | None = None,
    recipe: str | None = None,
    config: bool = True,
    dry_run: Literal[True],
) -> str: ...
@overload
def chain(
    source: _Path | None = None,
    steps: Step | str | Sequence[Step | str] | None = None,
    *,
    output: _Path | None = None,
    reference: _Path | None = None,
    threads: int | None = None,
    tmp_dir: _Path | None = None,
    format: str | Sequence[str] | None = None,
    also: str | Sequence[str] | None = None,
    sample: str | None = None,
    sort_memory: str | None = None,
    force_space: bool | None = None,
    validation_stringency: str | None = None,
    resume: bool | None = None,
    plan: _Path | None = None,
    recipe: str | None = None,
    config: bool = True,
    dry_run: bool,
) -> Run[None] | str: ...

def recipe(
    name: str,
    source: _Path | None = None,
    *,
    set: dict[str, Any] | None = None,
    qc: Step | bool | None = None,
    config: bool = True,
    dry_run: bool = False,
    **options: Any,
) -> Run[None] | str:
    """bammetrics recipe: run the named chain name (prep, qc-only, downsample, or one of
    yours; bammetrics recipes lists them) on source, as bammetrics NAME BAM does. set
    holds STEP.option values ({"downsample-sam.probability": 0.1}); each replaces the
    recipe's value of that option. qc=True or qc=step("qc", preset=...) adds qc as the
    last step: the verdict and the report over the recipe's metrics. The keywords are
    those of chain() (resume=True skips the steps the manifest proves done). Returns the
    Run of chain(), or the plan text with dry_run=True."""

# END verbs
