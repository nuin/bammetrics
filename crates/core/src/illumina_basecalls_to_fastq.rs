//! `IlluminaBasecallsToFastq`, mirroring Picard 3.5.0
//! (`picard.illumina.IlluminaBasecallsToFastq` over `ExtractBarcodesProgram`,
//! `BasecallsConverter`, `SortedBasecallsConverter` and
//! `UnsortedBasecallsConverter`).
//!
//! Reads an Illumina `BASECALLS_DIR` (BCL or CBCL) for one or more `LANE`s and
//! writes one FASTQ (or `.fastq.gz` with `COMPRESS_OUTPUTS`) per template
//! (`{prefix}.{i}.fastq`), sample barcode (`{prefix}.barcode_{i}.fastq`) and
//! molecular index (`{prefix}.index_{i}.fastq`) read, either for a single
//! `OUTPUT_PREFIX` or demultiplexed across every row of `MULTIPLEX_PARAMS`.
//!
//! Every output file is planned before the first tile is read and staged via
//! bounded-open-file writers ([`crate::sam_to_fastq::writers::Files`]), then
//! renamed into place as one set on completion so a failed run leaves no files
//! and 96+ barcode runs stay well under file-descriptor and memory limits.

use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};

use crate::adapter_clip::AdapterMarker;
use crate::error::{Error, Result};
use crate::extract_illumina_barcodes::{
    Barcode, assert_directory_is_writable, given, int, int_or, pool_size_of,
};
use crate::fastq::FastqRecord;
use crate::illumina::barcode_params::TabbedFile;
use crate::illumina::basecalls_converter::{
    BasecallsConfig, BasecallsPlan, InlineMatcher, OwnedCluster, ReadNameEncoder, ReadNameFormat,
    find_quality_trim_point, parse_adapters, parse_inline_barcodes,
};
use crate::illumina::matcher::{DistanceMode, MatchOptions};
use crate::illumina::read_structure::{Kind, ReadStructure};
use crate::illumina::{absolute, assert_directory_is_readable, assert_readable, named, picard};
use crate::metric::ToolOutput;
use crate::registry::{self, Invocation, Opt, Tool};
use crate::sam_to_fastq::writers::Files;
use crate::split_sam::MAX_FILES;

pub const TOOL: Tool = Tool {
    name: "IlluminaBasecallsToFastq",
    summary: "no rows; reads an Illumina BaseCalls directory for one or more lanes and writes \
              FASTQ files per template ({prefix}.{n}.fastq[.gz]), sample barcode \
              ({prefix}.barcode_{n}.fastq[.gz]) and molecular index ({prefix}.index_{n}.fastq[.gz]) \
              read, either for OUTPUT_PREFIX or demultiplexed by MULTIPLEX_PARAMS.",
    options: &[
        Opt::path(
            &["BASECALLS_DIR", "B"],
            "The BaseCalls directory of the run folder (Data/Intensities/BaseCalls).",
        )
        .required(),
        Opt::path(
            &["BARCODES_DIR", "BCD"],
            "Directory holding s_<lane>_<tile>_barcode.txt files (default BASECALLS_DIR).",
        ),
        Opt::int(
            &["LANE", "L"],
            "A lane to read; repeat to combine lanes into the same output files.",
        )
        .repeated()
        .required(),
        Opt::text(
            &["READ_STRUCTURE", "RS"],
            "The read structure (e.g. 25T8B25T): T template, B barcode, M molecular index, S skip.",
        )
        .required(),
        Opt::path(
            &["OUTPUT_PREFIX", "O"],
            "Prefix for output FASTQ files (non-demultiplexed run); mutex with MULTIPLEX_PARAMS.",
        )
        .written(),
        Opt::path(
            &["MULTIPLEX_PARAMS"],
            "Tab-separated file with OUTPUT_PREFIX and BARCODE_1..BARCODE_X columns; mutex with \
             OUTPUT_PREFIX.",
        ),
        Opt::text(&["RUN_BARCODE"], "Run barcode prefixed to read names.").required(),
        Opt::text(
            &["MACHINE_NAME"],
            "Sequencer name; required when READ_NAME_FORMAT=CASAVA_1_8.",
        ),
        Opt::text(
            &["FLOWCELL_BARCODE"],
            "Flowcell barcode; required when READ_NAME_FORMAT=CASAVA_1_8.",
        ),
        Opt::text(
            &["READ_NAME_FORMAT"],
            "Read name format: CASAVA_1_8 (default) or ILLUMINA.",
        ),
        Opt::bool(
            &["COMPRESS_OUTPUTS", "GZIP"],
            "Write gzip-compressed .fastq.gz files (default false).",
        ),
        Opt::text(
            &["ADAPTERS_TO_CHECK"],
            "Standard Illumina adapter pairs to trim from template reads (default none).",
        )
        .repeated(),
        Opt::text(
            &["FIVE_PRIME_ADAPTER"],
            "Custom 5' adapter sequence (requires THREE_PRIME_ADAPTER).",
        ),
        Opt::text(
            &["THREE_PRIME_ADAPTER"],
            "Custom 3' adapter sequence (requires FIVE_PRIME_ADAPTER).",
        ),
        Opt::int(
            &["TRIMMING_QUALITY"],
            "3'-end BWA quality trimming threshold for template reads (default none).",
        ),
        Opt::int(
            &["MIN_TRIMMED_LENGTH"],
            "Minimum length kept after quality or adapter trimming (default 20).",
        ),
        Opt::int(
            &["NUM_PROCESSORS"],
            "Threads (default 0 = available cores; negative = cores + value).",
        ),
        Opt::int(&["FIRST_TILE"], "First tile to process (debugging)."),
        Opt::int(
            &["TILE_LIMIT"],
            "Maximum number of tiles to process (debugging).",
        ),
        Opt::bool(
            &["APPLY_EAMSS_FILTER"],
            "Apply EAMSS low-quality end masking on BCL reads (default true).",
        ),
        Opt::ignored_bool(&["FORCE_GC"], "JVM GC hint, unused in native code"),
        Opt::bool(
            &["SORT"],
            "Sort output records by read name within each tile (default true).",
        ),
        Opt::int(
            &["MAX_READS_IN_RAM_PER_TILE"],
            "Deprecated alias for MAX_RECORDS_IN_RAM (default -1).",
        ),
        Opt::int(
            &["MAX_RECORDS_IN_RAM"],
            "Records held in RAM per tile (default 500000).",
        ),
        Opt::bool(
            &["INCLUDE_NON_PF_READS", "NONPF"],
            "Include reads failing the Illumina PF filter (default true).",
        ),
        Opt::bool(
            &[
                "IGNORE_UNEXPECTED_BARCODES",
                "INGORE_UNEXPECTED",
                "IGNORE_UNEXPECTED",
            ],
            "Ignore reads whose barcode is absent from MULTIPLEX_PARAMS (default false).",
        ),
        Opt::bool(
            &["MATCH_BARCODES_INLINE"],
            "Match sample barcodes on the fly instead of reading _barcode.txt files (default false).",
        ),
        Opt::path(
            &["METRICS_FILE", "M"],
            "Barcode metrics file written when MATCH_BARCODES_INLINE=true.",
        )
        .written(),
        Opt::path(
            &["INPUT_PARAMS_FILE"],
            "Input parameters file (defaults to MULTIPLEX_PARAMS).",
        ),
        Opt::text(
            &["DISTANCE_MODE"],
            "Inline barcode distance metric: HAMMING (default), LENIENT_HAMMING or FREE.",
        ),
        Opt::int(
            &["MAX_MISMATCHES"],
            "Most mismatches for an inline barcode match (default 1).",
        ),
        Opt::int(
            &["MIN_MISMATCH_DELTA"],
            "Fewest more mismatches for second-best inline barcode (default 1).",
        ),
        Opt::int(
            &["MAX_NO_CALLS"],
            "Most no-calls for an inline barcode match (default 2).",
        ),
        Opt::int(
            &["MINIMUM_BASE_QUALITY", "Q"],
            "Minimum base quality for inline barcode matching (default 0).",
        ),
        Opt::ignored_int(
            &["MINIMUM_QUALITY"],
            "Picard fixes the BCL quality floor at 2 before parsing options",
        ),
        Opt::int(
            &["COMPRESSION_LEVEL"],
            "Gzip compression level 0..=9 (default 5).",
        ),
        Opt::bool(
            &["CREATE_MD5_FILE"],
            "Write an .md5 file beside every output FASTQ (default false).",
        ),
        Opt::path(&["TMP_DIR"], "Temporary directory (accepted for parity).").repeated(),
        Opt::rejected(&["INPUT", "I"]),
        Opt::rejected(&["OUTPUT"]),
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
        registry::REFERENCE_NOT_DECODED,
    ],
    run: run_tool,
    collector: None,
    status: None,
};

/// Parsed options of `IlluminaBasecallsToFastq`.
#[derive(Clone, Debug)]
pub struct Options {
    pub basecalls_dir: PathBuf,
    pub barcodes_dir: Option<PathBuf>,
    pub lanes: Vec<i32>,
    pub read_structure: ReadStructure,
    pub output_prefix: Option<PathBuf>,
    pub multiplex_params: Option<PathBuf>,
    pub run_barcode: String,
    pub machine_name: Option<String>,
    pub flowcell_barcode: Option<String>,
    pub read_name_format: ReadNameFormat,
    pub compress_outputs: bool,
    pub adapters_to_check: Vec<String>,
    pub five_prime_adapter: Option<String>,
    pub three_prime_adapter: Option<String>,
    pub trimming_quality: Option<i32>,
    pub min_trimmed_length: i32,
    pub num_processors: i32,
    pub first_tile: Option<i32>,
    pub tile_limit: Option<i32>,
    pub apply_eamss_filter: bool,
    pub sort: bool,
    pub include_non_pf_reads: bool,
    pub ignore_unexpected_barcodes: bool,
    pub match_barcodes_inline: bool,
    pub metrics_file: Option<PathBuf>,
    pub input_params_file: Option<PathBuf>,
    pub matching: MatchOptions,
    pub compression_level: u32,
    pub create_md5_file: bool,
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let basecalls_dir = inv
            .get("BASECALLS_DIR")
            .filter(|v| *v != "null")
            .map(PathBuf::from)
            .ok_or_else(|| Error::Usage("BASECALLS_DIR is required".to_owned()))?;
        let barcodes_dir = inv
            .get("BARCODES_DIR")
            .filter(|v| *v != "null")
            .map(PathBuf::from);
        let lanes = inv.list("LANE", Vec::new(), |v| int("LANE", v))?;
        if lanes.is_empty() {
            return Err(Error::Usage("LANE is required".to_owned()));
        }
        let rs_text = inv
            .get("READ_STRUCTURE")
            .filter(|v| *v != "null")
            .ok_or_else(|| Error::Usage("READ_STRUCTURE is required".to_owned()))?;
        let output_prefix = inv
            .get("OUTPUT_PREFIX")
            .filter(|v| *v != "null")
            .map(PathBuf::from);
        let multiplex_params = inv
            .get("MULTIPLEX_PARAMS")
            .filter(|v| *v != "null")
            .map(PathBuf::from);
        if output_prefix.is_some() && multiplex_params.is_some() {
            return Err(Error::Usage(
                "ERROR: Option 'OUTPUT_PREFIX' cannot be used in conjunction with option(s) MULTIPLEX_PARAMS"
                    .to_owned(),
            ));
        }
        if output_prefix.is_none() && multiplex_params.is_none() {
            return Err(Error::Usage(
                "ERROR: Option 'OUTPUT_PREFIX' is required unless any of [MULTIPLEX_PARAMS] are specified."
                    .to_owned(),
            ));
        }
        let run_barcode = inv
            .get("RUN_BARCODE")
            .filter(|v| *v != "null")
            .map(str::to_owned)
            .ok_or_else(|| Error::Usage("RUN_BARCODE is required".to_owned()))?;
        let machine_name = inv
            .get("MACHINE_NAME")
            .filter(|v| *v != "null")
            .map(str::to_owned);
        let flowcell_barcode = inv
            .get("FLOWCELL_BARCODE")
            .filter(|v| *v != "null")
            .map(str::to_owned);
        let read_name_format = inv
            .get("READ_NAME_FORMAT")
            .filter(|v| *v != "null")
            .map_or(Ok(ReadNameFormat::Casava18), ReadNameFormat::parse)?;
        let compress_outputs = inv.flag("COMPRESS_OUTPUTS", false)?;
        let adapters_to_check = if given(inv, "ADAPTERS_TO_CHECK") {
            inv.list("ADAPTERS_TO_CHECK", Vec::new(), |v| Ok(v.to_owned()))?
        } else {
            Vec::new()
        };
        let five_prime_adapter = inv
            .get("FIVE_PRIME_ADAPTER")
            .filter(|v| *v != "null")
            .map(str::to_owned);
        let three_prime_adapter = inv
            .get("THREE_PRIME_ADAPTER")
            .filter(|v| *v != "null")
            .map(str::to_owned);
        let trimming_quality = inv
            .get("TRIMMING_QUALITY")
            .filter(|v| *v != "null")
            .map(|v| int("TRIMMING_QUALITY", v))
            .transpose()?;
        let min_trimmed_length = int_or(inv, "MIN_TRIMMED_LENGTH", 20)?;
        let num_processors = int_or(inv, "NUM_PROCESSORS", 0)?;
        let first_tile = inv
            .get("FIRST_TILE")
            .filter(|v| *v != "null")
            .map(|v| int("FIRST_TILE", v))
            .transpose()?;
        let tile_limit = inv
            .get("TILE_LIMIT")
            .filter(|v| *v != "null")
            .map(|v| int("TILE_LIMIT", v))
            .transpose()?;
        let apply_eamss_filter = inv.flag("APPLY_EAMSS_FILTER", true)?;
        let sort = inv.flag("SORT", true)?;
        let include_non_pf_reads = inv.flag("INCLUDE_NON_PF_READS", true)?;
        let ignore_unexpected_barcodes = inv.flag("IGNORE_UNEXPECTED_BARCODES", false)?;
        let match_barcodes_inline = inv.flag("MATCH_BARCODES_INLINE", false)?;
        let metrics_file = inv
            .get("METRICS_FILE")
            .filter(|v| *v != "null")
            .map(PathBuf::from);
        let input_params_file = inv
            .get("INPUT_PARAMS_FILE")
            .filter(|v| *v != "null")
            .map(PathBuf::from)
            .or_else(|| multiplex_params.clone());
        let matching = MatchOptions {
            max_mismatches: int_or(inv, "MAX_MISMATCHES", 1)?,
            min_mismatch_delta: int_or(inv, "MIN_MISMATCH_DELTA", 1)?,
            max_no_calls: int_or(inv, "MAX_NO_CALLS", 2)?,
            min_base_quality: int_or(inv, "MINIMUM_BASE_QUALITY", 0)?,
            mode: inv
                .get("DISTANCE_MODE")
                .filter(|v| *v != "null")
                .map_or(Ok(DistanceMode::Hamming), DistanceMode::parse)?,
        };
        let level_i = int_or(inv, "COMPRESSION_LEVEL", 5)?;
        let compression_level = u32::try_from(level_i)
            .ok()
            .filter(|&l| l <= 9)
            .ok_or_else(|| Error::Usage(format!("COMPRESSION_LEVEL={level_i}: expected 0 to 9")))?;
        let create_md5_file = inv.flag("CREATE_MD5_FILE", false)?;

        // customCommandLineValidation checks
        assert_directory_is_readable(&basecalls_dir)?;
        if let Some(dir) = &barcodes_dir {
            assert_directory_is_readable(dir)?;
        }
        let _ = pool_size_of(num_processors)?;
        let mut errors = Vec::new();
        if read_name_format == ReadNameFormat::Casava18 && machine_name.is_none() {
            errors.push(
                "MACHINE_NAME is required when using Casava1.8-style read name headers.".to_owned(),
            );
        }
        if read_name_format == ReadNameFormat::Casava18 && flowcell_barcode.is_none() {
            errors.push(
                "FLOWCELL_BARCODE is required when using Casava1.8-style read name headers."
                    .to_owned(),
            );
        }
        if five_prime_adapter.is_some() != three_prime_adapter.is_some() {
            errors.push(
                "THREE_PRIME_ADAPTER and FIVE_PRIME_ADAPTER must either both be null or both be set."
                    .to_owned(),
            );
        }
        let read_structure = ReadStructure::parse(rs_text)?;
        if !errors.is_empty() {
            return Err(Error::Usage(errors.join("\n")));
        }

        Ok(Self {
            basecalls_dir,
            barcodes_dir,
            lanes,
            read_structure,
            output_prefix,
            multiplex_params,
            run_barcode,
            machine_name,
            flowcell_barcode,
            read_name_format,
            compress_outputs,
            adapters_to_check,
            five_prime_adapter,
            three_prime_adapter,
            trimming_quality,
            min_trimmed_length,
            num_processors,
            first_tile,
            tile_limit,
            apply_eamss_filter,
            sort,
            include_non_pf_reads,
            ignore_unexpected_barcodes,
            match_barcodes_inline,
            metrics_file,
            input_params_file,
            matching,
            compression_level,
            create_md5_file,
        })
    }
}

/// One sample's FASTQ output slots and per-sample `AdapterMarker`.
struct SampleFastqSlots {
    template_slots: Vec<usize>,
    barcode_slots: Vec<usize>,
    molecular_slots: Vec<usize>,
    adapter_marker: Option<AdapterMarker>,
}

/// Parse `MULTIPLEX_PARAMS` into `(Option<barcode_key>, output_prefix)` rows.
fn parse_multiplex_params(
    path: &Path,
    num_barcodes: usize,
) -> Result<Vec<(Option<String>, PathBuf)>> {
    assert_readable(path)?;
    let mut parser = TabbedFile::open(path)?;
    let labels = parser.column_labels()?;
    let actual: HashSet<String> = labels.into_iter().flatten().map(str::to_owned).collect();
    let mut expected: Vec<String> = vec!["OUTPUT_PREFIX".to_owned()];
    let mut bc_cols = Vec::with_capacity(num_barcodes);
    for i in 1..=num_barcodes {
        let col = format!("BARCODE_{i}");
        bc_cols.push(col.clone());
        expected.push(col);
    }
    let missing: Vec<String> = expected
        .into_iter()
        .filter(|col| !actual.contains(col))
        .collect();
    if !missing.is_empty() {
        return Err(picard(format!(
            "MULTIPLEX_PARAMS file {} is missing the following columns: {}.",
            absolute(path),
            missing.join(", ")
        )));
    }

    let mut seen: HashSet<Option<String>> = HashSet::new();
    let mut entries = Vec::new();
    while let Some(row) = parser.next_row()? {
        let key = if bc_cols.is_empty() {
            None
        } else {
            let mut vals = Vec::with_capacity(bc_cols.len());
            for col in &bc_cols {
                let v = parser.field(&row, col)?.unwrap_or("").to_owned();
                vals.push(v);
            }
            if vals.iter().any(|v| v == "N") {
                None
            } else {
                Some(vals.concat())
            }
        };
        if !seen.insert(key.clone()) {
            let shown = key.as_deref().unwrap_or("null");
            return Err(picard(format!(
                "Row for barcode {shown} appears more than once in MULTIPLEX_PARAMS file {}",
                path.display()
            )));
        }
        let prefix = parser
            .field(&row, "OUTPUT_PREFIX")?
            .ok_or_else(|| named(format!("missing OUTPUT_PREFIX in {}", path.display())))?;
        entries.push((key, PathBuf::from(prefix)));
        if entries.len() > MAX_FILES {
            return Err(named(format!(
                "MULTIPLEX_PARAMS holds more than {MAX_FILES} rows"
            )));
        }
    }
    if entries.is_empty() {
        return Err(picard(format!(
            "MULTIPLEX_PARAMS file {} does have any data rows.",
            path.display()
        )));
    }
    Ok(entries)
}

/// Parent directory of `prefix` as Java's `prefix.getAbsoluteFile().getParentFile()`.
fn prefix_parent_and_name(prefix: &Path) -> Result<(PathBuf, String)> {
    let abs = std::path::absolute(prefix).unwrap_or_else(|_| prefix.to_path_buf());
    let parent = abs
        .parent()
        .ok_or_else(|| named(format!("OUTPUT_PREFIX {} has no parent", prefix.display())))?
        .to_path_buf();
    let name = abs
        .file_name()
        .ok_or_else(|| {
            named(format!(
                "OUTPUT_PREFIX {} has no file name",
                prefix.display()
            ))
        })?
        .to_string_lossy()
        .into_owned();
    Ok((parent, name))
}

/// Run `IlluminaBasecallsToFastq`.
pub fn collect(opts: &Options, header: &str) -> Result<ToolOutput> {
    let encoder = match opts.read_name_format {
        ReadNameFormat::Casava18 => ReadNameEncoder::casava18(
            opts.machine_name.as_deref().unwrap_or(""),
            &opts.run_barcode,
            opts.flowcell_barcode.as_deref().unwrap_or(""),
        ),
        ReadNameFormat::Illumina => ReadNameEncoder::illumina(&opts.run_barcode),
    };

    let (sample_entries, demultiplex) = if let Some(prefix) = &opts.output_prefix {
        (vec![(None, prefix.clone())], false)
    } else {
        let params_path = opts.multiplex_params.as_deref().expect("validated above");
        let rows = parse_multiplex_params(params_path, opts.read_structure.count(Kind::Barcode))?;
        (rows, true)
    };

    // Optional inline barcode matcher (also validate INPUT_PARAMS_FILE when inline).
    let mut inline_matcher: Option<InlineMatcher> = if opts.match_barcodes_inline && demultiplex {
        let params_path = opts.input_params_file.as_deref().ok_or_else(|| {
            Error::Usage("MULTIPLEX_PARAMS is required for MATCH_BARCODES_INLINE".to_owned())
        })?;
        let mut messages = Vec::new();
        let barcodes: Vec<Barcode> =
            parse_inline_barcodes(params_path, &opts.read_structure, &mut messages)?;
        if !messages.is_empty() {
            return Err(Error::Usage(messages.join("\n")));
        }
        Some(InlineMatcher::new(
            &opts.read_structure,
            barcodes,
            opts.matching,
        )?)
    } else {
        None
    };

    // Build factories and tile plan before opening output files.
    let plan = BasecallsPlan::new(&BasecallsConfig {
        basecalls_dir: &opts.basecalls_dir,
        barcodes_dir: opts.barcodes_dir.as_deref(),
        lanes: &opts.lanes,
        read_structure: &opts.read_structure,
        demultiplex,
        match_barcodes_inline: opts.match_barcodes_inline,
        first_tile: opts.first_tile,
        tile_limit: opts.tile_limit,
        apply_eamss_filter: opts.apply_eamss_filter,
        include_non_pf_reads: opts.include_non_pf_reads,
        ignore_unexpected_barcodes: opts.ignore_unexpected_barcodes,
        sort: opts.sort,
    })?;

    // Plan every output FASTQ file via bounded-open-FD `Files`.
    let num_t = opts.read_structure.count(Kind::Template);
    let num_b = opts.read_structure.count(Kind::Barcode);
    let num_m = opts.read_structure.count(Kind::MolecularIndex);
    let total_files = sample_entries.len().saturating_mul(num_t + num_b + num_m);
    if total_files > MAX_FILES {
        return Err(named(format!(
            "run would write {total_files} FASTQ files, more than {MAX_FILES}"
        )));
    }
    let suffix = if opts.compress_outputs {
        "fastq.gz"
    } else {
        "fastq"
    };

    let mut files = Files::new(opts.compression_level, opts.create_md5_file);
    let mut key_to_sample: HashMap<Option<String>, usize> =
        HashMap::with_capacity(sample_entries.len());
    let mut samples: Vec<SampleFastqSlots> = Vec::with_capacity(sample_entries.len());

    for (sample_idx, (key, prefix)) in sample_entries.into_iter().enumerate() {
        let (parent, stem) = prefix_parent_and_name(&prefix)?;
        assert_directory_is_writable(&parent)?;
        let mut template_slots = Vec::with_capacity(num_t);
        for i in 1..=num_t {
            let p = parent.join(format!("{stem}.{i}.{suffix}"));
            let slot = files.plan(p, format!("sample {sample_idx} template {i}"))?;
            template_slots.push(slot);
        }
        let mut barcode_slots = Vec::with_capacity(num_b);
        for i in 1..=num_b {
            let p = parent.join(format!("{stem}.barcode_{i}.{suffix}"));
            let slot = files.plan(p, format!("sample {sample_idx} barcode {i}"))?;
            barcode_slots.push(slot);
        }
        let mut molecular_slots = Vec::with_capacity(num_m);
        for i in 1..=num_m {
            let p = parent.join(format!("{stem}.index_{i}.{suffix}"));
            let slot = files.plan(p, format!("sample {sample_idx} index {i}"))?;
            molecular_slots.push(slot);
        }
        let adapter_marker = parse_adapters(
            &opts.adapters_to_check,
            opts.five_prime_adapter.as_deref(),
            opts.three_prime_adapter.as_deref(),
        )?;
        key_to_sample.insert(key, sample_idx);
        samples.push(SampleFastqSlots {
            template_slots,
            barcode_slots,
            molecular_slots,
            adapter_marker,
        });
    }

    // Create every planned FASTQ up front so zero-read samples still produce
    // empty files, matching Picard's ClusterToFastqWriter.
    for sample in &samples {
        for &slot in sample
            .template_slots
            .iter()
            .chain(sample.barcode_slots.iter())
            .chain(sample.molecular_slots.iter())
        {
            files.open(slot)?;
        }
    }

    let descriptors = plan.output_descriptors.clone();
    let append_t = num_t > 1;
    let append_m = num_m > 1;
    let trimming_quality = opts.trimming_quality;
    let min_trimmed_length = opts.min_trimmed_length.max(0) as usize;

    plan.process(
        demultiplex,
        opts.include_non_pf_reads,
        opts.ignore_unexpected_barcodes,
        opts.sort,
        &key_to_sample,
        inline_matcher.as_mut(),
        |c| encoder.short_name(c.lane, c.tile, c.x, c.y),
        |sample_idx, cluster| {
            write_cluster(
                &mut files,
                &mut samples[sample_idx],
                &cluster,
                &descriptors,
                &encoder,
                append_t,
                append_m,
                trimming_quality,
                min_trimmed_length,
            )
        },
    )?;

    files.finish()?;

    if let (Some(metrics_path), Some(inline)) = (&opts.metrics_file, &inline_matcher) {
        let _ = inline.write_metrics(metrics_path, header)?;
    }

    Ok(ToolOutput::default())
}

#[allow(clippy::too_many_arguments)]
fn write_cluster(
    files: &mut Files,
    sample: &mut SampleFastqSlots,
    cluster: &OwnedCluster,
    descriptors: &[(u32, Kind)],
    encoder: &ReadNameEncoder,
    append_t: bool,
    append_m: bool,
    trimming_quality: Option<i32>,
    min_trimmed_length: usize,
) -> Result<()> {
    let mut t_idx = 0usize;
    let mut b_idx = 0usize;
    let mut m_idx = 0usize;

    for (i, &(_, kind)) in descriptors.iter().enumerate() {
        let mut bases = cluster.read_bases(i).to_vec();
        let mut quals = cluster.read_quals(i).to_vec();
        let (slot, name) = match kind {
            Kind::Template => {
                let slot = sample.template_slots[t_idx];
                t_idx += 1;
                let pair = append_t.then_some(t_idx);
                let name = encoder.read_name(
                    cluster.lane,
                    cluster.tile,
                    cluster.x,
                    cluster.y,
                    cluster.pf,
                    cluster.barcode.as_deref(),
                    pair,
                );
                trim_read(
                    &mut bases,
                    &mut quals,
                    t_idx,
                    trimming_quality,
                    min_trimmed_length,
                    sample.adapter_marker.as_mut(),
                )?;
                (slot, name)
            }
            Kind::Barcode => {
                let slot = sample.barcode_slots[b_idx];
                b_idx += 1;
                let name = encoder.read_name(
                    cluster.lane,
                    cluster.tile,
                    cluster.x,
                    cluster.y,
                    cluster.pf,
                    cluster.barcode.as_deref(),
                    None,
                );
                (slot, name)
            }
            Kind::MolecularIndex => {
                let slot = sample.molecular_slots[m_idx];
                m_idx += 1;
                let pair = append_m.then_some(m_idx);
                let name = encoder.read_name(
                    cluster.lane,
                    cluster.tile,
                    cluster.x,
                    cluster.y,
                    cluster.pf,
                    cluster.barcode.as_deref(),
                    pair,
                );
                (slot, name)
            }
            Kind::Skip => continue,
        };

        for q in &mut quals {
            if *q > 93 {
                return Err(named(format!(
                    "quality score {} outside 0..=93 in read {name}",
                    *q
                )));
            }
            *q += 33;
        }
        let rec = FastqRecord {
            name: name.into_bytes(),
            bases,
            quality_header: Vec::new(),
            qualities: quals,
        };
        files.write(slot, &rec)?;
    }
    Ok(())
}

fn trim_read(
    bases: &mut Vec<u8>,
    quals: &mut Vec<u8>,
    template_index: usize,
    trimming_quality: Option<i32>,
    min_trimmed_length: usize,
    adapter_marker: Option<&mut AdapterMarker>,
) -> Result<()> {
    if let Some(tq) = trimming_quality {
        let mut idx = find_quality_trim_point(quals, tq);
        if idx < min_trimmed_length {
            idx = min_trimmed_length;
        }
        let keep = idx.min(bases.len());
        bases.truncate(keep);
        quals.truncate(keep);
    }
    if let Some(marker) = adapter_marker
        && let Some(mut idx) = marker.mark_single_indexed(bases, template_index)?
    {
        if idx < min_trimmed_length {
            idx = min_trimmed_length;
        }
        let keep = idx.min(bases.len());
        bases.truncate(keep);
        quals.truncate(keep);
    }
    Ok(())
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let opts = Options::from_invocation(inv)?;
    collect(&opts, &inv.command)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    fn scratch(name: &str) -> PathBuf {
        let dir =
            std::env::temp_dir().join(format!("bammetrics-ib2fq-{name}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        dir
    }

    fn fixture_25t8b25t() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../../tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls")
    }

    fn parse(args: &[String]) -> Invocation {
        TOOL.parse(args).expect("arguments parse")
    }

    #[test]
    fn non_demux_writes_template_and_barcode_fastqs() {
        let dir = scratch("non_demux");
        let prefix = dir.join("out");
        let args = vec![
            format!("BASECALLS_DIR={}", fixture_25t8b25t().display()),
            "LANE=1".into(),
            "READ_STRUCTURE=25T8B25T".into(),
            format!("OUTPUT_PREFIX={}", prefix.display()),
            "RUN_BARCODE=run15".into(),
            "MACHINE_NAME=M001".into(),
            "FLOWCELL_BARCODE=FC1".into(),
        ];
        let inv = parse(&args);
        let opts = Options::from_invocation(&inv).unwrap();
        collect(&opts, &inv.command).unwrap();
        let r1 = fs::read_to_string(dir.join("out.1.fastq")).unwrap();
        let r2 = fs::read_to_string(dir.join("out.2.fastq")).unwrap();
        let bc = fs::read_to_string(dir.join("out.barcode_1.fastq")).unwrap();
        assert!(!r1.is_empty());
        assert_eq!(r1.lines().count(), r2.lines().count());
        assert_eq!(r1.lines().count(), bc.lines().count());
        assert!(r1.starts_with("@M001:run15:FC1:1:"));
        assert!(r1.lines().next().unwrap().contains(" 1:"));
        assert!(r2.lines().next().unwrap().contains(" 2:"));
        assert!(bc.lines().next().unwrap().contains(" :"));
    }

    #[test]
    fn casava_requires_machine_and_flowcell() {
        let dir = scratch("casava_req");
        let args = vec![
            format!("BASECALLS_DIR={}", fixture_25t8b25t().display()),
            "LANE=1".into(),
            "READ_STRUCTURE=25T8B25T".into(),
            format!("OUTPUT_PREFIX={}", dir.join("out").display()),
            "RUN_BARCODE=run15".into(),
        ];
        let inv = parse(&args);
        let err = Options::from_invocation(&inv).unwrap_err().to_string();
        assert!(err.contains("MACHINE_NAME is required"));
        assert!(err.contains("FLOWCELL_BARCODE is required"));
    }

    #[test]
    fn illumina_format_works_without_machine_or_flowcell() {
        let dir = scratch("illumina_fmt");
        let prefix = dir.join("out");
        let args = vec![
            format!("BASECALLS_DIR={}", fixture_25t8b25t().display()),
            "LANE=1".into(),
            "READ_STRUCTURE=25T8B25T".into(),
            format!("OUTPUT_PREFIX={}", prefix.display()),
            "RUN_BARCODE=run15".into(),
            "READ_NAME_FORMAT=ILLUMINA".into(),
        ];
        let inv = parse(&args);
        let opts = Options::from_invocation(&inv).unwrap();
        collect(&opts, &inv.command).unwrap();
        let r1 = fs::read_to_string(dir.join("out.1.fastq")).unwrap();
        assert!(r1.starts_with("@run15:1:"));
        assert!(r1.lines().next().unwrap().ends_with("/1"));
    }

    #[test]
    fn inline_demux_writes_per_barcode_files_and_metrics() {
        let dir = scratch("inline_demux");
        let mp = dir.join("multiplex.params");
        let p1 = dir.join("bc1");
        let pn = dir.join("unmatched");
        let metrics = dir.join("metrics.txt");
        fs::write(
            &mp,
            format!(
                "OUTPUT_PREFIX\tBARCODE_1\n{}\tCAACTCTC\n{}\tN\n",
                p1.display(),
                pn.display()
            ),
        )
        .unwrap();
        let args = vec![
            format!("BASECALLS_DIR={}", fixture_25t8b25t().display()),
            "LANE=1".into(),
            "READ_STRUCTURE=25T8B25T".into(),
            format!("MULTIPLEX_PARAMS={}", mp.display()),
            "RUN_BARCODE=run15".into(),
            "READ_NAME_FORMAT=ILLUMINA".into(),
            "MATCH_BARCODES_INLINE=true".into(),
            format!("METRICS_FILE={}", metrics.display()),
        ];
        let inv = parse(&args);
        let opts = Options::from_invocation(&inv).unwrap();
        collect(&opts, &inv.command).unwrap();
        assert!(dir.join("bc1.1.fastq").exists());
        assert!(dir.join("unmatched.1.fastq").exists());
        let m = fs::read_to_string(&metrics).unwrap();
        assert!(m.contains("CAACTCTC"));
        assert!(m.contains("NNNNNNNN"));
    }

    #[test]
    fn trimming_quality_and_min_length() {
        let mut bases = b"ACGTACGTACGTACGTACGTACGTACGT".to_vec();
        let mut quals = vec![30; 28];
        for q in &mut quals[15..] {
            *q = 2;
        }
        trim_read(&mut bases, &mut quals, 1, Some(15), 20, None).unwrap();
        assert_eq!(bases.len(), 20);
        assert_eq!(quals.len(), 20);
    }

    #[test]
    fn ninety_six_barcode_demux_uses_bounded_files() {
        let dir = scratch("96bc_fq");
        let mp = dir.join("multiplex.params");
        let bases = *b"ACGT";
        let mut text = String::from("OUTPUT_PREFIX\tBARCODE_1\n");
        for i in 0..95usize {
            let mut bc = String::with_capacity(8);
            let mut n = i;
            for _ in 0..8 {
                bc.push(char::from(bases[n & 3]));
                n >>= 2;
            }
            let pref = dir.join(format!("s_{i:02}"));
            text.push_str(&format!("{}\t{bc}\n", pref.display()));
        }
        let unmatched = dir.join("unmatched");
        text.push_str(&format!("{}\tN\n", unmatched.display()));
        fs::write(&mp, text).unwrap();
        let args = vec![
            format!("BASECALLS_DIR={}", fixture_25t8b25t().display()),
            "LANE=1".into(),
            "READ_STRUCTURE=25T8B25T".into(),
            format!("MULTIPLEX_PARAMS={}", mp.display()),
            "RUN_BARCODE=run15".into(),
            "READ_NAME_FORMAT=ILLUMINA".into(),
            "MATCH_BARCODES_INLINE=true".into(),
        ];
        let inv = parse(&args);
        let opts = Options::from_invocation(&inv).unwrap();
        collect(&opts, &inv.command).unwrap();
        assert!(dir.join("unmatched.1.fastq").exists());
        assert!(dir.join("s_94.2.fastq").exists());
        assert!(dir.join("s_94.barcode_1.fastq").exists());
    }
}
