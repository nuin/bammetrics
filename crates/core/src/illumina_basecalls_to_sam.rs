//! `IlluminaBasecallsToSam`, mirroring Picard 3.5.0
//! (`picard.illumina.IlluminaBasecallsToSam`, `ClusterDataToSamConverter`,
//! `BasecallsConverter`, `SortedBasecallsConverter` and
//! `UnsortedBasecallsConverter`).
//!
//! Reads an Illumina `BASECALLS_DIR` (BCL or CBCL) for one or more `LANE`s and
//! writes unaligned SAM, BAM or CRAM files — either a single `OUTPUT` or
//! demultiplexed per row of `LIBRARY_PARAMS` / `BARCODE_PARAMS` — with Picard's
//! read names, `@RG` headers, `SolexaNoiseFilter` (`XN:i:1`), `BC`/`QT`/`RX`/
//! `QX` tags and `AdapterMarker` (`XT:i:`) clipping tags.
//!
//! BAM and SAM outputs go through bounded-open-file [`crate::split_sam::Fanout`]
//! so 96+ barcode runs stay well under open-file and memory limits and fail
//! atomically with no partial files. CRAM outputs use [`crate::cram_writer::CramWriter`].

use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};

use noodles::sam;
use noodles::sam::header::record::value::Map;
use noodles::sam::header::record::value::map::ReadGroup;
use noodles::sam::header::record::value::map::tag::Other;

use crate::adapter_clip::AdapterMarker;
use crate::bam_raw::{Fields, RawRecord, TagValue, Tags};
use crate::cram_writer::{self, CramOptions, CramWriter};
use crate::error::{Error, Result};
use crate::extract_illumina_barcodes::{Barcode, given, int, int_or, pool_size_of};
use crate::header_merge::{HeaderTag, SortOrder, set_header_tag};
use crate::illumina::barcode_params::TabbedFile;
use crate::illumina::basecalls_converter::{
    BasecallsConfig, BasecallsPlan, InlineMatcher, OwnedCluster, ReadNameEncoder, is_solexa_noise,
    parse_adapters, parse_inline_barcodes,
};
use crate::illumina::matcher::{DistanceMode, MatchOptions};
use crate::illumina::read_structure::{Kind, ReadStructure};
use crate::illumina::{absolute, assert_directory_is_readable, assert_readable, named, picard};
use crate::metric::ToolOutput;
use crate::registry::{Invocation, Opt, Tool};
use crate::split_sam::{Fanout, Format as FanoutFormat, MAX_FILES, WriterOptions};
use crate::stage::WriteFormat;

const DEFAULT_ADAPTERS: [&str; 4] = ["INDEXED", "DUAL_INDEXED", "NEXTERA_V2", "FLUIDIGM"];

pub const TOOL: Tool = Tool {
    name: "IlluminaBasecallsToSam",
    summary: "no rows; reads an Illumina BaseCalls directory for one or more lanes and writes \
              unaligned SAM, BAM or CRAM files for OUTPUT or demultiplexed by LIBRARY_PARAMS / \
              BARCODE_PARAMS, with @RG headers, XN/BC/QT/RX/QX tags and XT adapter marks.",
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
            &["OUTPUT", "O"],
            "Output SAM, BAM or CRAM (non-barcoded run); mutex with LIBRARY_PARAMS and BARCODE_PARAMS.",
        )
        .written(),
        Opt::text(&["RUN_BARCODE"], "Run barcode prefixed to read names.").required(),
        Opt::text(
            &["SAMPLE_ALIAS", "SM"],
            "Sample alias for @RG SM (with OUTPUT); mutex with LIBRARY_PARAMS and BARCODE_PARAMS.",
        ),
        Opt::text(
            &["READ_GROUP_ID", "RG"],
            "Read group ID prefix (<RG>.<lane>; default first 5 chars of RUN_BARCODE).",
        ),
        Opt::text(
            &["LIBRARY_NAME", "LB"],
            "Library name for @RG LB (with OUTPUT); mutex with LIBRARY_PARAMS and BARCODE_PARAMS.",
        ),
        Opt::text(
            &["SEQUENCING_CENTER", "CN"],
            "Sequencing center for @RG CN.",
        ),
        Opt::text(&["RUN_START_DATE"], "Start date of the run for @RG DT."),
        Opt::text(
            &["PLATFORM"],
            "Sequencing platform for @RG PL (default ILLUMINA; null to omit).",
        ),
        Opt::bool(
            &["INCLUDE_BC_IN_RG_TAG"],
            "Include @RG BC header tag (default false).",
        ),
        Opt::path(
            &["BARCODE_PARAMS"],
            "Deprecated alias for LIBRARY_PARAMS; mutex with OUTPUT and LIBRARY_PARAMS.",
        ),
        Opt::path(
            &["LIBRARY_PARAMS"],
            "Tab-separated file with OUTPUT, SAMPLE_ALIAS, LIBRARY_NAME, BARCODE_1..BARCODE_X and \
             optional 2-letter @RG tag columns.",
        ),
        Opt::text(
            &["ADAPTERS_TO_CHECK"],
            "Standard Illumina adapter pairs to mark with XT (default INDEXED, DUAL_INDEXED, \
             NEXTERA_V2, FLUIDIGM; null for none).",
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
            &["NUM_PROCESSORS"],
            "Threads (default 0 = available cores; negative = cores + value).",
        ),
        Opt::int(
            &["FIRST_TILE"],
            "First tile to process (debugging); mutex with PROCESS_SINGLE_TILE.",
        ),
        Opt::int(&["TILE_LIMIT"], "Maximum number of tiles to process (debugging)."),
        Opt::int(
            &["PROCESS_SINGLE_TILE"],
            "Process only this tile and prepend '<tile>.' to LIBRARY_PARAMS output names.",
        ),
        Opt::bool(
            &["APPLY_EAMSS_FILTER"],
            "Apply EAMSS low-quality end masking on BCL reads (default true).",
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
            &["IGNORE_UNEXPECTED_BARCODES", "IGNORE_UNEXPECTED"],
            "Ignore reads whose barcode is absent from LIBRARY_PARAMS (default false).",
        ),
        Opt::text(
            &["MOLECULAR_INDEX_TAG"],
            "SAM tag for concatenated molecular index bases (default RX; empty to omit).",
        ),
        Opt::text(
            &["MOLECULAR_INDEX_BASE_QUALITY_TAG"],
            "SAM tag for concatenated molecular index qualities (default QX; empty to omit).",
        ),
        Opt::text(
            &["TAG_PER_MOLECULAR_INDEX"],
            "One SAM tag per molecular index read.",
        )
        .repeated(),
        Opt::text(
            &["BARCODE_POPULATION_STRATEGY"],
            "When to populate the BC tag: ORPHANS_ONLY (default), INEXACT_MATCH or ALWAYS.",
        ),
        Opt::bool(
            &["INCLUDE_BARCODE_QUALITY"],
            "Include the QT barcode quality tag whenever BC is set (default false).",
        ),
        Opt::bool(
            &["SORT"],
            "Sort output records by queryname within each tile (default true).",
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
            "Input parameters file (defaults to LIBRARY_PARAMS).",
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
        Opt::ignored_bool(
            &["COMPRESS_OUTPUTS", "GZIP"],
            "Inherited from ExtractBarcodesProgram; SAM/BAM/CRAM format is chosen by extension",
        ),
        Opt::int(
            &["COMPRESSION_LEVEL"],
            "BGZF compression level 0..=9 (default 5).",
        ),
        Opt::bool(
            &["CREATE_MD5_FILE"],
            "Write an .md5 file beside every output (default false).",
        ),
        Opt::bool(
            &["CREATE_INDEX"],
            "Create a BAM index (coordinate-sorted only; accepted for parity).",
        ),
        Opt::path(
            &["REFERENCE_SEQUENCE", "R"],
            "Reference FASTA for CRAM outputs.",
        ),
        Opt::path(&["TMP_DIR"], "Temporary directory (accepted for parity).").repeated(),
        Opt::rejected(&["INPUT", "I"]),
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
    ],
    run: run_tool,
    collector: None,
    status: None,
};

/// `ClusterDataToSamConverter.PopulateBarcode`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PopulateBarcode {
    OrphansOnly,
    InexactMatch,
    Always,
}

impl PopulateBarcode {
    pub fn parse(text: &str) -> Result<Self> {
        match text {
            "ORPHANS_ONLY" => Ok(Self::OrphansOnly),
            "INEXACT_MATCH" => Ok(Self::InexactMatch),
            "ALWAYS" => Ok(Self::Always),
            _ => Err(Error::Usage(format!(
                "BARCODE_POPULATION_STRATEGY={text}: expected ORPHANS_ONLY, INEXACT_MATCH or ALWAYS"
            ))),
        }
    }
}

/// Parsed options of `IlluminaBasecallsToSam`.
#[derive(Clone, Debug)]
pub struct Options {
    pub basecalls_dir: PathBuf,
    pub barcodes_dir: Option<PathBuf>,
    pub lanes: Vec<i32>,
    pub read_structure: ReadStructure,
    pub output: Option<PathBuf>,
    pub run_barcode: String,
    pub sample_alias: Option<String>,
    pub read_group_id: String,
    pub library_name: Option<String>,
    pub sequencing_center: Option<String>,
    pub run_start_date: Option<String>,
    pub platform: Option<String>,
    pub include_bc_in_rg_tag: bool,
    pub library_params: Option<PathBuf>,
    pub adapters_to_check: Vec<String>,
    pub five_prime_adapter: Option<String>,
    pub three_prime_adapter: Option<String>,
    pub num_processors: i32,
    pub first_tile: Option<i32>,
    pub tile_limit: Option<i32>,
    pub process_single_tile: Option<i32>,
    pub apply_eamss_filter: bool,
    pub include_non_pf_reads: bool,
    pub ignore_unexpected_barcodes: bool,
    pub molecular_index_tag: String,
    pub molecular_index_quality_tag: String,
    pub tag_per_molecular_index: Vec<String>,
    pub barcode_population_strategy: PopulateBarcode,
    pub include_barcode_quality: bool,
    pub sort: bool,
    pub match_barcodes_inline: bool,
    pub metrics_file: Option<PathBuf>,
    pub input_params_file: Option<PathBuf>,
    pub matching: MatchOptions,
    pub writer: WriterOptions,
    pub reference: Option<PathBuf>,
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
        let output = inv
            .get("OUTPUT")
            .filter(|v| *v != "null")
            .map(PathBuf::from);
        let barcode_params = inv
            .get("BARCODE_PARAMS")
            .filter(|v| *v != "null")
            .map(PathBuf::from);
        let library_params_raw = inv
            .get("LIBRARY_PARAMS")
            .filter(|v| *v != "null")
            .map(PathBuf::from);
        let sample_alias = inv
            .get("SAMPLE_ALIAS")
            .filter(|v| *v != "null")
            .map(str::to_owned);
        let library_name = inv
            .get("LIBRARY_NAME")
            .filter(|v| *v != "null")
            .map(str::to_owned);

        if barcode_params.is_some() && library_params_raw.is_some() {
            return Err(Error::Usage(
                "ERROR: Option 'BARCODE_PARAMS' cannot be used in conjunction with option(s) LIBRARY_PARAMS"
                    .to_owned(),
            ));
        }
        let library_params = library_params_raw.or(barcode_params);
        if output.is_some() && library_params.is_some() {
            return Err(Error::Usage(
                "ERROR: Option 'OUTPUT' cannot be used in conjunction with option(s) LIBRARY_PARAMS"
                    .to_owned(),
            ));
        }
        if output.is_none() && library_params.is_none() {
            return Err(Error::Usage(
                "ERROR: Option 'OUTPUT' is required unless any of [BARCODE_PARAMS, LIBRARY_PARAMS] are specified."
                    .to_owned(),
            ));
        }
        if output.is_some() && sample_alias.is_none() {
            return Err(Error::Usage(
                "ERROR: Option 'SAMPLE_ALIAS' is required unless any of [BARCODE_PARAMS, LIBRARY_PARAMS] are specified."
                    .to_owned(),
            ));
        }
        if library_params.is_some() && (sample_alias.is_some() || library_name.is_some()) {
            return Err(Error::Usage(
                "ERROR: Option 'LIBRARY_PARAMS' cannot be used in conjunction with option(s) SAMPLE_ALIAS, LIBRARY_NAME"
                    .to_owned(),
            ));
        }

        let run_barcode = inv
            .get("RUN_BARCODE")
            .filter(|v| *v != "null")
            .map(str::to_owned)
            .ok_or_else(|| Error::Usage("RUN_BARCODE is required".to_owned()))?;
        let read_group_id = inv
            .get("READ_GROUP_ID")
            .filter(|v| *v != "null")
            .map(str::to_owned)
            .unwrap_or_else(|| run_barcode.chars().take(5).collect());
        let sequencing_center = inv
            .get("SEQUENCING_CENTER")
            .filter(|v| *v != "null")
            .map(str::to_owned);
        let run_start_date = inv
            .get("RUN_START_DATE")
            .filter(|v| *v != "null")
            .map(|v| {
                crate::java_date::decode_date(v)
                    .ok()
                    .flatten()
                    .and_then(crate::java_date::iso8601)
                    .ok_or_else(|| {
                        Error::Usage(format!("RUN_START_DATE={v}: could not parse date"))
                    })
            })
            .transpose()?;
        let platform = match inv.get("PLATFORM") {
            Some("null") => None,
            Some(v) => Some(v.to_owned()),
            None => Some("ILLUMINA".to_owned()),
        };
        let include_bc_in_rg_tag = inv.flag("INCLUDE_BC_IN_RG_TAG", false)?;

        let adapters_to_check = if inv.given.iter().any(|(k, _)| *k == "ADAPTERS_TO_CHECK") {
            let mut out = Vec::new();
            for (k, v) in &inv.given {
                if *k == "ADAPTERS_TO_CHECK" {
                    if v == "null" {
                        out.clear();
                    } else {
                        out.push(v.clone());
                    }
                }
            }
            out
        } else {
            DEFAULT_ADAPTERS.iter().map(|s| (*s).to_owned()).collect()
        };
        let five_prime_adapter = inv
            .get("FIVE_PRIME_ADAPTER")
            .filter(|v| *v != "null")
            .map(str::to_owned);
        let three_prime_adapter = inv
            .get("THREE_PRIME_ADAPTER")
            .filter(|v| *v != "null")
            .map(str::to_owned);
        let num_processors = int_or(inv, "NUM_PROCESSORS", 0)?;
        let mut first_tile = inv
            .get("FIRST_TILE")
            .filter(|v| *v != "null")
            .map(|v| int("FIRST_TILE", v))
            .transpose()?;
        let mut tile_limit = inv
            .get("TILE_LIMIT")
            .filter(|v| *v != "null")
            .map(|v| int("TILE_LIMIT", v))
            .transpose()?;
        let process_single_tile = inv
            .get("PROCESS_SINGLE_TILE")
            .filter(|v| *v != "null")
            .map(|v| int("PROCESS_SINGLE_TILE", v))
            .transpose()?;
        if first_tile.is_some() && process_single_tile.is_some() {
            return Err(Error::Usage(
                "ERROR: Option 'FIRST_TILE' cannot be used in conjunction with option(s) PROCESS_SINGLE_TILE"
                    .to_owned(),
            ));
        }
        if let Some(single) = process_single_tile {
            first_tile = Some(single);
            tile_limit = Some(1);
        }

        let apply_eamss_filter = inv.flag("APPLY_EAMSS_FILTER", true)?;
        let include_non_pf_reads = inv.flag("INCLUDE_NON_PF_READS", true)?;
        let ignore_unexpected_barcodes = inv.flag("IGNORE_UNEXPECTED_BARCODES", false)?;
        let molecular_index_tag = match inv.get("MOLECULAR_INDEX_TAG") {
            Some("null") => String::new(),
            Some(v) => v.to_owned(),
            None => "RX".to_owned(),
        };
        let molecular_index_quality_tag = match inv.get("MOLECULAR_INDEX_BASE_QUALITY_TAG") {
            Some("null") => String::new(),
            Some(v) => v.to_owned(),
            None => "QX".to_owned(),
        };
        let tag_per_molecular_index = if given(inv, "TAG_PER_MOLECULAR_INDEX") {
            inv.list("TAG_PER_MOLECULAR_INDEX", Vec::new(), |v| Ok(v.to_owned()))?
        } else {
            Vec::new()
        };
        let barcode_population_strategy = inv
            .get("BARCODE_POPULATION_STRATEGY")
            .filter(|v| *v != "null")
            .map_or(Ok(PopulateBarcode::OrphansOnly), PopulateBarcode::parse)?;
        let include_barcode_quality = inv.flag("INCLUDE_BARCODE_QUALITY", false)?;
        let sort = inv.flag("SORT", true)?;
        let match_barcodes_inline = inv.flag("MATCH_BARCODES_INLINE", false)?;
        let metrics_file = inv
            .get("METRICS_FILE")
            .filter(|v| *v != "null")
            .map(PathBuf::from);
        let input_params_file = inv
            .get("INPUT_PARAMS_FILE")
            .filter(|v| *v != "null")
            .map(PathBuf::from)
            .or_else(|| library_params.clone());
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
        let writer = WriterOptions::from_invocation(inv)?;
        let reference = inv
            .get("REFERENCE_SEQUENCE")
            .filter(|v| *v != "null")
            .map(PathBuf::from);

        // customCommandLineValidation checks
        let _ = pool_size_of(num_processors)?;
        let read_structure = ReadStructure::parse(rs_text)?;
        let mut messages = Vec::new();
        if read_structure.has_sample_barcode() && library_params.is_none() {
            messages.push(
                "BARCODE_PARAMS or LIBRARY_PARAMS is missing.  If READ_STRUCTURE contains a B (barcode) \
                 then either LIBRARY_PARAMS or BARCODE_PARAMS(deprecated) must be provided!"
                    .to_owned(),
            );
        }
        if !tag_per_molecular_index.is_empty()
            && tag_per_molecular_index.len() != read_structure.count(Kind::MolecularIndex)
        {
            messages.push(
                "The number of tags given in TAG_PER_MOLECULAR_INDEX does not match the number of \
                 molecular indexes in READ_STRUCTURE"
                    .to_owned(),
            );
        }
        if five_prime_adapter.is_some() != three_prime_adapter.is_some() {
            messages.push(
                "THREE_PRIME_ADAPTER and FIVE_PRIME_ADAPTER must either both be null or both be set."
                    .to_owned(),
            );
        }
        if !messages.is_empty() {
            return Err(Error::Usage(messages.join("\n")));
        }

        Ok(Self {
            basecalls_dir,
            barcodes_dir,
            lanes,
            read_structure,
            output,
            run_barcode,
            sample_alias,
            read_group_id,
            library_name,
            sequencing_center,
            run_start_date,
            platform,
            include_bc_in_rg_tag,
            library_params,
            adapters_to_check,
            five_prime_adapter,
            three_prime_adapter,
            num_processors,
            first_tile,
            tile_limit,
            process_single_tile,
            apply_eamss_filter,
            include_non_pf_reads,
            ignore_unexpected_barcodes,
            molecular_index_tag,
            molecular_index_quality_tag,
            tag_per_molecular_index,
            barcode_population_strategy,
            include_barcode_quality,
            sort,
            match_barcodes_inline,
            metrics_file,
            input_params_file,
            matching,
            writer,
            reference,
        })
    }
}

/// One output file planned from `OUTPUT` or a `LIBRARY_PARAMS` row.
struct SamTarget {
    key: Option<String>,
    path: PathBuf,
    header: sam::Header,
}

fn build_header_params(
    opts: &Options,
    barcodes: Option<&[String]>,
) -> Vec<(String, Option<String>)> {
    let mut params: Vec<(String, Option<String>)> = Vec::new();
    let lanes_str = opts
        .lanes
        .iter()
        .map(i32::to_string)
        .collect::<Vec<_>>()
        .join(",");
    let mut pu = format!("{}.{lanes_str}", opts.run_barcode);
    if let Some(bcs) = barcodes {
        let joined = bcs.join("-");
        pu.push('.');
        pu.push_str(&joined);
        if opts.include_bc_in_rg_tag {
            params.push(("BC".to_owned(), Some(joined)));
        }
    }
    if let Some(pl) = &opts.platform {
        params.push(("PL".to_owned(), Some(pl.clone())));
    }
    params.push(("PU".to_owned(), Some(pu)));
    if let Some(cn) = &opts.sequencing_center {
        params.push(("CN".to_owned(), Some(cn.clone())));
    }
    params.push(("DT".to_owned(), opts.run_start_date.clone()));
    params
}

fn build_sam_header(
    opts: &Options,
    sample_alias: &str,
    library_name: Option<&str>,
    header_params: &[(String, Option<String>)],
) -> Result<sam::Header> {
    let mut header = sam::Header::default();
    let so = if opts.sort {
        SortOrder::Queryname
    } else {
        SortOrder::Unsorted
    };
    set_header_tag(&mut header, HeaderTag::SortOrder, so.name());
    for &lane in &opts.lanes {
        let rg_id = format!("{}.{lane}", opts.read_group_id);
        let mut map = Map::<ReadGroup>::default();
        let insert_tag = |map: &mut Map<ReadGroup>, name: &str, value: &str| -> Result<()> {
            let bytes = name.as_bytes();
            if bytes.len() != 2 {
                return Err(named(format!("illegal @RG tag {name:?}")));
            }
            let tag = Other::try_from([bytes[0], bytes[1]])
                .map_err(|e| named(format!("illegal @RG tag {name:?}: {e}")))?;
            map.other_fields_mut().insert(tag, value.into());
            Ok(())
        };
        insert_tag(&mut map, "SM", sample_alias)?;
        if let Some(lb) = library_name {
            insert_tag(&mut map, "LB", lb)?;
        }
        for (tag, val) in header_params {
            if let Some(v) = val {
                insert_tag(&mut map, tag, v)?;
            }
        }
        header.read_groups_mut().insert(rg_id.into(), map);
    }
    Ok(header)
}

fn parse_library_params(opts: &Options, path: &Path) -> Result<Vec<SamTarget>> {
    assert_readable(path)?;
    let mut parser = TabbedFile::open(path)?;
    let raw_labels: Vec<String> = parser
        .column_labels()?
        .into_iter()
        .flatten()
        .map(str::to_owned)
        .collect();
    let actual: HashSet<String> = raw_labels.iter().cloned().collect();

    let num_bc = opts.read_structure.count(Kind::Barcode);
    let mut bc_cols = Vec::with_capacity(num_bc);
    if num_bc == 1 {
        if actual.contains("BARCODE") {
            bc_cols.push("BARCODE".to_owned());
        } else if actual.contains("BARCODE_1") {
            bc_cols.push("BARCODE_1".to_owned());
        } else {
            return Err(picard(format!(
                "LIBRARY_PARAMS(BARCODE_PARAMS) file {} does not have column BARCODE or BARCODE_1.",
                path.display()
            )));
        }
    } else {
        for i in 1..=num_bc {
            bc_cols.push(format!("BARCODE_{i}"));
        }
    }

    let mut expected: HashSet<String> = ["OUTPUT", "SAMPLE_ALIAS", "LIBRARY_NAME"]
        .into_iter()
        .map(str::to_owned)
        .collect();
    for col in &bc_cols {
        expected.insert(col.clone());
    }
    let missing: Vec<String> = expected
        .iter()
        .filter(|col| !actual.contains(*col))
        .cloned()
        .collect();
    if !missing.is_empty() {
        return Err(picard(format!(
            "LIBRARY_PARAMS file {} is missing the following columns: {}.",
            absolute(path),
            missing.join(", ")
        )));
    }

    // Remaining columns must be 2-letter RG tags not already built by default.
    let default_keys: HashSet<String> = build_header_params(opts, None)
        .into_iter()
        .map(|(k, _)| k)
        .collect();
    let rg_cols: Vec<String> = raw_labels
        .iter()
        .filter(|col| !expected.contains(*col))
        .cloned()
        .collect();
    let forbidden: Vec<String> = rg_cols
        .iter()
        .filter(|col| default_keys.contains(*col))
        .cloned()
        .collect();
    if !forbidden.is_empty() {
        return Err(picard(format!(
            "Illegal ReadGroup tags in library params(barcode params) file({}) Offending headers = {}",
            absolute(path),
            forbidden.join(", ")
        )));
    }
    for col in &rg_cols {
        if col.len() != 2 {
            return Err(picard(format!(
                "Column label ({col}) unrecognized.  Library params(barcode params) can only \
                 contain the columns (OUTPUT, LIBRARY_NAME, SAMPLE_ALIAS, BARCODE, BARCODE_<X> \
                 where X is a positive integer) OR two letter RG tags!"
            )));
        }
    }

    let mut seen: HashSet<Option<String>> = HashSet::new();
    let mut targets = Vec::new();
    while let Some(row) = parser.next_row()? {
        let barcode_values: Option<Vec<String>> = if bc_cols.is_empty() {
            None
        } else {
            let mut vals = Vec::with_capacity(bc_cols.len());
            for col in &bc_cols {
                vals.push(parser.field(&row, col)?.unwrap_or("").to_owned());
            }
            Some(vals)
        };
        let key = match &barcode_values {
            None => None,
            Some(vals) if vals.iter().any(|v| v == "N") => None,
            Some(vals) => Some(vals.concat()),
        };
        if !seen.insert(key.clone()) {
            let shown = key.as_deref().unwrap_or("null");
            return Err(picard(format!(
                "Row for barcode {shown} appears more than once in LIBRARY_PARAMS or BARCODE_PARAMS file {}",
                path.display()
            )));
        }
        let mut params = build_header_params(opts, barcode_values.as_deref());
        for tag in &rg_cols {
            params.push((tag.clone(), parser.field(&row, tag)?.map(str::to_owned)));
        }
        let mut out_path = PathBuf::from(
            parser
                .field(&row, "OUTPUT")?
                .ok_or_else(|| named(format!("missing OUTPUT in {}", path.display())))?,
        );
        if let Some(tile) = opts.process_single_tile {
            let name = out_path
                .file_name()
                .map(|n| format!("{tile}.{}", n.to_string_lossy()))
                .unwrap_or_else(|| format!("{tile}.out.bam"));
            out_path = match out_path.parent() {
                Some(p) if !p.as_os_str().is_empty() => p.join(name),
                _ => PathBuf::from(name),
            };
        }
        let sample_alias = parser
            .field(&row, "SAMPLE_ALIAS")?
            .ok_or_else(|| named(format!("missing SAMPLE_ALIAS in {}", path.display())))?;
        let library_name = parser.field(&row, "LIBRARY_NAME")?;
        let header = build_sam_header(opts, sample_alias, library_name, &params)?;
        targets.push(SamTarget {
            key,
            path: out_path,
            header,
        });
        if targets.len() > MAX_FILES {
            return Err(named(format!(
                "LIBRARY_PARAMS holds more than {MAX_FILES} rows"
            )));
        }
    }
    if targets.is_empty() {
        return Err(picard(format!(
            "LIBRARY_PARAMS(BARCODE_PARAMS) file {} does have any data rows.",
            path.display()
        )));
    }
    Ok(targets)
}

/// Sink for one or more SAM/BAM/CRAM targets.
enum OutputSink {
    Fanout(Fanout),
    Mixed {
        fanout: Option<Fanout>,
        /// Per target index: either `Ok(fanout_idx)` or `Err(cram_idx)`.
        map: Vec<std::result::Result<usize, usize>>,
        crams: Vec<CramWriter>,
        create_md5: bool,
    },
}

impl OutputSink {
    fn open(targets: &[SamTarget], opts: &Options) -> Result<Self> {
        let has_cram = targets
            .iter()
            .any(|t| WriteFormat::of(&t.path) == WriteFormat::Cram);
        let empty_header = sam::Header::default();
        if !has_cram {
            let mut fanout = Fanout::new(opts.writer, &empty_header, Vec::new(), None)?;
            for (i, target) in targets.iter().enumerate() {
                let fmt = match WriteFormat::of(&target.path) {
                    WriteFormat::Sam => FanoutFormat::Sam,
                    WriteFormat::Bam | WriteFormat::Cram => FanoutFormat::Bam,
                };
                let what = target.key.as_deref().unwrap_or("unmatched");
                fanout.create(&target.path, &format!("{what} ({i})"), &target.header, fmt)?;
            }
            return Ok(Self::Fanout(fanout));
        }

        let mut fanout = None;
        let mut map = Vec::with_capacity(targets.len());
        let mut crams = Vec::new();
        for (i, target) in targets.iter().enumerate() {
            match WriteFormat::of(&target.path) {
                WriteFormat::Cram => {
                    if opts.writer.create_index {
                        return Err(cram_writer::index_refusal(&target.path.to_string_lossy()));
                    }
                    let cram_opts = CramOptions::default();
                    let writer = CramWriter::create(
                        &target.path,
                        opts.reference.as_deref(),
                        &target.header,
                        &cram_opts,
                    )?;
                    let idx = crams.len();
                    crams.push(writer);
                    map.push(Err(idx));
                }
                WriteFormat::Sam | WriteFormat::Bam => {
                    let f = match fanout.as_mut() {
                        Some(f) => f,
                        None => fanout.insert(Fanout::new(
                            opts.writer,
                            &empty_header,
                            Vec::new(),
                            None,
                        )?),
                    };
                    let fmt = if WriteFormat::of(&target.path) == WriteFormat::Sam {
                        FanoutFormat::Sam
                    } else {
                        FanoutFormat::Bam
                    };
                    let what = target.key.as_deref().unwrap_or("unmatched");
                    let idx =
                        f.create(&target.path, &format!("{what} ({i})"), &target.header, fmt)?;
                    map.push(Ok(idx));
                }
            }
        }
        Ok(Self::Mixed {
            fanout,
            map,
            crams,
            create_md5: opts.writer.create_md5,
        })
    }

    fn write(&mut self, target_idx: usize, record: &RawRecord) -> Result<()> {
        match self {
            Self::Fanout(f) => f.write(target_idx, record),
            Self::Mixed {
                fanout, map, crams, ..
            } => match map[target_idx] {
                Ok(fi) => fanout.as_mut().expect("fanout created").write(fi, record),
                Err(ci) => crams[ci].write(record),
            },
        }
    }

    fn finish(self) -> Result<()> {
        match self {
            Self::Fanout(f) => {
                f.finish()?;
                Ok(())
            }
            Self::Mixed {
                fanout,
                crams,
                create_md5,
                ..
            } => {
                if let Some(f) = fanout {
                    f.finish()?;
                }
                for writer in crams {
                    cram_writer::finish(writer, create_md5)?;
                }
                Ok(())
            }
        }
    }
}

/// Convert one cluster to 1 or 2 unaligned `RawRecord`s, matching
/// `ClusterDataToSamConverter`.
struct SamConverter {
    encoder: ReadNameEncoder,
    read_group_id: String,
    is_paired: bool,
    has_sample_barcode: bool,
    template_indices: Vec<usize>,
    barcode_indices: Vec<usize>,
    molecular_indices: Vec<usize>,
    adapter_marker: Option<AdapterMarker>,
    barcode_strategy: PopulateBarcode,
    include_barcode_quality: bool,
    mi_tag: Option<[u8; 2]>,
    mi_qual_tag: Option<[u8; 2]>,
    per_mi_tags: Vec<[u8; 2]>,
}

fn parse_two_byte_tag(name: &str, opt: &str) -> Result<Option<[u8; 2]>> {
    if name.is_empty() {
        return Ok(None);
    }
    let b = name.as_bytes();
    if b.len() != 2 {
        return Err(Error::Usage(format!(
            "{opt}={name}: SAM tag must be 2 ASCII characters"
        )));
    }
    Ok(Some([b[0], b[1]]))
}

fn convert_missing_to_n(bytes: &[u8]) -> String {
    bytes
        .iter()
        .map(|&b| if b == b'.' { 'N' } else { char::from(b) })
        .collect()
}

fn phred_to_fastq_string(quals: &[u8]) -> Result<String> {
    let mut s = String::with_capacity(quals.len());
    for &q in quals {
        if q > 93 {
            return Err(named(format!("quality score {q} outside 0..=93")));
        }
        s.push(char::from(q + 33));
    }
    Ok(s)
}

impl SamConverter {
    fn new(opts: &Options, descriptors: &[(u32, Kind)]) -> Result<Self> {
        let mut template_indices = Vec::new();
        let mut barcode_indices = Vec::new();
        let mut molecular_indices = Vec::new();
        for (i, &(_, kind)) in descriptors.iter().enumerate() {
            match kind {
                Kind::Template => template_indices.push(i),
                Kind::Barcode => barcode_indices.push(i),
                Kind::MolecularIndex => molecular_indices.push(i),
                Kind::Skip => {}
            }
        }
        if template_indices.is_empty() {
            return Err(named(
                "READ_STRUCTURE has no template (T) read for IlluminaBasecallsToSam",
            ));
        }
        let adapter_marker = parse_adapters(
            &opts.adapters_to_check,
            opts.five_prime_adapter.as_deref(),
            opts.three_prime_adapter.as_deref(),
        )?;
        let mi_tag = parse_two_byte_tag(&opts.molecular_index_tag, "MOLECULAR_INDEX_TAG")?;
        let mi_qual_tag = parse_two_byte_tag(
            &opts.molecular_index_quality_tag,
            "MOLECULAR_INDEX_BASE_QUALITY_TAG",
        )?;
        let mut per_mi_tags = Vec::with_capacity(opts.tag_per_molecular_index.len());
        for t in &opts.tag_per_molecular_index {
            let tag = parse_two_byte_tag(t, "TAG_PER_MOLECULAR_INDEX")?.ok_or_else(|| {
                Error::Usage("TAG_PER_MOLECULAR_INDEX cannot be empty".to_owned())
            })?;
            per_mi_tags.push(tag);
        }
        Ok(Self {
            encoder: ReadNameEncoder::illumina(&opts.run_barcode),
            read_group_id: opts.read_group_id.clone(),
            is_paired: template_indices.len() == 2,
            has_sample_barcode: !barcode_indices.is_empty(),
            template_indices,
            barcode_indices,
            molecular_indices,
            adapter_marker,
            barcode_strategy: opts.barcode_population_strategy,
            include_barcode_quality: opts.include_barcode_quality,
            mi_tag,
            mi_qual_tag,
            per_mi_tags,
        })
    }

    fn convert(&mut self, cluster: &OwnedCluster) -> Result<Vec<RawRecord>> {
        let read_name = self.encoder.read_name(
            cluster.lane,
            cluster.tile,
            cluster.x,
            cluster.y,
            cluster.pf,
            cluster.barcode.as_deref(),
            None,
        );

        let unmatched_barcode = if self.has_sample_barcode {
            let raw_parts: Vec<&[u8]> = self
                .barcode_indices
                .iter()
                .map(|&i| cluster.read_bases(i))
                .collect();
            let populate = match self.barcode_strategy {
                PopulateBarcode::Always => true,
                PopulateBarcode::OrphansOnly => cluster.barcode.is_none(),
                PopulateBarcode::InexactMatch => {
                    let raw_concat: String = raw_parts
                        .iter()
                        .flat_map(|p| p.iter().map(|&b| char::from(b)))
                        .collect();
                    cluster.barcode.as_deref() != Some(raw_concat.as_str())
                }
            };
            if populate {
                let joined = raw_parts
                    .iter()
                    .map(|p| convert_missing_to_n(p))
                    .collect::<Vec<_>>()
                    .join("-");
                Some(joined)
            } else {
                None
            }
        } else {
            None
        };

        let barcode_quality = if unmatched_barcode.is_some() && self.include_barcode_quality {
            let mut parts = Vec::with_capacity(self.barcode_indices.len());
            for &i in &self.barcode_indices {
                parts.push(phred_to_fastq_string(cluster.read_quals(i))?);
            }
            Some(parts.join("~"))
        } else {
            None
        };

        let mut mi_seqs = Vec::with_capacity(self.molecular_indices.len());
        let mut mi_quals = Vec::with_capacity(self.molecular_indices.len());
        for &i in &self.molecular_indices {
            mi_seqs.push(convert_missing_to_n(cluster.read_bases(i)));
            mi_quals.push(phred_to_fastq_string(cluster.read_quals(i))?);
        }

        // Compute adapter XT marks (paired or single).
        let (xt1, xt2) = if let Some(marker) = self.adapter_marker.as_mut() {
            if self.is_paired {
                marker.mark_pair(
                    cluster.read_bases(self.template_indices[0]),
                    cluster.read_bases(self.template_indices[1]),
                )
            } else {
                (
                    marker.mark_single(cluster.read_bases(self.template_indices[0])),
                    None,
                )
            }
        } else {
            (None, None)
        };

        let rg_value = format!("{}.{}", self.read_group_id, cluster.lane);
        let mut out = Vec::with_capacity(self.template_indices.len());

        for (pos, &ti) in self.template_indices.iter().enumerate() {
            let raw_bases = cluster.read_bases(ti);
            let quals = cluster.read_quals(ti);
            let mut bases = Vec::with_capacity(raw_bases.len());
            for &b in raw_bases {
                bases.push(if b == b'.' {
                    b'N'
                } else {
                    b.to_ascii_uppercase()
                });
            }

            let mut flags: u16 = 0x4; // unmapped
            if !cluster.pf {
                flags |= 0x200; // vendor QC fail
            }
            if self.is_paired {
                flags |= 0x1 | 0x8; // paired + mate unmapped
                if pos == 0 {
                    flags |= 0x40;
                } else {
                    flags |= 0x80;
                }
            }

            let mut tags = Tags::default();
            if is_solexa_noise(&bases) {
                tags.set(*b"XN", TagValue::Int(1));
            }
            tags.set(*b"RG", TagValue::String(rg_value.as_bytes().to_vec()));
            if let Some(bc) = &unmatched_barcode {
                tags.set(*b"BC", TagValue::String(bc.as_bytes().to_vec()));
                if let Some(qt) = &barcode_quality {
                    tags.set(*b"QT", TagValue::String(qt.as_bytes().to_vec()));
                }
            }
            if !mi_seqs.is_empty() {
                if let Some(tag) = self.mi_tag {
                    tags.set(tag, TagValue::String(mi_seqs.join("-").into_bytes()));
                }
                if let Some(tag) = self.mi_qual_tag {
                    tags.set(tag, TagValue::String(mi_quals.join("-").into_bytes()));
                }
                for (tag, seq) in self.per_mi_tags.iter().zip(mi_seqs.iter()) {
                    tags.set(*tag, TagValue::String(seq.as_bytes().to_vec()));
                }
            }
            let xt = if pos == 0 { xt1 } else { xt2 };
            if let Some(v) = xt {
                tags.set(*b"XT", TagValue::Int(i64::from(v)));
            }

            let rec = RawRecord::from_fields(&Fields {
                name: read_name.as_bytes(),
                flags,
                reference_id: -1,
                alignment_start: 0,
                mapping_quality: 0,
                cigar: &[],
                mate_reference_id: -1,
                mate_alignment_start: 0,
                template_length: 0,
                bases: &bases,
                qualities: Some(quals),
                tags: &tags,
            })
            .map_err(Error::Record)?;
            out.push(rec);
        }
        Ok(out)
    }
}

/// Run `IlluminaBasecallsToSam`.
pub fn collect(opts: &Options, header: &str) -> Result<ToolOutput> {
    assert_directory_is_readable(&opts.basecalls_dir)?;
    if let Some(dir) = &opts.barcodes_dir {
        assert_directory_is_readable(dir)?;
    }

    let targets = if let Some(out_path) = &opts.output {
        let sample = opts.sample_alias.as_deref().expect("validated above");
        let params = build_header_params(opts, None);
        let sam_header = build_sam_header(opts, sample, opts.library_name.as_deref(), &params)?;
        vec![SamTarget {
            key: None,
            path: out_path.clone(),
            header: sam_header,
        }]
    } else {
        let lp = opts.library_params.as_deref().expect("validated above");
        parse_library_params(opts, lp)?
    };

    let demultiplex = opts.read_structure.has_sample_barcode();

    let mut inline_matcher: Option<InlineMatcher> = if opts.match_barcodes_inline && demultiplex {
        let params_path = opts.input_params_file.as_deref().ok_or_else(|| {
            Error::Usage("LIBRARY_PARAMS is required for MATCH_BARCODES_INLINE".to_owned())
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

    let mut key_to_target: HashMap<Option<String>, usize> = HashMap::with_capacity(targets.len());
    for (idx, t) in targets.iter().enumerate() {
        key_to_target.insert(t.key.clone(), idx);
    }

    let mut converter = SamConverter::new(opts, &plan.output_descriptors)?;
    let mut sink = OutputSink::open(&targets, opts)?;
    let encoder = ReadNameEncoder::illumina(&opts.run_barcode);

    plan.process(
        demultiplex,
        opts.include_non_pf_reads,
        opts.ignore_unexpected_barcodes,
        opts.sort,
        &key_to_target,
        inline_matcher.as_mut(),
        |c| encoder.short_name(c.lane, c.tile, c.x, c.y),
        |target_idx, cluster| {
            let records = converter.convert(&cluster)?;
            for rec in &records {
                sink.write(target_idx, rec)?;
            }
            Ok(())
        },
    )?;

    sink.finish()?;

    if let (Some(metrics_path), Some(inline)) = (&opts.metrics_file, &inline_matcher) {
        let _ = inline.write_metrics(metrics_path, header)?;
    }

    Ok(ToolOutput::default())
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
            std::env::temp_dir().join(format!("bammetrics-ib2sam-{name}-{}", std::process::id()));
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
    fn non_barcoded_run_writes_sam() {
        let dir = scratch("non_barcoded");
        let out = dir.join("out.sam");
        let args = vec![
            format!("BASECALLS_DIR={}", fixture_25t8b25t().display()),
            "LANE=1".into(),
            "READ_STRUCTURE=25T8S25T".into(),
            format!("OUTPUT={}", out.display()),
            "RUN_BARCODE=run15".into(),
            "SAMPLE_ALIAS=S1".into(),
            "SEQUENCING_CENTER=BI".into(),
        ];
        let inv = parse(&args);
        let opts = Options::from_invocation(&inv).unwrap();
        collect(&opts, &inv.command).unwrap();
        let text = fs::read_to_string(&out).unwrap();
        assert!(text.contains("@HD\tVN:1.6\tSO:queryname"));
        assert!(text.contains("@RG\tID:run15.1\tSM:S1\tPL:ILLUMINA\tPU:run15.1\tCN:BI"));
        assert!(text.lines().any(|l| !l.starts_with('@')));
    }

    #[test]
    fn barcoded_run_requires_library_params() {
        let dir = scratch("barcoded_req");
        let args = vec![
            format!("BASECALLS_DIR={}", fixture_25t8b25t().display()),
            "LANE=1".into(),
            "READ_STRUCTURE=25T8B25T".into(),
            format!("OUTPUT={}", dir.join("out.bam").display()),
            "RUN_BARCODE=run15".into(),
            "SAMPLE_ALIAS=S1".into(),
        ];
        let inv = parse(&args);
        let err = Options::from_invocation(&inv).unwrap_err().to_string();
        assert!(err.contains("BARCODE_PARAMS or LIBRARY_PARAMS is missing"));
    }

    #[test]
    fn inline_demux_writes_sam_files_and_metrics() {
        let dir = scratch("inline_demux");
        let lp = dir.join("library.params");
        let b1 = dir.join("bc1.sam");
        let bn = dir.join("unmatched.sam");
        let metrics = dir.join("metrics.txt");
        fs::write(
            &lp,
            format!(
                "BARCODE_1\tOUTPUT\tSAMPLE_ALIAS\tLIBRARY_NAME\n\
                 CAACTCTC\t{}\tS_CAACTCTC\tL_CAACTCTC\n\
                 N\t{}\tS_N\tL_N\n",
                b1.display(),
                bn.display()
            ),
        )
        .unwrap();
        let args = vec![
            format!("BASECALLS_DIR={}", fixture_25t8b25t().display()),
            "LANE=1".into(),
            "READ_STRUCTURE=25T8B25T".into(),
            format!("LIBRARY_PARAMS={}", lp.display()),
            "RUN_BARCODE=run15".into(),
            "SEQUENCING_CENTER=BI".into(),
            "MATCH_BARCODES_INLINE=true".into(),
            format!("METRICS_FILE={}", metrics.display()),
        ];
        let inv = parse(&args);
        let opts = Options::from_invocation(&inv).unwrap();
        collect(&opts, &inv.command).unwrap();
        let s1 = fs::read_to_string(&b1).unwrap();
        let sn = fs::read_to_string(&bn).unwrap();
        assert!(s1.contains("SM:S_CAACTCTC\tLB:L_CAACTCTC"));
        assert!(sn.contains("BC:Z:"));
        let m = fs::read_to_string(&metrics).unwrap();
        assert!(m.contains("CAACTCTC"));
    }

    #[test]
    fn ninety_six_barcode_demux_uses_bounded_fanout() {
        let dir = scratch("96bc_sam");
        let lp = dir.join("library.params");
        let bases = *b"ACGT";
        let mut text = String::from("BARCODE_1\tOUTPUT\tSAMPLE_ALIAS\tLIBRARY_NAME\n");
        for i in 0..95usize {
            let mut bc = String::with_capacity(8);
            let mut n = i;
            for _ in 0..8 {
                bc.push(char::from(bases[n & 3]));
                n >>= 2;
            }
            let out = dir.join(format!("s_{i:02}.bam"));
            text.push_str(&format!("{bc}\t{}\tS{i}\tL{i}\n", out.display()));
        }
        let unmatched = dir.join("unmatched.bam");
        text.push_str(&format!("N\t{}\tSUN\tLUN\n", unmatched.display()));
        fs::write(&lp, text).unwrap();
        let args = vec![
            format!("BASECALLS_DIR={}", fixture_25t8b25t().display()),
            "LANE=1".into(),
            "READ_STRUCTURE=25T8B25T".into(),
            format!("LIBRARY_PARAMS={}", lp.display()),
            "RUN_BARCODE=run15".into(),
            "SEQUENCING_CENTER=BI".into(),
            "MATCH_BARCODES_INLINE=true".into(),
        ];
        let inv = parse(&args);
        let opts = Options::from_invocation(&inv).unwrap();
        collect(&opts, &inv.command).unwrap();
        assert!(unmatched.exists());
        assert!(dir.join("s_94.bam").exists());
    }
}
