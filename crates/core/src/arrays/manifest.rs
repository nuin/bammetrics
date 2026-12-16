//! Illumina text manifest (`.csv`) and extended manifest (`.extended.csv`)
//! reader and record-building logic, matching Picard 3.5.0's
//! `IlluminaManifest`, `IlluminaManifestRecord`,
//! `Build37ExtendedIlluminaManifest`, `Build37ExtendedIlluminaManifestRecord`,
//! and `Build37ExtendedIlluminaManifestRecordCreator`.

use std::collections::{BTreeSet, HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

use crate::arrays::bpm::{IlluminaStrand, RefStrand};
use crate::error::{Error, Result};
use crate::indexed_fasta::IndexedFasta;
use crate::liftover::{ChainSet, Lifter, Query};

/// Maximum line length for manifest CSV files (4 MiB).
pub const MAX_MANIFEST_LINE_BYTES: usize = 4 << 20;
/// Maximum assay records read from a manifest (10 million).
pub const MAX_MANIFEST_RECORDS: usize = 10_000_000;

pub const BUILD_37: &str = "37";

pub const ILLUMINA_ID_HEADER: &str = "IlmnID";
pub const NAME_HEADER: &str = "Name";
pub const ILLUMINA_STRAND_HEADER: &str = "IlmnStrand";
pub const SNP_HEADER: &str = "SNP";
pub const ADDRESS_A_ID_HEADER: &str = "AddressA_ID";
pub const ALLELE_A_PROBE_SEQ_HEADER: &str = "AlleleA_ProbeSeq";
pub const ADDRESS_B_ID_HEADER: &str = "AddressB_ID";
pub const ALLELE_B_PROBE_SEQ_HEADER: &str = "AlleleB_ProbeSeq";
pub const GENOME_BUILD_HEADER: &str = "GenomeBuild";
pub const CHROMOSOME_HEADER: &str = "Chr";
pub const MAP_INFO_HEADER: &str = "MapInfo";
pub const PLOIDY_HEADER: &str = "Ploidy";
pub const SPECIES_HEADER: &str = "Species";
pub const SOURCE_HEADER: &str = "Source";
pub const SOURCE_VERSION_HEADER: &str = "SourceVersion";
pub const SOURCE_STRAND_HEADER: &str = "SourceStrand";
pub const SOURCE_SEQ_HEADER: &str = "SourceSeq";
pub const TOP_GENOMIC_SEQ_HEADER: &str = "TopGenomicSeq";
pub const BEAD_SET_ID_HEADER: &str = "BeadSetID";
pub const EXP_CLUSTERS_HEADER: &str = "Exp_Clusters";
pub const REF_STRAND_HEADER: &str = "RefStrand";
pub const INTENSITY_ONLY_HEADER: &str = "Intensity_Only";

pub const MANIFEST_FILE_HEADER_NAMES: &[&str] = &[
    ILLUMINA_ID_HEADER,
    NAME_HEADER,
    ILLUMINA_STRAND_HEADER,
    SNP_HEADER,
    ADDRESS_A_ID_HEADER,
    ALLELE_A_PROBE_SEQ_HEADER,
    ADDRESS_B_ID_HEADER,
    ALLELE_B_PROBE_SEQ_HEADER,
    GENOME_BUILD_HEADER,
    CHROMOSOME_HEADER,
    MAP_INFO_HEADER,
    PLOIDY_HEADER,
    SPECIES_HEADER,
    SOURCE_HEADER,
    SOURCE_VERSION_HEADER,
    SOURCE_STRAND_HEADER,
    SOURCE_SEQ_HEADER,
    TOP_GENOMIC_SEQ_HEADER,
    BEAD_SET_ID_HEADER,
    EXP_CLUSTERS_HEADER,
    REF_STRAND_HEADER,
    INTENSITY_ONLY_HEADER,
];

pub const EXTENDED_MANIFEST_HEADERS: &[&str] = &[
    "build37Chr",
    "build37Pos",
    "build37RefAllele",
    "build37AlleleA",
    "build37AlleleB",
    "build37Rsid",
    "build37Flag",
];

pub const EXTENDED_MANIFEST_VERSION_HEADER: &str = "CreateExtendedIlluminaManifest.version";
pub const EXTENDED_MANIFEST_TARGET_BUILD_HEADER: &str = "Target Build";
pub const EXTENDED_MANIFEST_TARGET_REFERENCE_HEADER: &str = "Target Reference File";
pub const EXTENDED_MANIFEST_CLUSTER_FILE_HEADER: &str = "Cluster File";
pub const EXTENDED_MANIFEST_DBSNP_FILE_HEADER: &str = "dbSNP File";
pub const EXTENDED_MANIFEST_SUPPORTED_BUILD_HEADER: &str = "Supported Build";
pub const EXTENDED_MANIFEST_SUPPORTED_REFERENCE_HEADER: &str = "Supported Reference File";
pub const EXTENDED_MANIFEST_SUPPORTED_CHAIN_FILE_HEADER: &str = "Supported Chain File";

pub const ILLUMINA_FLAGGED_BAD_CHR: &str = "0";

/// Validation status flag on an extended manifest record
/// (`Build37ExtendedIlluminaManifestRecord.Flag`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ExtendedFlag {
    Pass,
    Dupe,
    IlluminaFlagged,
    LiftoverFailed,
    UnsupportedGenomeBuild,
    ProbeSequenceMismatch,
    MissingAlleleBProbeseq,
    SourceSequenceInvalid,
    IndelNotFound,
    IndelConflict,
    // Deprecated flags kept for reading existing extended manifests.
    ProbeSequenceStrandInvalid,
    SourceSequenceMismatch,
    SourceSequenceStrandInvalid,
    SequenceMismatch,
    IndelSeqMismatch,
    IndelExtensionError,
}

impl ExtendedFlag {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Pass => "PASS",
            Self::Dupe => "DUPE",
            Self::IlluminaFlagged => "ILLUMINA_FLAGGED",
            Self::LiftoverFailed => "LIFTOVER_FAILED",
            Self::UnsupportedGenomeBuild => "UNSUPPORTED_GENOME_BUILD",
            Self::ProbeSequenceMismatch => "PROBE_SEQUENCE_MISMATCH",
            Self::MissingAlleleBProbeseq => "MISSING_ALLELE_B_PROBESEQ",
            Self::SourceSequenceInvalid => "SOURCE_SEQUENCE_INVALID",
            Self::IndelNotFound => "INDEL_NOT_FOUND",
            Self::IndelConflict => "INDEL_CONFLICT",
            Self::ProbeSequenceStrandInvalid => "PROBE_SEQUENCE_STRAND_INVALID",
            Self::SourceSequenceMismatch => "SOURCE_SEQUENCE_MISMATCH",
            Self::SourceSequenceStrandInvalid => "SOURCE_SEQUENCE_STRAND_INVALID",
            Self::SequenceMismatch => "SEQUENCE_MISMATCH",
            Self::IndelSeqMismatch => "INDEL_SEQ_MISMATCH",
            Self::IndelExtensionError => "INDEL_EXTENSION_ERROR",
        }
    }

    pub fn parse(s: &str) -> std::result::Result<Self, String> {
        match s {
            "PASS" => Ok(Self::Pass),
            "DUPE" => Ok(Self::Dupe),
            "ILLUMINA_FLAGGED" => Ok(Self::IlluminaFlagged),
            "LIFTOVER_FAILED" => Ok(Self::LiftoverFailed),
            "UNSUPPORTED_GENOME_BUILD" => Ok(Self::UnsupportedGenomeBuild),
            "PROBE_SEQUENCE_MISMATCH" => Ok(Self::ProbeSequenceMismatch),
            "MISSING_ALLELE_B_PROBESEQ" => Ok(Self::MissingAlleleBProbeseq),
            "SOURCE_SEQUENCE_INVALID" => Ok(Self::SourceSequenceInvalid),
            "INDEL_NOT_FOUND" => Ok(Self::IndelNotFound),
            "INDEL_CONFLICT" => Ok(Self::IndelConflict),
            "PROBE_SEQUENCE_STRAND_INVALID" => Ok(Self::ProbeSequenceStrandInvalid),
            "SOURCE_SEQUENCE_MISMATCH" => Ok(Self::SourceSequenceMismatch),
            "SOURCE_SEQUENCE_STRAND_INVALID" => Ok(Self::SourceSequenceStrandInvalid),
            "SEQUENCE_MISMATCH" => Ok(Self::SequenceMismatch),
            "INDEL_SEQ_MISMATCH" => Ok(Self::IndelSeqMismatch),
            "INDEL_EXTENSION_ERROR" => Ok(Self::IndelExtensionError),
            other => Err(format!("Unknown extended manifest flag: '{other}'")),
        }
    }

    pub fn is_fail(self) -> bool {
        !matches!(self, Self::Pass | Self::Dupe)
    }

    pub fn is_dupe(self) -> bool {
        self == Self::Dupe
    }
}

/// One record from the `[Assay]` section of an Illumina manifest.
#[derive(Clone, Debug)]
pub struct IlluminaManifestRecord {
    pub original_line: Vec<String>,
    pub index: usize,
    pub ilmn_id: String,
    pub name: String,
    pub ilmn_strand: IlluminaStrand,
    pub snp: String,
    pub address_a_id: String,
    pub allele_a_probe_seq: String,
    pub address_b_id: String,
    pub allele_b_probe_seq: Option<String>,
    pub genome_build: String,
    pub major_genome_build: String,
    pub raw_chr: String,
    pub position: i32,
    pub ploidy: String,
    pub species: String,
    pub source: String,
    pub source_version: String,
    pub source_strand: IlluminaStrand,
    pub source_seq: String,
    pub top_genomic_seq: String,
    pub bead_set_id: Option<i32>,
    pub exp_clusters: Option<String>,
    pub ref_strand: RefStrand,
    pub intensity_only: bool,
    pub is_indel: bool,
    pub is_ambiguous: bool,
}

impl IlluminaManifestRecord {
    /// `IlluminaManifestRecord.getChr()`: maps `"XY"` to `"X"`.
    pub fn chr(&self) -> &str {
        if self.raw_chr.trim() == "XY" {
            "X"
        } else {
            &self.raw_chr
        }
    }

    pub fn is_snp(&self) -> bool {
        !self.is_indel
    }

    pub fn line(&self) -> String {
        self.original_line.join(",")
    }
}

/// Parsed Illumina text manifest (header + assay records).
#[derive(Clone, Debug)]
pub struct IlluminaManifest {
    pub header_contents: Vec<Vec<String>>,
    pub descriptor_file_name: Option<String>,
    pub assay_format: Option<String>,
    pub date_manufactured: Option<String>,
    pub loci_count: usize,
    pub assay_header_names: Vec<String>,
    pub assay_header_index: HashMap<String, usize>,
    pub records: Vec<IlluminaManifestRecord>,
}

/// One extended manifest record (`Build37ExtendedIlluminaManifestRecord`).
#[derive(Clone, Debug)]
pub struct ExtendedManifestRecord {
    pub base: IlluminaManifestRecord,
    pub b37_chr: String,
    pub b37_pos: Option<i32>,
    pub snp_ref_allele: String,
    pub snp_allele_a: String,
    pub snp_allele_b: String,
    pub rs_id: Option<String>,
    pub flag: ExtendedFlag,
    pub reference_strand: Option<RefStrand>,
}

impl ExtendedManifestRecord {
    pub fn is_fail(&self) -> bool {
        self.flag.is_fail()
    }

    pub fn is_dupe(&self) -> bool {
        self.flag.is_dupe()
    }

    /// Format the extended CSV line matching Picard 3.5.0's
    /// `Build37ExtendedIlluminaManifestRecord.getLine()`, which uses
    /// `String.join(",", extensions)` (so `None` for `b37_pos` or `rs_id`
    /// serializes as `"null"`).
    pub fn line(&self) -> String {
        let pos_str = self
            .b37_pos
            .map_or_else(|| "null".to_owned(), |p| p.to_string());
        let rsid_str = self.rs_id.as_deref().unwrap_or("null");
        format!(
            "{},{},{},{},{},{},{},{}",
            self.base.line(),
            self.b37_chr,
            pos_str,
            self.snp_ref_allele,
            self.snp_allele_a,
            self.snp_allele_b,
            rsid_str,
            self.flag.as_str()
        )
    }
}

/// Parsed extended manifest (`.extended.csv`), used by `GtcToVcf`.
#[derive(Clone, Debug)]
pub struct ExtendedIlluminaManifest {
    pub header_contents: Vec<Vec<String>>,
    pub descriptor_file_name: Option<String>,
    pub assay_format: Option<String>,
    pub date_manufactured: Option<String>,
    pub loci_count: usize,
    pub assay_header_names: Vec<String>,
    pub records: Vec<ExtendedManifestRecord>,
}

impl ExtendedIlluminaManifest {
    pub fn read(path: &Path) -> Result<Self> {
        let parsed = read_manifest_internal(path, true)?;
        let mut records = Vec::with_capacity(parsed.raw_rows.len());
        for (idx, row) in parsed.raw_rows.into_iter().enumerate() {
            let base = build_manifest_record(path, &parsed.assay_header_index, &row, idx)?;
            let end = row.len();
            if end < 7 {
                return Err(Error::Metric(format!(
                    "{}: extended manifest row {idx} has fewer than 7 columns",
                    path.display()
                )));
            }
            let flag = ExtendedFlag::parse(&row[end - 1])
                .map_err(|m| Error::Metric(format!("{}: {m}", path.display())))?;
            let (b37_chr, b37_pos, snp_ref_allele, snp_allele_a, snp_allele_b, rs_id) =
                if !flag.is_fail() {
                    (
                        row[end - 7].clone(),
                        row[end - 6].parse::<i32>().ok(),
                        row[end - 5].clone(),
                        row[end - 4].clone(),
                        row[end - 3].clone(),
                        Some(row[end - 2].clone()),
                    )
                } else {
                    (
                        "0".to_owned(),
                        Some(0),
                        String::new(),
                        String::new(),
                        String::new(),
                        Some(String::new()),
                    )
                };
            records.push(ExtendedManifestRecord {
                base,
                b37_chr,
                b37_pos,
                snp_ref_allele,
                snp_allele_a,
                snp_allele_b,
                rs_id,
                flag,
                reference_strand: None,
            });
        }
        Ok(Self {
            header_contents: parsed.header_contents,
            descriptor_file_name: parsed.descriptor_file_name,
            assay_format: parsed.assay_format,
            date_manufactured: parsed.date_manufactured,
            loci_count: parsed.loci_count,
            assay_header_names: parsed.assay_header_names,
            records,
        })
    }

    pub fn extended_manifest_version(&self) -> String {
        let mut version = "?".to_owned();
        for row in &self.header_contents {
            if row.first().map(String::as_str) == Some(EXTENDED_MANIFEST_VERSION_HEADER)
                && let Some(v) = row.get(1)
            {
                version = v.clone();
            }
        }
        version
    }
}

impl IlluminaManifest {
    pub fn read(path: &Path) -> Result<Self> {
        let parsed = read_manifest_internal(path, false)?;
        let mut records = Vec::with_capacity(parsed.raw_rows.len());
        for (idx, row) in parsed.raw_rows.into_iter().enumerate() {
            records.push(build_manifest_record(
                path,
                &parsed.assay_header_index,
                &row,
                idx,
            )?);
        }
        Ok(Self {
            header_contents: parsed.header_contents,
            descriptor_file_name: parsed.descriptor_file_name,
            assay_format: parsed.assay_format,
            date_manufactured: parsed.date_manufactured,
            loci_count: parsed.loci_count,
            assay_header_names: parsed.assay_header_names,
            assay_header_index: parsed.assay_header_index,
            records,
        })
    }
}

struct ParsedRawManifest {
    header_contents: Vec<Vec<String>>,
    descriptor_file_name: Option<String>,
    assay_format: Option<String>,
    date_manufactured: Option<String>,
    loci_count: usize,
    assay_header_names: Vec<String>,
    assay_header_index: HashMap<String, usize>,
    raw_rows: Vec<Vec<String>>,
}

/// Split one CSV line matching Picard's `CsvInputParser`: comma-separated,
/// respecting double-quoted fields and preserving trailing empty fields.
pub(crate) fn parse_csv_line(line: &str) -> Vec<String> {
    let mut fields = Vec::new();
    let mut cur = String::new();
    let mut chars = line.chars().peekable();
    let mut in_quotes = false;
    while let Some(c) = chars.next() {
        if in_quotes {
            if c == '"' {
                if chars.peek() == Some(&'"') {
                    chars.next();
                    cur.push('"');
                } else {
                    in_quotes = false;
                }
            } else {
                cur.push(c);
            }
        } else if c == ',' {
            fields.push(std::mem::take(&mut cur));
        } else if c == '"' && cur.is_empty() {
            in_quotes = true;
        } else {
            cur.push(c);
        }
    }
    fields.push(cur);
    fields
}

fn read_capped_line<R: BufRead>(
    reader: &mut R,
    path: &Path,
    buf: &mut Vec<u8>,
) -> Result<Option<String>> {
    buf.clear();
    let mut total = 0usize;
    loop {
        let avail = reader.fill_buf().map_err(|source| Error::Input {
            path: path.to_path_buf(),
            source,
        })?;
        if avail.is_empty() {
            if total == 0 {
                return Ok(None);
            }
            break;
        }
        if let Some(nl) = avail.iter().position(|&b| b == b'\n') {
            let take = nl + 1;
            if total + take > MAX_MANIFEST_LINE_BYTES {
                return Err(Error::Metric(format!(
                    "{}: manifest line exceeds {MAX_MANIFEST_LINE_BYTES} bytes",
                    path.display()
                )));
            }
            buf.extend_from_slice(&avail[..nl]);
            reader.consume(take);
            break;
        }
        let len = avail.len();
        if total + len > MAX_MANIFEST_LINE_BYTES {
            return Err(Error::Metric(format!(
                "{}: manifest line exceeds {MAX_MANIFEST_LINE_BYTES} bytes",
                path.display()
            )));
        }
        buf.extend_from_slice(avail);
        total += len;
        reader.consume(len);
    }
    if buf.ends_with(b"\r") {
        buf.pop();
    }
    Ok(Some(String::from_utf8_lossy(buf).into_owned()))
}

fn read_manifest_internal(path: &Path, extended: bool) -> Result<ParsedRawManifest> {
    let file = File::open(path).map_err(|source| Error::Input {
        path: path.to_path_buf(),
        source,
    })?;
    let mut reader = BufReader::new(file);
    let mut buf = Vec::new();

    // Read header up to "Loci Count".
    let mut header_contents = Vec::new();
    let mut descriptor_file_name = None;
    let mut assay_format = None;
    let mut date_manufactured = None;
    let mut loci_count: usize = 0;

    while let Some(line) = read_capped_line(&mut reader, path, &mut buf)? {
        let row = parse_csv_line(&line);
        let tag = row.first().map(|s| s.trim()).unwrap_or("");
        match tag {
            "Descriptor File Name" => descriptor_file_name = row.get(1).cloned(),
            "Assay Format" => assay_format = row.get(1).cloned(),
            "Date Manufactured" => date_manufactured = row.get(1).cloned(),
            "Loci Count" => {
                let raw = row.get(1).map(|s| s.trim()).unwrap_or("");
                let count = raw.parse::<i32>().map_err(|_| {
                    Error::Metric(format!(
                        "{}: Invalid Loci Count '{raw}' in manifest header",
                        path.display()
                    ))
                })?;
                if count < 0 || count as usize > MAX_MANIFEST_RECORDS {
                    return Err(Error::Metric(format!(
                        "{}: Loci Count {count} out of range 0..={MAX_MANIFEST_RECORDS}",
                        path.display()
                    )));
                }
                loci_count = count as usize;
                header_contents.push(row);
                break;
            }
            _ => {}
        }
        header_contents.push(row);
    }

    // Advance to [Assay] section.
    let mut found_assay = false;
    while let Some(line) = read_capped_line(&mut reader, path, &mut buf)? {
        if line.trim().contains("[Assay]") {
            found_assay = true;
            break;
        }
    }
    if !found_assay {
        return Err(Error::Metric(format!(
            "{}: Unexpected end of file before [Assay] section",
            path.display()
        )));
    }

    // Read assay column header line.
    let header_line = read_capped_line(&mut reader, path, &mut buf)?.ok_or_else(|| {
        Error::Metric(format!(
            "{}: Unexpected end of file reading [Assay] header",
            path.display()
        ))
    })?;
    let assay_header_names: Vec<String> = header_line
        .trim()
        .split(',')
        .map(ToOwned::to_owned)
        .collect();

    let mut valid_names: HashSet<&str> = MANIFEST_FILE_HEADER_NAMES.iter().copied().collect();
    if extended {
        valid_names.extend(EXTENDED_MANIFEST_HEADERS.iter().copied());
    }
    let mut assay_header_index = HashMap::with_capacity(assay_header_names.len());
    for (i, col) in assay_header_names.iter().enumerate() {
        if !valid_names.contains(col.as_str()) {
            return Err(Error::Metric(format!(
                "Unrecognized Column '{col}' in Manifest file: {}",
                path.display()
            )));
        }
        assay_header_index.insert(col.clone(), i);
    }

    let expected_cols = assay_header_names.len();
    let mut raw_rows = Vec::with_capacity(loci_count.min(65536));
    while raw_rows.len() < loci_count {
        let Some(line) = read_capped_line(&mut reader, path, &mut buf)? else {
            break;
        };
        let row = parse_csv_line(&line);
        if !extended && (row.len() != expected_cols || row[0].starts_with('[')) {
            break;
        }
        raw_rows.push(row);
    }

    Ok(ParsedRawManifest {
        header_contents,
        descriptor_file_name,
        assay_format,
        date_manufactured,
        loci_count,
        assay_header_names,
        assay_header_index,
        raw_rows,
    })
}

fn build_manifest_record(
    path: &Path,
    col_idx: &HashMap<String, usize>,
    row: &[String],
    index: usize,
) -> Result<IlluminaManifestRecord> {
    let fmt_err = |msg: String| Error::Metric(format!("{}: {msg}", path.display()));
    let req = |name: &str| -> Result<String> {
        let &idx = col_idx
            .get(name)
            .ok_or_else(|| fmt_err(format!("Missing required manifest column '{name}'")))?;
        row.get(idx)
            .cloned()
            .ok_or_else(|| fmt_err(format!("Manifest row {index} missing column '{name}'")))
    };
    let opt = |name: &str| -> Option<String> {
        col_idx
            .get(name)
            .and_then(|&idx| row.get(idx))
            .filter(|s| !s.is_empty())
            .cloned()
    };

    let ilmn_id = req(ILLUMINA_ID_HEADER)?;
    let name = req(NAME_HEADER)?;
    let ilmn_strand = match opt(ILLUMINA_STRAND_HEADER) {
        Some(s) => IlluminaStrand::parse(&s).map_err(fmt_err)?,
        None => IlluminaStrand::None,
    };
    let snp = req(SNP_HEADER)?.to_ascii_uppercase();
    let is_indel = matches!(snp.as_str(), "[D/I]" | "[I/D]");
    let is_ambiguous = matches!(snp.as_str(), "[A/T]" | "[T/A]" | "[G/C]" | "[C/G]");
    let address_a_id = req(ADDRESS_A_ID_HEADER)?;
    let allele_a_probe_seq = req(ALLELE_A_PROBE_SEQ_HEADER)?;
    let address_b_id = req(ADDRESS_B_ID_HEADER)?;
    let allele_b_probe_seq = opt(ALLELE_B_PROBE_SEQ_HEADER);
    let genome_build = req(GENOME_BUILD_HEADER)?;
    let major_genome_build = genome_build
        .split('.')
        .next()
        .unwrap_or(&genome_build)
        .trim()
        .to_owned();
    let raw_chr = req(CHROMOSOME_HEADER)?;
    let pos_str = req(MAP_INFO_HEADER)?;
    let position = pos_str.parse::<i32>().map_err(|_| {
        fmt_err(format!(
            "Invalid MapInfo '{pos_str}' in manifest row {index} ('{name}')"
        ))
    })?;
    let ploidy = req(PLOIDY_HEADER)?;
    let species = req(SPECIES_HEADER)?;
    let source = req(SOURCE_HEADER)?;
    let source_version = req(SOURCE_VERSION_HEADER)?;
    let source_strand = match opt(SOURCE_STRAND_HEADER) {
        Some(s) => IlluminaStrand::parse(&s).map_err(fmt_err)?,
        None => IlluminaStrand::None,
    };
    let source_seq = req(SOURCE_SEQ_HEADER)?;
    let top_genomic_seq = req(TOP_GENOMIC_SEQ_HEADER)?;
    let bead_set_id = opt(BEAD_SET_ID_HEADER).and_then(|s| s.parse::<i32>().ok());
    let exp_clusters = opt(EXP_CLUSTERS_HEADER);
    let ref_strand = match opt(REF_STRAND_HEADER) {
        Some(s) => RefStrand::decode(&s),
        None => RefStrand::None,
    };
    let intensity_only = match opt(INTENSITY_ONLY_HEADER).as_deref() {
        None | Some("0") => false,
        Some("1") => true,
        Some(other) => {
            return Err(fmt_err(format!(
                "Unrecognized value ('{other}') for '{INTENSITY_ONLY_HEADER}'"
            )));
        }
    };

    Ok(IlluminaManifestRecord {
        original_line: row.to_vec(),
        index,
        ilmn_id,
        name,
        ilmn_strand,
        snp,
        address_a_id,
        allele_a_probe_seq,
        address_b_id,
        allele_b_probe_seq,
        genome_build,
        major_genome_build,
        raw_chr,
        position,
        ploidy,
        species,
        source,
        source_version,
        source_strand,
        source_seq,
        top_genomic_seq,
        bead_set_id,
        exp_clusters,
        ref_strand,
        intensity_only,
        is_indel,
        is_ambiguous,
    })
}

/// Converts standard [`IlluminaManifestRecord`]s into Build 37
/// [`ExtendedManifestRecord`]s, matching
/// `Build37ExtendedIlluminaManifestRecordCreator`.
pub struct RecordCreator {
    target_build: String,
    references: HashMap<String, IndexedFasta>,
    chains: HashMap<String, ChainSet>,
    supported_builds: HashSet<String>,
    pub unsupported_builds: BTreeSet<String>,
    pub ref_strand_defined_in_manifest: bool,
}

impl RecordCreator {
    pub fn new(
        target_build: String,
        references: HashMap<String, IndexedFasta>,
        chain_paths: &HashMap<String, PathBuf>,
    ) -> Result<Self> {
        let mut chains = HashMap::with_capacity(chain_paths.len());
        let mut supported_builds = HashSet::new();
        supported_builds.insert(target_build.clone());
        for (build, path) in chain_paths {
            let chain_set = ChainSet::read(path)?;
            chains.insert(build.clone(), chain_set);
            supported_builds.insert(build.clone());
        }
        Ok(Self {
            target_build,
            references,
            chains,
            supported_builds,
            unsupported_builds: BTreeSet::new(),
            ref_strand_defined_in_manifest: true,
        })
    }

    pub fn create_record(
        &mut self,
        record: IlluminaManifestRecord,
    ) -> Result<ExtendedManifestRecord> {
        let mut new_rec = ExtendedManifestRecord {
            base: record,
            b37_chr: String::new(),
            b37_pos: None,
            snp_ref_allele: String::new(),
            snp_allele_a: String::new(),
            snp_allele_b: String::new(),
            rs_id: None,
            flag: ExtendedFlag::Pass,
            reference_strand: None,
        };

        if new_rec.base.chr() == ILLUMINA_FLAGGED_BAD_CHR || new_rec.base.position == 0 {
            new_rec.flag = ExtendedFlag::IlluminaFlagged;
            return Ok(new_rec);
        }

        if !self
            .supported_builds
            .contains(&new_rec.base.major_genome_build)
        {
            self.unsupported_builds
                .insert(new_rec.base.major_genome_build.clone());
            new_rec.flag = ExtendedFlag::UnsupportedGenomeBuild;
            return Ok(new_rec);
        }

        if new_rec.base.major_genome_build == self.target_build {
            new_rec.b37_chr = new_rec.base.chr().to_owned();
            new_rec.b37_pos = Some(new_rec.base.position);
        } else {
            self.lift_over_to_target_build(&mut new_rec)?;
            if new_rec.is_fail() {
                return Ok(new_rec);
            }
        }

        self.set_reference_strand(&mut new_rec)?;

        if !new_rec.is_fail() {
            if new_rec.base.is_snp() {
                self.process_snp(&mut new_rec)?;
            } else {
                self.process_indel(&mut new_rec)?;
            }
        }

        Ok(new_rec)
    }

    fn lift_over_to_target_build(&mut self, rec: &mut ExtendedManifestRecord) -> Result<()> {
        let supported_build = rec.base.major_genome_build.clone();
        let chain_set = self
            .chains
            .get(&supported_build)
            .expect("supported build has chain");
        let mut lifter = Lifter::new(chain_set, |_| {});
        let query = Query {
            contig: rec.base.chr(),
            start: rec.base.position,
            end: rec.base.position,
            negative: false,
            name: None,
        };
        let lifted = lifter.lift(&query, 0.95)?;
        if let Some(target) = lifted {
            rec.b37_chr = target.contig;
            rec.b37_pos = Some(target.start);

            let orig_ref = get_sequence_at(
                self.references
                    .get_mut(&supported_build)
                    .expect("supported reference"),
                rec.base.chr(),
                rec.base.position,
                rec.base.position,
            )?;
            let new_ref = get_sequence_at(
                self.references
                    .get_mut(&self.target_build)
                    .expect("target reference"),
                &rec.b37_chr,
                target.start,
                target.start,
            )?;
            if orig_ref != new_ref {
                rec.flag = ExtendedFlag::LiftoverFailed;
            }
        } else {
            rec.flag = ExtendedFlag::LiftoverFailed;
        }
        Ok(())
    }

    fn set_reference_strand(&mut self, rec: &mut ExtendedManifestRecord) -> Result<()> {
        if rec.reference_strand.is_some() {
            return Ok(());
        }
        rec.reference_strand = Some(rec.base.ref_strand);
        if rec.reference_strand == Some(RefStrand::None) {
            self.ref_strand_defined_in_manifest = false;
            if rec.base.is_snp() {
                let mut probe = rec.base.allele_a_probe_seq.as_str();
                if rec.base.is_ambiguous && !probe.is_empty() {
                    probe = &probe[..probe.len() - 1];
                }
                validate_acgt(
                    &format!("AlleleAProbeSeq for record: {}", rec.base.name),
                    probe,
                )?;
                let pos = rec.b37_pos.expect("position set");
                let plen = probe.len() as i32;
                let ref_file = self
                    .references
                    .get_mut(&self.target_build)
                    .expect("target reference");
                let reference = get_sequence_at(ref_file, &rec.b37_chr, pos - plen, pos - 1)?;
                let rev_ref_raw = get_sequence_at(ref_file, &rec.b37_chr, pos + 1, pos + plen)?;
                let reverse_reference = revcomp(&rev_ref_raw);
                if reference == probe {
                    rec.reference_strand = Some(RefStrand::Positive);
                } else if reverse_reference == probe {
                    rec.reference_strand = Some(RefStrand::Negative);
                } else {
                    rec.flag = ExtendedFlag::ProbeSequenceMismatch;
                }
            } else {
                match rec.base.ilmn_strand {
                    IlluminaStrand::Plus => rec.reference_strand = Some(RefStrand::Positive),
                    IlluminaStrand::Minus => rec.reference_strand = Some(RefStrand::Negative),
                    other => {
                        return Err(Error::Usage(format!(
                            "Unexpected value for Illumina Strand: {other}"
                        )));
                    }
                }
            }
        }
        Ok(())
    }

    fn process_snp(&mut self, rec: &mut ExtendedManifestRecord) -> Result<()> {
        let snp_bytes = rec.base.snp.as_bytes();
        if snp_bytes.len() < 5 {
            return Err(Error::Usage(format!(
                "Invalid SNP specification '{}' for record '{}'",
                rec.base.snp, rec.base.name
            )));
        }
        rec.snp_allele_a = (snp_bytes[1] as char).to_string();
        rec.snp_allele_b = (snp_bytes[3] as char).to_string();

        if rec.reference_strand == Some(RefStrand::Negative) {
            rec.snp_allele_a = revcomp(&rec.snp_allele_a);
            rec.snp_allele_b = revcomp(&rec.snp_allele_b);
        }

        if rec.base.is_ambiguous {
            if let Some(ref probe_b_seq) = rec.base.allele_b_probe_seq {
                let probe_a = rec
                    .base
                    .allele_a_probe_seq
                    .chars()
                    .last()
                    .map(|c| c.to_string())
                    .unwrap_or_default();
                validate_acgt(
                    &format!("AlleleAProbeSeq for record: {}", rec.base.name),
                    &probe_a,
                )?;
                let probe_b = probe_b_seq
                    .chars()
                    .last()
                    .map(|c| c.to_string())
                    .unwrap_or_default();
                validate_acgt(
                    &format!("AlleleBProbeSeq for record: {}", rec.base.name),
                    &probe_b,
                )?;
                if probe_a != rec.snp_allele_a
                    && probe_b != rec.snp_allele_b
                    && rec.reference_strand == Some(RefStrand::Positive)
                {
                    rec.snp_allele_a = probe_a;
                    rec.snp_allele_b = probe_b;
                }
            } else {
                rec.flag = ExtendedFlag::MissingAlleleBProbeseq;
            }
        }

        let pos = rec.b37_pos.expect("position set");
        let ref_file = self
            .references
            .get_mut(&self.target_build)
            .expect("target reference");
        rec.snp_ref_allele = get_sequence_at(ref_file, &rec.b37_chr, pos, pos)?;
        Ok(())
    }

    fn process_indel(&mut self, rec: &mut ExtendedManifestRecord) -> Result<()> {
        let (five_raw, pre_indel, indel_raw, three_raw) = parse_source_seq(&rec.base.source_seq)?;
        if pre_indel != "-" {
            return Err(Error::Usage(format!(
                "Unexpected allele '-' Record: {}",
                rec.base.name
            )));
        }

        let mut five_prime = five_raw.to_ascii_uppercase();
        let mut indel_seq = indel_raw.to_ascii_uppercase();
        let mut three_prime = three_raw.to_ascii_uppercase();

        validate_acgt(
            &format!("Indel sequence for record: {}", rec.base.name),
            &indel_seq,
        )?;

        let is_source_on_design = rec.base.source_strand == rec.base.ilmn_strand;
        if is_source_on_design != (rec.reference_strand == Some(RefStrand::Positive)) {
            let old_three = three_prime;
            three_prime = revcomp(&five_prime);
            indel_seq = revcomp(&indel_seq);
            five_prime = revcomp(&old_three);
        }

        let (ls_five, ls_three) = illumina_left_shift(&five_prime, &indel_seq, &three_prime);
        let start_index = rec.b37_pos.expect("position set");
        let indel_len = indel_seq.len() as i32;
        let ls_five_len = ls_five.len() as i32;
        let ls_three_len = ls_three.len() as i32;

        let ref_file = self
            .references
            .get_mut(&self.target_build)
            .expect("target reference");

        let ref_indel = get_sequence_at(
            ref_file,
            &rec.b37_chr,
            start_index,
            start_index + indel_len - 1,
        )?;
        let indel_match = indel_seq == ref_indel;

        let genomic_del_five = get_sequence_at(
            ref_file,
            &rec.b37_chr,
            start_index - ls_five_len,
            start_index - 1,
        )?;
        let genomic_del_three = get_sequence_at(
            ref_file,
            &rec.b37_chr,
            start_index + indel_len,
            start_index + indel_len + ls_three_len - 1,
        )?;
        let (del_score, del_min_ctx) = calculate_is_deletion(
            &ls_five,
            &ls_three,
            indel_match,
            &genomic_del_five,
            &indel_seq,
            &genomic_del_three,
        );

        let genomic_ins_five = get_sequence_at(
            ref_file,
            &rec.b37_chr,
            start_index - ls_five_len + 1,
            start_index,
        )?;
        let genomic_ins_three = get_sequence_at(
            ref_file,
            &rec.b37_chr,
            start_index + 1,
            start_index + ls_three_len,
        )?;
        let (ins_score, ins_min_ctx) = calculate_is_insertion(
            &ls_five,
            &ls_three,
            &genomic_ins_five,
            &indel_seq,
            &genomic_ins_three,
        );

        let is_deletion = indel_match && (del_score > ins_score) && (del_min_ctx >= 1);
        let is_insertion = (ins_score > del_score) && (ins_min_ctx >= 1);

        if !is_insertion && !is_deletion {
            rec.flag = ExtendedFlag::IndelNotFound;
            return Ok(());
        }
        if is_insertion && is_deletion {
            rec.flag = ExtendedFlag::IndelConflict;
            return Ok(());
        }

        let final_pos = if is_deletion {
            start_index - 1
        } else {
            start_index
        };
        rec.b37_pos = Some(final_pos);

        let ref_allele = get_sequence_at(ref_file, &rec.b37_chr, final_pos, final_pos)?;
        if is_deletion {
            rec.snp_ref_allele = format!("{ref_allele}{indel_seq}");
        } else {
            rec.snp_ref_allele = ref_allele.clone();
        }
        if rec.base.snp == "[I/D]" {
            rec.snp_allele_a = format!("{ref_allele}{indel_seq}");
            rec.snp_allele_b = ref_allele;
        } else {
            rec.snp_allele_a = ref_allele;
            rec.snp_allele_b = format!("{}{indel_seq}", rec.snp_allele_a);
        }
        Ok(())
    }
}

/// Extract 1-based inclusive `[start_pos, min(end_pos, contig_length)]` in
/// ASCII uppercase (`Build37ExtendedIlluminaManifestRecordCreator.getSequenceAt`).
fn get_sequence_at(
    ref_file: &mut IndexedFasta,
    chr: &str,
    start_pos: i32,
    end_pos: i32,
) -> Result<String> {
    let idx = ref_file
        .find(chr)
        .ok_or_else(|| Error::Usage(format!("Contig '{chr}' not found in reference sequence")))?;
    let contig_len = ref_file.entries()[idx].length;
    let used_end = i64::from(end_pos).min(contig_len);
    let mut seq = Vec::new();
    ref_file.subsequence(idx, i64::from(start_pos), used_end, false, |chunk| {
        seq.extend(chunk.iter().map(|b| b.to_ascii_uppercase()));
    })?;
    Ok(String::from_utf8_lossy(&seq).into_owned())
}

/// Complement an IUPAC DNA base (`SequenceUtil.reverseComplement`).
pub(crate) fn revcomp(seq: &str) -> String {
    seq.bytes()
        .rev()
        .map(|b| match b {
            b'A' => 'T',
            b'T' => 'A',
            b'C' => 'G',
            b'G' => 'C',
            b'a' => 't',
            b't' => 'a',
            b'c' => 'g',
            b'g' => 'c',
            b'M' => 'K',
            b'K' => 'M',
            b'R' => 'Y',
            b'Y' => 'R',
            b'W' => 'W',
            b'S' => 'S',
            b'V' => 'B',
            b'B' => 'V',
            b'H' => 'D',
            b'D' => 'H',
            b'N' => 'N',
            b'm' => 'k',
            b'k' => 'm',
            b'r' => 'y',
            b'y' => 'r',
            b'w' => 'w',
            b's' => 's',
            b'v' => 'b',
            b'b' => 'v',
            b'h' => 'd',
            b'd' => 'h',
            b'n' => 'n',
            other => other as char,
        })
        .collect()
}

fn validate_acgt(desc: &str, seq: &str) -> Result<()> {
    if seq.is_empty()
        || !seq
            .bytes()
            .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't'))
    {
        return Err(Error::Usage(format!(
            "{desc} contains non-ACGT character(s)"
        )));
    }
    Ok(())
}

/// Match `V[W/X]Y` where `V`, `Y` are IUPAC codes, `W` is `[ACGTacgt-]`, and
/// `X` is `[ACGTacgt]*`.
fn parse_source_seq(source_seq: &str) -> Result<(String, String, String, String)> {
    static RE: std::sync::LazyLock<regex::Regex> = std::sync::LazyLock::new(|| {
        regex::Regex::new(
            r"([ACGTRYSWKMBDHVNacgtryswkmbdhvn]*)\[([ACGTacgt-])/([ACGTacgt]*)\]([ACGTRYSWKMBDHVNacgtryswkmbdhvn]*)",
        )
        .expect("valid regex")
    });
    let caps = RE.captures(source_seq).ok_or_else(|| {
        Error::Usage(format!(
            "Could not find the pattern V[W/X]Y in the SourceSeq: {source_seq}"
        ))
    })?;
    Ok((
        caps[1].to_owned(),
        caps[2].to_owned(),
        caps[3].to_owned(),
        caps[4].to_owned(),
    ))
}

/// `Build37ExtendedIlluminaManifestRecordCreator.illuminaLeftShift`.
pub(crate) fn illumina_left_shift(
    five_prime: &str,
    indel_seq: &str,
    three_prime: &str,
) -> (String, String) {
    let mut mod_five = five_prime.to_owned();
    let mut mod_three = three_prime.to_owned();
    let indel_len = indel_seq.len();
    if indel_len == 0 {
        return (mod_five, mod_three);
    }
    while mod_five.ends_with(indel_seq) {
        let keep = mod_five.len() - indel_len;
        mod_five.truncate(keep);
        mod_three.insert_str(0, indel_seq);
    }
    while let Some(last) = mod_five.as_bytes().last().copied() {
        let repeated = vec![last; indel_len];
        if repeated.as_slice() == indel_seq.as_bytes() {
            mod_five.pop();
            mod_three.insert(0, last as char);
        } else {
            break;
        }
    }
    (mod_five, mod_three)
}

fn common_prefix_len(a: &str, b: &str) -> usize {
    a.bytes().zip(b.bytes()).take_while(|(x, y)| x == y).count()
}

fn common_suffix_len(a: &str, b: &str) -> usize {
    a.bytes()
        .rev()
        .zip(b.bytes().rev())
        .take_while(|(x, y)| x == y)
        .count()
}

fn calculate_is_deletion(
    five_prime: &str,
    three_prime: &str,
    indel_match: bool,
    genomic_del_five: &str,
    indel_seq: &str,
    genomic_del_three: &str,
) -> (f64, usize) {
    let (ls_five, ls_three) = illumina_left_shift(genomic_del_five, indel_seq, genomic_del_three);
    let suffix_match = common_suffix_len(&ls_five, five_prime);
    let prefix_match = common_prefix_len(&ls_three, three_prime);
    let min_ctx = prefix_match.min(suffix_match);
    let max_ctx = genomic_del_five.len().min(five_prime.len())
        + genomic_del_three.len().min(three_prime.len())
        + indel_seq.len();
    let score = if indel_match {
        (prefix_match + suffix_match + indel_seq.len()) as f64 / max_ctx as f64
    } else {
        0.0
    };
    (score, min_ctx)
}

fn calculate_is_insertion(
    five_prime: &str,
    three_prime: &str,
    genomic_ins_five: &str,
    indel_seq: &str,
    genomic_ins_three: &str,
) -> (f64, usize) {
    let (ls_five, ls_three) = illumina_left_shift(genomic_ins_five, indel_seq, genomic_ins_three);
    let suffix_match = common_suffix_len(&ls_five, five_prime);
    let prefix_match = common_prefix_len(&ls_three, three_prime);
    let min_ctx = prefix_match.min(suffix_match);
    let max_ctx = genomic_ins_five.len().min(five_prime.len())
        + genomic_ins_three.len().min(three_prime.len());
    let score = (suffix_match + prefix_match) as f64 / max_ctx as f64;
    (score, min_ctx)
}
