//! Illumina Bead Pool Manifest (`.bpm`) binary reader, matching Picard 3.5.0's
//! `picard.arrays.illumina.IlluminaBPMFile` and `IlluminaBPMLocusEntry`.

use std::collections::BTreeSet;
use std::fmt;
use std::path::Path;

use crate::arrays::infinium::InfiniumReader;
use crate::error::Result;

/// Illumina strand annotation (`IlluminaManifestRecord.IlluminaStrand`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IlluminaStrand {
    Plus,
    Minus,
    Top,
    Bot,
    None,
}

impl IlluminaStrand {
    pub fn parse(s: &str) -> std::result::Result<Self, String> {
        match s {
            "" => Ok(Self::None),
            "PLUS" => Ok(Self::Plus),
            "MINUS" => Ok(Self::Minus),
            "TOP" => Ok(Self::Top),
            "BOT" => Ok(Self::Bot),
            "NONE" => Ok(Self::None),
            other => Err(format!("Unknown IlluminaStrand: '{other}'")),
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Plus => "PLUS",
            Self::Minus => "MINUS",
            Self::Top => "TOP",
            Self::Bot => "BOT",
            Self::None => "NONE",
        }
    }
}

impl fmt::Display for IlluminaStrand {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_str())
    }
}

/// Reference strand annotation (`htsjdk.tribble.annotation.Strand`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RefStrand {
    Positive,
    Negative,
    None,
}

impl RefStrand {
    /// Decode the first character as `htsjdk.tribble.annotation.Strand.decode`.
    pub fn decode(s: &str) -> Self {
        match s.chars().next() {
            Some('+') => Self::Positive,
            Some('-') => Self::Negative,
            _ => Self::None,
        }
    }
}

/// One locus entry from an Illumina `.bpm` file (`IlluminaBPMLocusEntry`).
#[derive(Clone, Debug)]
pub struct BpmLocusEntry {
    pub version: i32,
    pub ilmn_id: String,
    pub name: String,
    /// Zero-based index (`parseInt() - 1`).
    pub index: usize,
    pub ilmn_strand: IlluminaStrand,
    pub snp: String,
    pub chrom: String,
    pub ploidy: String,
    pub species: String,
    pub map_info: i32,
    pub customer_strand: String,
    pub address_a: i32,
    pub allele_a_probe_seq: String,
    pub address_b: i32,
    pub allele_b_probe_seq: String,
    pub genome_build: String,
    pub source: String,
    pub source_version: String,
    pub source_strand: IlluminaStrand,
    pub source_seq: String,
    pub top_genomic_seq: String,
    pub exp_clusters: i32,
    pub intensity_only: bool,
    /// 0 = Infinium II, 1 = Infinium I (A/T), 2 = Infinium I (G/C).
    pub assay_type: i32,
    pub frac_a: f32,
    pub frac_c: f32,
    pub frac_t: f32,
    pub frac_g: f32,
    pub ref_strand: RefStrand,
    /// Computed `norm_id + 100 * assay_type`.
    pub normalization_id: i32,
}

/// Parsed Illumina `.bpm` file (`IlluminaBPMFile`).
#[derive(Clone, Debug)]
pub struct IlluminaBpmFile {
    pub file_version: i32,
    pub manifest_name: String,
    pub control_config: String,
    pub locus_entries: Vec<BpmLocusEntry>,
    pub all_normalization_ids: Vec<i32>,
    pub unique_normalization_ids: Vec<i32>,
}

impl IlluminaBpmFile {
    /// Parse a `.bpm` file from disk.
    pub fn read(path: &Path) -> Result<Self> {
        let mut reader = InfiniumReader::open(path)?;
        Self::parse(&mut reader)
    }

    pub(crate) fn parse(reader: &mut InfiniumReader) -> Result<Self> {
        let magic = reader.read_bytes(3)?;
        if magic != b"BPM" {
            let ident = String::from_utf8_lossy(magic).into_owned();
            return Err(reader.format_err(format!("Invalid identifier '{ident}' for BPM file")));
        }
        let file_version = i32::from(reader.read_i8()?);
        if file_version != 1 {
            return Err(reader.format_err(format!("Unknown BPM version ({file_version})")));
        }
        let mut version = reader.read_i32_le()?;
        const VERSION_FLAG: i32 = 0x1000;
        if (version & VERSION_FLAG) == VERSION_FLAG {
            version ^= VERSION_FLAG;
        }
        if !(3..=5).contains(&version) {
            return Err(reader.format_err(format!("Unsupported BPM version ({version})")));
        }
        let manifest_name = reader.read_string()?;
        let control_config = reader.read_string()?;
        let raw_num_loci = reader.read_i32_le()?;
        // Each locus takes at least 4 bytes (index) + 1 byte (name len) + 1 byte (normId) + header.
        let num_loci = reader.check_array_len(raw_num_loci, 6, "BPM loci")?;

        // Skip the index block (4 bytes per locus).
        reader.skip_bytes(num_loci * 4)?;

        // Read the names.
        let mut names = Vec::with_capacity(num_loci);
        for _ in 0..num_loci {
            names.push(reader.read_string()?);
        }

        // Read the normalization IDs (signed bytes promoted to i32).
        let mut all_normalization_ids = reader.read_i8_array_as_i32(num_loci)?;
        let mut unique_set = BTreeSet::new();
        let mut slots: Vec<Option<BpmLocusEntry>> = vec![None; num_loci];

        for _ in 0..num_loci {
            let mut entry = parse_locus_entry(reader, num_loci)?;
            let norm_id = all_normalization_ids[entry.index];
            if norm_id > 100 {
                return Err(reader.format_err(format!(
                    "Invalid normalization ID: {norm_id} for name: {}",
                    entry.name
                )));
            }
            entry.normalization_id = norm_id + 100 * entry.assay_type;
            all_normalization_ids[entry.index] = entry.normalization_id;
            unique_set.insert(entry.normalization_id);

            if slots[entry.index].is_some() {
                return Err(reader.format_err(format!(
                    "Duplicate locus entry for index: {} '{}'",
                    entry.index, entry.name
                )));
            }
            if names[entry.index] != entry.name {
                return Err(
                    reader.format_err(format!("Mismatch in names at index: {}", entry.index))
                );
            }
            let idx = entry.index;
            slots[idx] = Some(entry);
        }

        let locus_entries: Vec<BpmLocusEntry> = slots
            .into_iter()
            .enumerate()
            .map(|(i, slot)| {
                slot.ok_or_else(|| reader.format_err(format!("Missing locus entry at index: {i}")))
            })
            .collect::<Result<_>>()?;

        Ok(Self {
            file_version,
            manifest_name,
            control_config,
            locus_entries,
            all_normalization_ids,
            unique_normalization_ids: unique_set.into_iter().collect(),
        })
    }
}

fn parse_locus_entry(reader: &mut InfiniumReader, num_loci: usize) -> Result<BpmLocusEntry> {
    let version = reader.read_i32_le()?;
    if !(6..=8).contains(&version) {
        return Err(reader.format_err(format!("Unsupported Locus version: {version}")));
    }

    let ilmn_id = reader.read_string()?;
    let name = reader.read_string()?;
    let _ = reader.read_string()?;
    let _ = reader.read_string()?;
    let _ = reader.read_string()?;
    let raw_index = reader.read_i32_le()? - 1;
    if raw_index < 0 || raw_index as usize >= num_loci {
        return Err(reader.format_err(format!(
            "Locus index {} out of range 0..{num_loci} for '{name}'",
            raw_index
        )));
    }
    let index = raw_index as usize;
    let _ = reader.read_string()?;
    let ilmn_strand_str = reader.read_string()?;
    let ilmn_strand = IlluminaStrand::parse(&ilmn_strand_str).map_err(|m| reader.format_err(m))?;
    let snp = reader.read_string()?;
    let chrom = reader.read_string()?;
    let ploidy = reader.read_string()?;
    let species = reader.read_string()?;
    let map_info_str = reader.read_string()?;
    let map_info = map_info_str.parse::<i32>().map_err(|_| {
        reader.format_err(format!(
            "Invalid MapInfo '{map_info_str}' for locus '{name}'"
        ))
    })?;
    let top_genomic_seq = reader.read_string()?;
    let customer_strand = reader.read_string()?;
    let address_a = reader.read_i32_le()?;
    let address_b = reader.read_i32_le()?;
    let allele_a_probe_seq = reader.read_string()?;
    let allele_b_probe_seq = reader.read_string()?;
    let genome_build = reader.read_string()?;
    let source = reader.read_string()?;
    let source_version = reader.read_string()?;
    let source_strand_str = reader.read_string()?;
    let source_strand =
        IlluminaStrand::parse(&source_strand_str).map_err(|m| reader.format_err(m))?;
    let source_seq = reader.read_string()?;
    let _ = reader.read_i8()?;
    let exp_clusters = i32::from(reader.read_i8()?);
    let intensity_only_val = i32::from(reader.read_i8()?);
    let intensity_only = match intensity_only_val {
        0 => false,
        1 => true,
        other => {
            return Err(reader.format_err(format!(
                "Unexpected value ('{other}') for intensity_only field"
            )));
        }
    };
    let assay_type = i32::from(reader.read_i8()?);

    let (frac_a, frac_c, frac_t, frac_g) = if version >= 7 {
        (
            reader.read_f32_le()?,
            reader.read_f32_le()?,
            reader.read_f32_le()?,
            reader.read_f32_le()?,
        )
    } else {
        (0.0, 0.0, 0.0, 0.0)
    };
    let ref_strand = if version == 8 {
        let s = reader.read_string()?;
        if s.is_empty() {
            RefStrand::None
        } else {
            RefStrand::decode(&s)
        }
    } else {
        RefStrand::None
    };

    if !(0..=2).contains(&assay_type) {
        return Err(reader.format_err(format!("Invalid assay_type '{assay_type}' in BPM file")));
    }
    if (assay_type != 0 && address_b == 0) || (assay_type == 0 && address_b != 0) {
        return Err(reader.format_err(format!(
            "Invalid assay_type '{assay_type}' for address B '{address_b}' in BPM file"
        )));
    }

    Ok(BpmLocusEntry {
        version,
        ilmn_id,
        name,
        index,
        ilmn_strand,
        snp,
        chrom,
        ploidy,
        species,
        map_info,
        customer_strand,
        address_a,
        allele_a_probe_seq,
        address_b,
        allele_b_probe_seq,
        genome_build,
        source,
        source_version,
        source_strand,
        source_seq,
        top_genomic_seq,
        exp_clusters,
        intensity_only,
        assay_type,
        frac_a,
        frac_c,
        frac_t,
        frac_g,
        ref_strand,
        normalization_id: -1,
    })
}
