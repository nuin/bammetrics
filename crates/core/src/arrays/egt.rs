//! Illumina Infinium cluster (`.egt`) binary reader, matching Picard 3.5.0's
//! `picard.arrays.illumina.InfiniumEGTFile`.

use std::collections::HashMap;
use std::path::Path;

use crate::arrays::infinium::InfiniumReader;
use crate::error::Result;

const VALID_GENTRAIN_DATA_TYPE: i32 = 9;
const INVALID_FILE_VERSION: i32 = 2;

/// Parsed Illumina Infinium cluster file (`.egt`).
#[derive(Clone, Debug)]
pub struct InfiniumEgtFile {
    pub file_version: i32,
    pub gencall_version: String,
    pub cluster_version: String,
    pub call_version: String,
    pub normalization_version: String,
    pub date_created: String,
    pub is_wgt: bool,
    pub manifest_name: String,
    pub num_codes: usize,
    pub n: Vec<[i32; 3]>,
    pub dev_r: Vec<[f32; 3]>,
    pub mean_r: Vec<[f32; 3]>,
    pub dev_theta: Vec<[f32; 3]>,
    pub mean_theta: Vec<[f32; 3]>,
    pub total_score: Vec<f32>,
    pub rs_names: Vec<String>,
    pub rs_name_to_index: HashMap<String, usize>,
}

impl InfiniumEgtFile {
    /// Parse an `.egt` file from disk.
    pub fn read(path: &Path) -> Result<Self> {
        let mut reader = InfiniumReader::open(path)?;
        Self::parse(&mut reader)
    }

    pub(crate) fn parse(reader: &mut InfiniumReader) -> Result<Self> {
        // Header block (readHeaderData).
        let file_version = reader.read_i32_le()?;
        let gencall_version = reader.read_string()?;
        let cluster_version = reader.read_string()?;
        let call_version = reader.read_string()?;
        let normalization_version = reader.read_string()?;
        let date_created = reader.read_string()?;
        let is_wgt = reader.read_u8()? != 0;
        if file_version == INVALID_FILE_VERSION {
            return Err(reader.format_err(format!("Version '{INVALID_FILE_VERSION}' unsupported")));
        }
        let _header_manifest_name = reader.read_string()?;

        // File data block (readFileData).
        let gentrain_version = reader.read_i32_le()?;
        if gentrain_version > VALID_GENTRAIN_DATA_TYPE {
            return Err(reader.format_err(format!(
                "Error. Cannot read file - unknown version {gentrain_version} for gentrain data type"
            )));
        }
        let manifest_name = reader.read_string()?;
        let raw_num_codes = reader.read_i32_le()?;
        // Each code stores 3 ints + 12 floats + 15 skipped floats (120 bytes)
        // + 3 floats + 1 bool (13 bytes) + 2 strings (>= 2 bytes) = >= 135 bytes.
        let num_codes = reader.check_array_len(raw_num_codes, 135, "EGT codes")?;

        let mut n = Vec::with_capacity(num_codes);
        let mut dev_r = Vec::with_capacity(num_codes);
        let mut mean_r = Vec::with_capacity(num_codes);
        let mut dev_theta = Vec::with_capacity(num_codes);
        let mut mean_theta = Vec::with_capacity(num_codes);

        for _ in 0..num_codes {
            n.push([
                reader.read_i32_le()?,
                reader.read_i32_le()?,
                reader.read_i32_le()?,
            ]);
            dev_r.push([
                reader.read_f32_le()?,
                reader.read_f32_le()?,
                reader.read_f32_le()?,
            ]);
            mean_r.push([
                reader.read_f32_le()?,
                reader.read_f32_le()?,
                reader.read_f32_le()?,
            ]);
            dev_theta.push([
                reader.read_f32_le()?,
                reader.read_f32_le()?,
                reader.read_f32_le()?,
            ]);
            mean_theta.push([
                reader.read_f32_le()?,
                reader.read_f32_le()?,
                reader.read_f32_le()?,
            ]);
            // 15 unused floats.
            reader.skip_bytes(15 * 4)?;
        }

        let mut total_score = Vec::with_capacity(num_codes);
        for _ in 0..num_codes {
            // Skip cSepScore.
            reader.skip_bytes(4)?;
            total_score.push(reader.read_f32_le()?);
            // Skip original score (f32) + bool (1 byte).
            reader.skip_bytes(4 + 1)?;
        }

        // Skip one 1-byte-length-prefixed string per code.
        for _ in 0..num_codes {
            reader.skip_string_u8()?;
        }

        let mut rs_names = Vec::with_capacity(num_codes);
        let mut rs_name_to_index = HashMap::with_capacity(num_codes);
        for i in 0..num_codes {
            let rs_name = reader.read_string()?;
            if rs_name_to_index.insert(rs_name.clone(), i).is_some() {
                return Err(reader.format_err(format!(
                    "Non-unique rsName '{rs_name}' found in cluster file"
                )));
            }
            rs_names.push(rs_name);
        }

        Ok(Self {
            file_version,
            gencall_version,
            cluster_version,
            call_version,
            normalization_version,
            date_created,
            is_wgt,
            manifest_name,
            num_codes,
            n,
            dev_r,
            mean_r,
            dev_theta,
            mean_theta,
            total_score,
            rs_names,
            rs_name_to_index,
        })
    }
}
