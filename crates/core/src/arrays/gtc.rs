//! Illumina Infinium genotype (`.gtc`) binary reader, matching Picard 3.5.0's
//! `picard.arrays.illumina.InfiniumGTCFile`, `InfiniumTransformation`, and
//! `InfiniumGTCRecord`.

use std::path::Path;

use crate::arrays::bpm::IlluminaBpmFile;
use crate::arrays::infinium::{FileToc, InfiniumReader};
use crate::error::Result;

const GTC_IDENTIFIER: &[u8; 3] = b"gtc";

// GTC Table of Contents IDs (InfiniumGTCFile.java).
const TAG_NUM_SNPS: i16 = 1;
const TAG_PLOIDY: i16 = 2;
const TAG_PLOIDY_TYPE: i16 = 3;
const TAG_SAMPLE_NAME: i16 = 10;
const TAG_SAMPLE_PLATE: i16 = 11;
const TAG_SAMPLE_WELL: i16 = 12;
const TAG_CLUSTER_FILE: i16 = 100;
const TAG_SNP_MANIFEST: i16 = 101;
const TAG_IMAGING_DATE: i16 = 200;
const TAG_AUTOCALL_DATE: i16 = 201;
const TAG_AUTOCALL_VERSION: i16 = 300;
const TAG_TRANSFORMATIONS: i16 = 400;
const TAG_RAW_CONTROL_X_INTENSITIES: i16 = 500;
const TAG_RAW_CONTROL_Y_INTENSITIES: i16 = 501;
const TAG_RAW_X_INTENSITIES: i16 = 1000;
const TAG_RAW_Y_INTENSITIES: i16 = 1001;
const TAG_GENOTYPES: i16 = 1002;
const TAG_BASE_CALLS: i16 = 1003;
const TAG_GENOTYPE_SCORES: i16 = 1004;
const TAG_SCANNER_INFO: i16 = 1005;
const TAG_CALL_RATE: i16 = 1006;
const TAG_GENDER: i16 = 1007;
const TAG_LOG_R_DEV: i16 = 1008;
const TAG_P_10_GC: i16 = 1009;
const TAG_DX: i16 = 1010;
const TAG_EXTENDED_SAMPLE_DATA: i16 = 1011;
const TAG_B_ALLELE_FREQS: i16 = 1012;
const TAG_LOG_R_RATIOS: i16 = 1013;
const TAG_INTENSITY_X_PERCENTILES: i16 = 1014;
const TAG_INTENSITY_Y_PERCENTILES: i16 = 1015;
const TAG_SENTRIX_ID: i16 = 1016;

pub const NO_CALL: i8 = 0;
pub const AA_CALL: i8 = 1;
pub const AB_CALL: i8 = 2;
pub const BB_CALL: i8 = 3;

/// Affine normalization transformation stored in GTC tag 400.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct InfiniumTransformation {
    pub version: i32,
    pub offset_x: f32,
    pub offset_y: f32,
    pub scale_x: f32,
    pub scale_y: f32,
    pub shear: f32,
    pub theta: f32,
    pub reserved1: f32,
    pub reserved2: f32,
    pub reserved3: f32,
    pub reserved4: f32,
    pub reserved5: f32,
    pub reserved6: f32,
}

/// Three intensity percentiles (5th, 50th, 95th) stored in GTC tags 1014/1015.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct IntensityPercentiles {
    pub p05: i32,
    pub p50: i32,
    pub p95: i32,
}

/// One locus record from a GTC file (`InfiniumGTCRecord`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GtcRecord {
    pub raw_x_intensity: i32,
    pub raw_y_intensity: i32,
    pub genotype: i8,
    pub genotype_score: f32,
    pub normalized_x_intensity: f32,
    pub normalized_y_intensity: f32,
    pub r_ilmn: f32,
    pub theta_ilmn: f32,
    pub b_allele_freq: f32,
    pub log_r_ratio: f32,
}

/// Parsed Illumina `.gtc` file (`InfiniumGTCFile`).
#[derive(Clone, Debug)]
pub struct InfiniumGtcFile {
    pub identifier: String,
    pub file_version: i32,
    pub number_of_entries: i32,

    pub number_of_snps: i32,
    pub ploidy: i32,
    pub ploidy_type: i32,
    pub sample_name: Option<String>,
    pub sample_plate: Option<String>,
    pub sample_well: Option<String>,
    pub cluster_file: Option<String>,
    pub snp_manifest: Option<String>,
    pub imaging_date: Option<String>,
    pub auto_call_date: Option<String>,
    pub auto_call_version: Option<String>,

    pub normalization_transformations: Option<Vec<InfiniumTransformation>>,
    pub raw_control_x_intensities: Option<Vec<i32>>,
    pub raw_control_y_intensities: Option<Vec<i32>>,
    pub raw_x_intensities: Option<Vec<i32>>,
    pub raw_y_intensities: Option<Vec<i32>>,
    pub genotype_bytes: Option<Vec<i8>>,
    pub genotype_scores: Option<Vec<f32>>,
    pub b_allele_freqs: Option<Vec<f32>>,
    pub log_r_ratios: Option<Vec<f32>>,
    pub base_calls: Option<Vec<[i8; 2]>>,

    // Scanner info (tag 1005)
    pub scanner_name: Option<String>,
    pub pmt_green: i32,
    pub pmt_red: i32,
    pub scanner_version: Option<String>,
    pub imaging_user: Option<String>,

    pub call_rate: f64,
    pub gender: Option<String>,
    pub log_r_dev: f32,
    pub p10_gc: f32,
    pub dx: i32,

    // Extended sample data (tag 1011)
    pub p50_gc: f32,
    pub num_calls: i32,
    pub num_no_calls: i32,
    pub num_intensity_only: i32,

    // Intensity percentiles (tags 1014 / 1015)
    pub red_intensity_percentiles: Option<IntensityPercentiles>,
    pub green_intensity_percentiles: Option<IntensityPercentiles>,

    pub sentrix_barcode: Option<String>,

    // Derived values
    pub normalized_x_intensities: Vec<f32>,
    pub normalized_y_intensities: Vec<f32>,
    pub r_ilmn: Vec<f32>,
    pub theta_ilmn: Vec<f32>,

    pub aa_calls: i64,
    pub ab_calls: i32,
    pub bb_calls: i64,
}

impl InfiniumGtcFile {
    /// Parse a `.gtc` file using normalization IDs from a `.bpm` file.
    pub fn read(gtc_path: &Path, bpm_path: &Path) -> Result<Self> {
        let bpm = IlluminaBpmFile::read(bpm_path)?;
        Self::read_with_bpm(gtc_path, &bpm)
    }

    /// Parse a `.gtc` file using an already-parsed [`IlluminaBpmFile`].
    pub fn read_with_bpm(gtc_path: &Path, bpm: &IlluminaBpmFile) -> Result<Self> {
        let mut reader = InfiniumReader::open(gtc_path)?;
        Self::parse(
            &mut reader,
            &bpm.all_normalization_ids,
            &bpm.unique_normalization_ids,
        )
    }

    pub(crate) fn parse(
        reader: &mut InfiniumReader,
        all_normalization_ids: &[i32],
        unique_normalization_ids: &[i32],
    ) -> Result<Self> {
        let magic = reader.read_bytes(3)?;
        let identifier = String::from_utf8_lossy(magic).into_owned();
        if magic != GTC_IDENTIFIER {
            return Err(
                reader.format_err(format!("Invalid identifier '{identifier}' for GTC file"))
            );
        }
        let file_version = i32::from(reader.read_i8()?);
        let number_of_entries = reader.read_i32_le()?;
        let tocs = reader.read_toc(number_of_entries)?;

        let mut gtc = Self {
            identifier,
            file_version,
            number_of_entries,
            number_of_snps: 0,
            ploidy: 0,
            ploidy_type: 0,
            sample_name: None,
            sample_plate: None,
            sample_well: None,
            cluster_file: None,
            snp_manifest: None,
            imaging_date: None,
            auto_call_date: None,
            auto_call_version: None,
            normalization_transformations: None,
            raw_control_x_intensities: None,
            raw_control_y_intensities: None,
            raw_x_intensities: None,
            raw_y_intensities: None,
            genotype_bytes: None,
            genotype_scores: None,
            b_allele_freqs: None,
            log_r_ratios: None,
            base_calls: None,
            scanner_name: None,
            pmt_green: 0,
            pmt_red: 0,
            scanner_version: None,
            imaging_user: None,
            call_rate: 0.0,
            gender: None,
            log_r_dev: 0.0,
            p10_gc: 0.0,
            dx: 0,
            p50_gc: 0.0,
            num_calls: 0,
            num_no_calls: 0,
            num_intensity_only: 0,
            red_intensity_percentiles: None,
            green_intensity_percentiles: None,
            sentrix_barcode: None,
            normalized_x_intensities: Vec::new(),
            normalized_y_intensities: Vec::new(),
            r_ilmn: Vec::new(),
            theta_ilmn: Vec::new(),
            aa_calls: 0,
            ab_calls: 0,
            bb_calls: 0,
        };

        for toc in tocs {
            gtc.read_toc_entry(reader, toc)?;
        }

        if gtc.num_calls == 0 {
            gtc.num_calls = (gtc.aa_calls + i64::from(gtc.ab_calls) + gtc.bb_calls) as i32;
        }

        gtc.normalize_intensities(reader, all_normalization_ids, unique_normalization_ids)?;
        gtc.calculate_r_and_theta();

        Ok(gtc)
    }

    fn read_toc_entry(&mut self, reader: &mut InfiniumReader, toc: FileToc) -> Result<()> {
        match toc.id {
            TAG_NUM_SNPS => self.number_of_snps = toc.offset,
            TAG_PLOIDY => self.ploidy = toc.offset,
            TAG_PLOIDY_TYPE => self.ploidy_type = toc.offset,
            TAG_SAMPLE_NAME => self.sample_name = Some(reader.read_string_at(toc)?),
            TAG_SAMPLE_PLATE => self.sample_plate = Some(reader.read_string_at(toc)?),
            TAG_SAMPLE_WELL => self.sample_well = Some(reader.read_string_at(toc)?),
            TAG_CLUSTER_FILE => self.cluster_file = Some(reader.read_string_at(toc)?),
            TAG_SNP_MANIFEST => self.snp_manifest = Some(reader.read_string_at(toc)?),
            TAG_IMAGING_DATE => self.imaging_date = Some(reader.read_string_at(toc)?),
            TAG_AUTOCALL_DATE => self.auto_call_date = Some(reader.read_string_at(toc)?),
            TAG_AUTOCALL_VERSION => self.auto_call_version = Some(reader.read_string_at(toc)?),
            TAG_TRANSFORMATIONS => {
                self.normalization_transformations = Some(parse_transformations(reader, toc)?);
            }
            TAG_RAW_CONTROL_X_INTENSITIES => {
                self.raw_control_x_intensities = Some(reader.read_u16_array_at(toc)?);
            }
            TAG_RAW_CONTROL_Y_INTENSITIES => {
                self.raw_control_y_intensities = Some(reader.read_u16_array_at(toc)?);
            }
            TAG_RAW_X_INTENSITIES => {
                self.raw_x_intensities = Some(reader.read_u16_array_at(toc)?);
            }
            TAG_RAW_Y_INTENSITIES => {
                self.raw_y_intensities = Some(reader.read_u16_array_at(toc)?);
            }
            TAG_GENOTYPES => {
                let bytes = reader.read_i8_array_at(toc)?;
                for &g in &bytes {
                    match g {
                        AA_CALL => self.aa_calls += 1,
                        AB_CALL => self.ab_calls += 1,
                        BB_CALL => self.bb_calls += 1,
                        _ => {}
                    }
                }
                self.genotype_bytes = Some(bytes);
            }
            TAG_BASE_CALLS => {
                self.base_calls = Some(parse_base_calls(reader, toc)?);
            }
            TAG_GENOTYPE_SCORES => {
                self.genotype_scores = Some(reader.read_f32_array_at(toc)?);
            }
            TAG_SCANNER_INFO => {
                self.scanner_name = Some(reader.read_string_at(toc)?);
                self.pmt_green = reader.read_i32_le()?;
                self.pmt_red = reader.read_i32_le()?;
                self.scanner_version = Some(reader.read_string()?);
                self.imaging_user = Some(reader.read_string()?);
            }
            TAG_CALL_RATE => {
                self.call_rate = f64::from(reader.read_f32_at(toc)?);
            }
            TAG_GENDER => {
                reader.seek_to(toc.offset)?;
                let b = reader.read_u8()?;
                self.gender = Some(char::from(b).to_string());
            }
            TAG_LOG_R_DEV => self.log_r_dev = reader.read_f32_at(toc)?,
            TAG_P_10_GC => self.p10_gc = reader.read_f32_at(toc)?,
            TAG_DX => self.dx = reader.read_i32_at(toc)?,
            TAG_EXTENDED_SAMPLE_DATA => {
                self.p50_gc = reader.read_f32_at(toc)?;
                self.num_calls = reader.read_i32_le()?;
                self.num_no_calls = reader.read_i32_le()?;
                self.num_intensity_only = reader.read_i32_le()?;
            }
            TAG_B_ALLELE_FREQS => {
                self.b_allele_freqs = Some(reader.read_f32_array_at(toc)?);
            }
            TAG_LOG_R_RATIOS => {
                self.log_r_ratios = Some(reader.read_f32_array_at(toc)?);
            }
            TAG_INTENSITY_X_PERCENTILES => {
                let p05 = i32::from(reader.read_u16_at(toc)?);
                let p50 = i32::from(reader.read_u16_le()?);
                let p95 = i32::from(reader.read_u16_le()?);
                self.red_intensity_percentiles = Some(IntensityPercentiles { p05, p50, p95 });
            }
            TAG_INTENSITY_Y_PERCENTILES => {
                let p05 = i32::from(reader.read_u16_at(toc)?);
                let p50 = i32::from(reader.read_u16_le()?);
                let p95 = i32::from(reader.read_u16_le()?);
                self.green_intensity_percentiles = Some(IntensityPercentiles { p05, p50, p95 });
            }
            TAG_SENTRIX_ID => self.sentrix_barcode = Some(reader.read_string_at(toc)?),
            _ => {}
        }
        Ok(())
    }

    fn normalize_intensities(
        &mut self,
        reader: &InfiniumReader,
        all_normalization_ids: &[i32],
        unique_normalization_ids: &[i32],
    ) -> Result<()> {
        if self.number_of_snps < 0
            || self.number_of_snps as usize > crate::arrays::infinium::MAX_ARRAY_LEN
        {
            return Err(reader.format_err(format!(
                "invalid numberOfSnps {} in GTC file",
                self.number_of_snps
            )));
        }
        let n_snps = self.number_of_snps as usize;
        let raw_x = self
            .raw_x_intensities
            .as_deref()
            .ok_or_else(|| reader.format_err("GTC file is missing raw X intensities (tag 1000)"))?;
        let raw_y = self
            .raw_y_intensities
            .as_deref()
            .ok_or_else(|| reader.format_err("GTC file is missing raw Y intensities (tag 1001)"))?;
        if raw_x.len() > n_snps || raw_y.len() < raw_x.len() {
            return Err(reader.format_err(format!(
                "GTC raw intensity lengths ({}, {}) do not match numberOfSnps ({n_snps})",
                raw_x.len(),
                raw_y.len()
            )));
        }
        let xforms = self.normalization_transformations.as_deref().unwrap_or(&[]);

        let mut norm_x = vec![0.0f32; n_snps];
        let mut norm_y = vec![0.0f32; n_snps];

        for i in 0..raw_x.len() {
            let rx = raw_x[i];
            let ry = raw_y[i];
            let norm_index = if i < all_normalization_ids.len() {
                let norm_id = all_normalization_ids[i];
                unique_normalization_ids
                    .iter()
                    .position(|&id| id == norm_id)
            } else {
                None
            };

            if let Some(idx) = norm_index {
                let xform = xforms.get(idx).ok_or_else(|| {
                    reader.format_err(format!(
                        "normalization index {idx} out of bounds for {} transformations",
                        xforms.len()
                    ))
                })?;
                let temp_x = rx as f32 - xform.offset_x;
                let temp_y = ry as f32 - xform.offset_y;
                let theta = f64::from(xform.theta);
                let temp_x2 = theta.cos() * f64::from(temp_x) + theta.sin() * f64::from(temp_y);
                let mut temp_y2 =
                    -theta.sin() * f64::from(temp_x) + theta.cos() * f64::from(temp_y);
                let mut temp_x3 = temp_x2 - f64::from(xform.shear) * temp_y2;

                if temp_x3 < 0.0 {
                    temp_x3 = 0.0;
                }
                if temp_y2 < 0.0 {
                    temp_y2 = 0.0;
                }

                norm_x[i] = (temp_x3 / f64::from(xform.scale_x)) as f32;
                norm_y[i] = (temp_y2 / f64::from(xform.scale_y)) as f32;
            } else {
                norm_x[i] = rx as f32;
                norm_y[i] = ry as f32;
            }
        }

        self.normalized_x_intensities = norm_x;
        self.normalized_y_intensities = norm_y;
        Ok(())
    }

    fn calculate_r_and_theta(&mut self) {
        let len = self.normalized_x_intensities.len();
        let mut r = Vec::with_capacity(len);
        let mut theta = Vec::with_capacity(len);
        for i in 0..len {
            let x = f64::from(self.normalized_x_intensities[i]);
            let y = f64::from(self.normalized_y_intensities[i]);
            theta.push((2.0 * ((y / x).atan() / std::f64::consts::PI)) as f32);
            r.push((x + y) as f32);
        }
        self.r_ilmn = r;
        self.theta_ilmn = theta;
    }

    pub fn het_percent(&self) -> f64 {
        f64::from(self.ab_calls) / f64::from(self.num_calls)
    }

    pub fn record(&self, index: usize) -> Option<GtcRecord> {
        let raw_x = *self.raw_x_intensities.as_deref()?.get(index)?;
        let raw_y = *self.raw_y_intensities.as_deref()?.get(index)?;
        let genotype = *self.genotype_bytes.as_deref()?.get(index)?;
        let genotype_score = *self.genotype_scores.as_deref()?.get(index)?;
        let normalized_x_intensity = *self.normalized_x_intensities.get(index)?;
        let normalized_y_intensity = *self.normalized_y_intensities.get(index)?;
        let r_ilmn = *self.r_ilmn.get(index)?;
        let theta_ilmn = *self.theta_ilmn.get(index)?;
        let b_allele_freq = *self.b_allele_freqs.as_deref()?.get(index)?;
        let log_r_ratio = *self.log_r_ratios.as_deref()?.get(index)?;
        Some(GtcRecord {
            raw_x_intensity: raw_x,
            raw_y_intensity: raw_y,
            genotype,
            genotype_score,
            normalized_x_intensity,
            normalized_y_intensity,
            r_ilmn,
            theta_ilmn,
            b_allele_freq,
            log_r_ratio,
        })
    }
}

fn parse_transformations(
    reader: &mut InfiniumReader,
    toc: FileToc,
) -> Result<Vec<InfiniumTransformation>> {
    reader.seek_to(toc.offset)?;
    let raw_len = reader.read_i32_le()?;
    let len = reader.check_array_len(raw_len, 52, "GTC transformations")?;
    let mut out = Vec::with_capacity(len);
    for _ in 0..len {
        out.push(InfiniumTransformation {
            version: reader.read_i32_le()?,
            offset_x: reader.read_f32_le()?,
            offset_y: reader.read_f32_le()?,
            scale_x: reader.read_f32_le()?,
            scale_y: reader.read_f32_le()?,
            shear: reader.read_f32_le()?,
            theta: reader.read_f32_le()?,
            reserved1: reader.read_f32_le()?,
            reserved2: reader.read_f32_le()?,
            reserved3: reader.read_f32_le()?,
            reserved4: reader.read_f32_le()?,
            reserved5: reader.read_f32_le()?,
            reserved6: reader.read_f32_le()?,
        });
    }
    Ok(out)
}

fn parse_base_calls(reader: &mut InfiniumReader, toc: FileToc) -> Result<Vec<[i8; 2]>> {
    reader.seek_to(toc.offset)?;
    let raw_len = reader.read_i32_le()?;
    let len = reader.check_array_len(raw_len, 2, "GTC base calls")?;
    let mut out = Vec::with_capacity(len);
    for _ in 0..len {
        let mut a = reader.read_i8()?;
        let mut b = reader.read_i8()?;
        if a == 0 {
            a = b'-' as i8;
        }
        if b == 0 {
            b = b'-' as i8;
        }
        out.push([a, b]);
    }
    Ok(out)
}
