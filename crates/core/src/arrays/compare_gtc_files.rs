//! `CompareGtcFiles`, mirroring Picard 3.5.0
//! (`picard.arrays.illumina.CompareGtcFiles`).
//!
//! Compares two Illumina `.gtc` files generated on the same chip (given by
//! `ILLUMINA_BEAD_POOL_MANIFEST_FILE` / `BPM_FILE`). Variable fields (dates,
//! sample metadata, TOC entry count) are ignored, missing/zero-only version
//! mismatches warn without failing, float arrays are compared truncated to 3
//! decimal places (`BigDecimal.ROUND_DOWN`), and any remaining difference logs
//! an error and exits 1 (0 when identical).

use std::path::Path;

use crate::arrays::bpm::IlluminaBpmFile;
use crate::arrays::gtc::InfiniumGtcFile;
use crate::error::{Error, Result};
use crate::metric::{MetricRow, MetricsOutput, ToolOutput, Value};
use crate::registry::{Invocation, Opt, Status, Tool};

/// Columns of the structured summary table returned to Python / CLI verbs.
pub const COLUMNS: [&str; 2] = ["FIELD", "DIFFERENCE"];

pub const TOOL: Tool = Tool {
    name: "CompareGtcFiles",
    summary: "compares two Illumina GTC files on the same BPM chip manifest, ignoring variable \
              dates and sample metadata and comparing float arrays to 3 decimal places, as \
              Picard's CompareGtcFiles does: exits 1 when they differ. Best effort (tier D).",
    options: &[
        Opt::path(
            &["INPUT", "I"],
            "GTC input files to compare; give exactly two.",
        )
        .repeated()
        .required(),
        Opt::path(
            &["ILLUMINA_BEAD_POOL_MANIFEST_FILE", "BPM_FILE"],
            "The Illumina Bead Pool Manifest (.bpm) file.",
        )
        .required(),
        Opt::rejected(&["OUTPUT", "O"]),
        crate::registry::STRINGENCY_NO_RECORDS,
        crate::registry::REFERENCE_NOT_DECODED,
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
    ],
    run: run_tool,
    collector: None,
    status: Some(status),
};

struct DiffRow {
    field: String,
    difference: String,
}

impl MetricRow for DiffRow {
    const CLASS: &'static str = "picard.arrays.illumina.CompareGtcFiles";
    const COLUMNS: &'static [&'static str] = &COLUMNS;

    fn values(&self) -> Vec<Value> {
        vec![
            Value::Str(self.field.clone()),
            Value::Str(self.difference.clone()),
        ]
    }
}

/// Result of comparing two GTC files.
pub struct Comparison {
    pub warnings: Vec<String>,
    pub errors: Vec<(String, String)>,
    pub output: ToolOutput,
}

impl Comparison {
    pub fn status_code(&self) -> u8 {
        if self.errors.is_empty() { 0 } else { 1 }
    }
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    Ok(compare(inv)?.output)
}

/// The Picard face: warnings and errors on standard error, Picard's exit code (0 or 1).
pub fn run_cli(args: &[String]) -> Result<u8> {
    Ok(status(&TOOL.parse(args)?)?.code)
}

fn status(inv: &Invocation) -> Result<Status> {
    for note in &inv.notes {
        crate::note!("bammetrics: {note}");
    }
    let cmp = compare(inv)?;
    for warn in &cmp.warnings {
        crate::note!("WARNING\tCompareGtcFiles\t{warn}");
    }
    for (_, err) in &cmp.errors {
        crate::note!("ERROR\tCompareGtcFiles\t{err}");
    }
    let code = cmp.status_code();
    Ok(Status {
        code,
        ..Status::done(cmp.output, None)
    })
}

/// Compare the two GTC inputs of `inv` against their shared BPM.
pub fn compare(inv: &Invocation) -> Result<Comparison> {
    let inputs = inv.all("INPUT");
    if inputs.len() != 2 {
        return Err(Error::Usage(format!(
            "INPUT must be specified exactly twice (got {})",
            inputs.len()
        )));
    }
    let bpm_path =
        Path::new(inv.get("ILLUMINA_BEAD_POOL_MANIFEST_FILE").ok_or_else(|| {
            Error::Usage("ILLUMINA_BEAD_POOL_MANIFEST_FILE is required".to_owned())
        })?);

    let bpm = IlluminaBpmFile::read(bpm_path)?;
    let g1 = InfiniumGtcFile::read_with_bpm(Path::new(&inputs[0]), &bpm)?;
    let g2 = InfiniumGtcFile::read_with_bpm(Path::new(&inputs[1]), &bpm)?;

    let mut warnings = Vec::new();
    let mut errors = Vec::new();

    // Version mismatch is warning-only (compareVersions).
    if g1.file_version != g2.file_version {
        warnings.push(format!(
            "File versions do not match ( {} vs {} )",
            g1.file_version, g2.file_version
        ));
    }

    // Scalar String getters (excluding ignored: SampleName, SamplePlate, SampleWell,
    // AutoCallDate, ImagingDate).
    cmp_opt_str(
        "getIdentifier",
        Some(&g1.identifier),
        Some(&g2.identifier),
        &mut warnings,
        &mut errors,
    );
    cmp_opt_str(
        "getClusterFile",
        g1.cluster_file.as_deref(),
        g2.cluster_file.as_deref(),
        &mut warnings,
        &mut errors,
    );
    cmp_opt_str(
        "getSnpManifest",
        g1.snp_manifest.as_deref(),
        g2.snp_manifest.as_deref(),
        &mut warnings,
        &mut errors,
    );
    cmp_opt_str(
        "getAutoCallVersion",
        g1.auto_call_version.as_deref(),
        g2.auto_call_version.as_deref(),
        &mut warnings,
        &mut errors,
    );
    cmp_opt_str(
        "getScannerName",
        g1.scanner_name.as_deref(),
        g2.scanner_name.as_deref(),
        &mut warnings,
        &mut errors,
    );
    cmp_opt_str(
        "getScannerVersion",
        g1.scanner_version.as_deref(),
        g2.scanner_version.as_deref(),
        &mut warnings,
        &mut errors,
    );
    cmp_opt_str(
        "getImagingUser",
        g1.imaging_user.as_deref(),
        g2.imaging_user.as_deref(),
        &mut warnings,
        &mut errors,
    );
    cmp_opt_str(
        "getGender",
        g1.gender.as_deref(),
        g2.gender.as_deref(),
        &mut warnings,
        &mut errors,
    );
    cmp_opt_str(
        "getSentrixBarcode",
        g1.sentrix_barcode.as_deref(),
        g2.sentrix_barcode.as_deref(),
        &mut warnings,
        &mut errors,
    );

    // Scalar int getters (checkNulls treats one-side-0 as version mismatch warning).
    cmp_i32(
        "getPmtGreen",
        g1.pmt_green,
        g2.pmt_green,
        &mut warnings,
        &mut errors,
    );
    cmp_i32(
        "getPmtRed",
        g1.pmt_red,
        g2.pmt_red,
        &mut warnings,
        &mut errors,
    );
    cmp_i32(
        "getNumberOfSnps",
        g1.number_of_snps,
        g2.number_of_snps,
        &mut warnings,
        &mut errors,
    );
    cmp_i32(
        "getNumCalls",
        g1.num_calls,
        g2.num_calls,
        &mut warnings,
        &mut errors,
    );
    cmp_i32(
        "getNumNoCalls",
        g1.num_no_calls,
        g2.num_no_calls,
        &mut warnings,
        &mut errors,
    );
    cmp_i32(
        "getPloidy",
        g1.ploidy,
        g2.ploidy,
        &mut warnings,
        &mut errors,
    );
    cmp_i32(
        "getPloidyType",
        g1.ploidy_type,
        g2.ploidy_type,
        &mut warnings,
        &mut errors,
    );
    cmp_i32(
        "getNumIntensityOnly",
        g1.num_intensity_only,
        g2.num_intensity_only,
        &mut warnings,
        &mut errors,
    );
    cmp_i32("getDx", g1.dx, g2.dx, &mut warnings, &mut errors);
    cmp_i32(
        "getAbCalls",
        g1.ab_calls,
        g2.ab_calls,
        &mut warnings,
        &mut errors,
    );

    // Intensity percentile getters (Picard dereferences red/green percentiles;
    // fail if missing, matching InvocationTargetException -> PicardException).
    let (r1, r2) = match (g1.red_intensity_percentiles, g2.red_intensity_percentiles) {
        (Some(a), Some(b)) => (a, b),
        _ => {
            return Err(Error::Metric(format!(
                "{}: GTC file is missing red intensity percentiles (tag 1014)",
                inputs[0]
            )));
        }
    };
    let (gr1, gr2) = match (
        g1.green_intensity_percentiles,
        g2.green_intensity_percentiles,
    ) {
        (Some(a), Some(b)) => (a, b),
        _ => {
            return Err(Error::Metric(format!(
                "{}: GTC file is missing green intensity percentiles (tag 1015)",
                inputs[0]
            )));
        }
    };
    cmp_i32("getP05Red", r1.p05, r2.p05, &mut warnings, &mut errors);
    cmp_i32("getP50Red", r1.p50, r2.p50, &mut warnings, &mut errors);
    cmp_i32("getP95Red", r1.p95, r2.p95, &mut warnings, &mut errors);
    cmp_i32("getP05Green", gr1.p05, gr2.p05, &mut warnings, &mut errors);
    cmp_i32("getP50Green", gr1.p50, gr2.p50, &mut warnings, &mut errors);
    cmp_i32("getP95Green", gr1.p95, gr2.p95, &mut warnings, &mut errors);

    // Scalar long getters (Java Long.equals(0) is false, so 0 vs non-0 is an error).
    cmp_i64("getAaCalls", g1.aa_calls, g2.aa_calls, &mut errors);
    cmp_i64("getBbCalls", g1.bb_calls, g2.bb_calls, &mut errors);

    // Scalar float getters (checkNulls treats one-side-0.0f as warning).
    cmp_f32(
        "getLogRDev",
        g1.log_r_dev,
        g2.log_r_dev,
        &mut warnings,
        &mut errors,
    );
    cmp_f32("getP10GC", g1.p10_gc, g2.p10_gc, &mut warnings, &mut errors);
    cmp_f32("getP50GC", g1.p50_gc, g2.p50_gc, &mut warnings, &mut errors);

    // Scalar double getters (Java Double.equals(0.0f) is false, so exact boxed Double.equals).
    cmp_f64("getCallRate", g1.call_rate, g2.call_rate, &mut errors);
    cmp_f64(
        "getHetPercent",
        g1.het_percent(),
        g2.het_percent(),
        &mut errors,
    );

    // Array getters: int[], byte[], byte[][], float[].
    cmp_i32_array(
        "getRawControlXIntensities",
        g1.raw_control_x_intensities.as_deref(),
        g2.raw_control_x_intensities.as_deref(),
        &mut warnings,
        &mut errors,
    );
    cmp_i32_array(
        "getRawControlYIntensities",
        g1.raw_control_y_intensities.as_deref(),
        g2.raw_control_y_intensities.as_deref(),
        &mut warnings,
        &mut errors,
    );
    cmp_i32_array(
        "getRawXIntensities",
        g1.raw_x_intensities.as_deref(),
        g2.raw_x_intensities.as_deref(),
        &mut warnings,
        &mut errors,
    );
    cmp_i32_array(
        "getRawYIntensities",
        g1.raw_y_intensities.as_deref(),
        g2.raw_y_intensities.as_deref(),
        &mut warnings,
        &mut errors,
    );
    cmp_i8_array(
        "getGenotypeBytes",
        g1.genotype_bytes.as_deref(),
        g2.genotype_bytes.as_deref(),
        &mut warnings,
        &mut errors,
    );
    cmp_base_calls(
        "getBaseCalls",
        g1.base_calls.as_deref(),
        g2.base_calls.as_deref(),
        &mut warnings,
        &mut errors,
    );
    cmp_f32_array(
        "getGenotypeScores",
        g1.genotype_scores.as_deref(),
        g2.genotype_scores.as_deref(),
        &mut warnings,
        &mut errors,
    )?;
    cmp_f32_array(
        "getNormalizedXIntensities",
        Some(&g1.normalized_x_intensities),
        Some(&g2.normalized_x_intensities),
        &mut warnings,
        &mut errors,
    )?;
    cmp_f32_array(
        "getNormalizedYIntensities",
        Some(&g1.normalized_y_intensities),
        Some(&g2.normalized_y_intensities),
        &mut warnings,
        &mut errors,
    )?;
    cmp_f32_array(
        "getbAlleleFreqs",
        g1.b_allele_freqs.as_deref(),
        g2.b_allele_freqs.as_deref(),
        &mut warnings,
        &mut errors,
    )?;
    cmp_f32_array(
        "getLogRRatios",
        g1.log_r_ratios.as_deref(),
        g2.log_r_ratios.as_deref(),
        &mut warnings,
        &mut errors,
    )?;
    cmp_f32_array(
        "getRIlmn",
        Some(&g1.r_ilmn),
        Some(&g2.r_ilmn),
        &mut warnings,
        &mut errors,
    )?;
    cmp_f32_array(
        "getThetaIlmn",
        Some(&g1.theta_ilmn),
        Some(&g2.theta_ilmn),
        &mut warnings,
        &mut errors,
    )?;

    let rows: Vec<DiffRow> = errors
        .iter()
        .map(|(field, msg)| DiffRow {
            field: field.clone(),
            difference: msg.clone(),
        })
        .collect();
    let table = MetricsOutput::from_rows(&rows, None);
    let mut output = ToolOutput::file(table);
    output.status = if errors.is_empty() { 0 } else { 1 };

    Ok(Comparison {
        warnings,
        errors,
        output,
    })
}

fn check_nulls_opt<T>(
    a: Option<T>,
    b: Option<T>,
    method: &str,
    warnings: &mut Vec<String>,
) -> Option<(T, T)> {
    match (a, b) {
        (None, None) => {
            warnings.push(format!(
                "Field {method} is missing from both files.  Strange."
            ));
            None
        }
        (None, Some(_)) | (Some(_), None) => {
            warnings.push(format!(
                "Field {method} is missing from one of the files. Version mismatch likely"
            ));
            None
        }
        (Some(x), Some(y)) => Some((x, y)),
    }
}

fn cmp_opt_str(
    method: &str,
    a: Option<&str>,
    b: Option<&str>,
    warnings: &mut Vec<String>,
    errors: &mut Vec<(String, String)>,
) {
    let Some((x, y)) = check_nulls_opt(a, b, method, warnings) else {
        return;
    };
    if x != y {
        errors.push((
            method.to_owned(),
            format!("{method} does not match ( {x} vs {y} )"),
        ));
    }
}

fn cmp_i32(
    method: &str,
    a: i32,
    b: i32,
    warnings: &mut Vec<String>,
    errors: &mut Vec<(String, String)>,
) {
    if (a == 0) ^ (b == 0) {
        warnings.push(format!(
            "Field {method} is not in both files. Version mismatch likely"
        ));
        return;
    }
    if a != b {
        errors.push((
            method.to_owned(),
            format!("{method} does not match ( {a} vs {b} )"),
        ));
    }
}

fn cmp_i64(method: &str, a: i64, b: i64, errors: &mut Vec<(String, String)>) {
    if a != b {
        errors.push((
            method.to_owned(),
            format!("{method} does not match ( {a} vs {b} )"),
        ));
    }
}

fn java_f32_eq(a: f32, b: f32) -> bool {
    if a.is_nan() && b.is_nan() {
        true
    } else {
        a.to_bits() == b.to_bits()
    }
}

fn java_f64_eq(a: f64, b: f64) -> bool {
    if a.is_nan() && b.is_nan() {
        true
    } else {
        a.to_bits() == b.to_bits()
    }
}

fn cmp_f32(
    method: &str,
    a: f32,
    b: f32,
    warnings: &mut Vec<String>,
    errors: &mut Vec<(String, String)>,
) {
    let a_zero = a.to_bits() == 0;
    let b_zero = b.to_bits() == 0;
    if a_zero ^ b_zero {
        warnings.push(format!(
            "Field {method} is not in both files. Version mismatch likely"
        ));
        return;
    }
    if !java_f32_eq(a, b) {
        errors.push((
            method.to_owned(),
            format!("{method} does not match ( {a} vs {b} )"),
        ));
    }
}

fn cmp_f64(method: &str, a: f64, b: f64, errors: &mut Vec<(String, String)>) {
    if !java_f64_eq(a, b) {
        errors.push((
            method.to_owned(),
            format!("{method} does not match ( {a} vs {b} )"),
        ));
    }
}

fn cmp_i32_array(
    method: &str,
    a: Option<&[i32]>,
    b: Option<&[i32]>,
    warnings: &mut Vec<String>,
    errors: &mut Vec<(String, String)>,
) {
    let Some((x, y)) = check_nulls_opt(a, b, method, warnings) else {
        return;
    };
    if x.len() != y.len() {
        errors.push((
            method.to_owned(),
            format!(
                "{method} do not match. Arrays of different lengths. ( {} vs {} )",
                x.len(),
                y.len()
            ),
        ));
        return;
    }
    let diffs = x.iter().zip(y).filter(|(u, v)| u != v).count();
    if diffs > 0 {
        errors.push((
            method.to_owned(),
            format!("{method} do not match. {diffs} elements of the array differ."),
        ));
    }
}

fn cmp_i8_array(
    method: &str,
    a: Option<&[i8]>,
    b: Option<&[i8]>,
    warnings: &mut Vec<String>,
    errors: &mut Vec<(String, String)>,
) {
    let Some((x, y)) = check_nulls_opt(a, b, method, warnings) else {
        return;
    };
    if x.len() != y.len() {
        errors.push((
            method.to_owned(),
            format!(
                "{method} do not match. Arrays of different lengths. ( {} vs {} )",
                x.len(),
                y.len()
            ),
        ));
        return;
    }
    let diffs = x.iter().zip(y).filter(|(u, v)| u != v).count();
    if diffs > 0 {
        errors.push((
            method.to_owned(),
            format!("{method} do not match. {diffs} elements of the array differ."),
        ));
    }
}

fn cmp_base_calls(
    method: &str,
    a: Option<&[[i8; 2]]>,
    b: Option<&[[i8; 2]]>,
    warnings: &mut Vec<String>,
    errors: &mut Vec<(String, String)>,
) {
    let Some((x, y)) = check_nulls_opt(a, b, method, warnings) else {
        return;
    };
    if x.len() != y.len() {
        errors.push((
            method.to_owned(),
            format!(
                "{method} do not match. Arrays of different lengths. ( {} vs {} )",
                x.len(),
                y.len()
            ),
        ));
        return;
    }
    let mut diffs = 0usize;
    for (u, v) in x.iter().zip(y) {
        if u[0] != v[0] {
            diffs += 1;
        }
        if u[1] != v[1] {
            diffs += 1;
        }
    }
    if diffs > 0 {
        errors.push((
            method.to_owned(),
            format!("{method} do not match. {diffs} elements of the array differ."),
        ));
    }
}

fn cmp_f32_array(
    method: &str,
    a: Option<&[f32]>,
    b: Option<&[f32]>,
    warnings: &mut Vec<String>,
    errors: &mut Vec<(String, String)>,
) -> Result<()> {
    let Some((x, y)) = check_nulls_opt(a, b, method, warnings) else {
        return Ok(());
    };
    if x.len() != y.len() {
        errors.push((
            method.to_owned(),
            format!(
                "{method} do not match. Arrays of different lengths. ( {} vs {} )",
                x.len(),
                y.len()
            ),
        ));
        return Ok(());
    }
    let mut diffs = 0usize;
    for (&u, &v) in x.iter().zip(y) {
        if u.is_nan() || v.is_nan() {
            if !(u.is_nan() && v.is_nan()) {
                diffs += 1;
            }
        } else {
            let d1 = truncate_3dp(u)?;
            let d2 = truncate_3dp(v)?;
            if d1 != d2 {
                diffs += 1;
            }
        }
    }
    if diffs > 0 {
        errors.push((
            method.to_owned(),
            format!("{method} do not match. {diffs} elements of the array differ."),
        ));
    }
    Ok(())
}

/// Match Java `BigDecimal.valueOf((double) f).setScale(3, RoundingMode.DOWN)`:
/// exact truncation toward zero at 3 decimal places of `f64::from(f)`.
fn truncate_3dp(f: f32) -> Result<String> {
    let d = f64::from(f);
    if !d.is_finite() {
        return Err(Error::Usage(format!(
            "Infinite float value ({d}) cannot be converted to BigDecimal"
        )));
    }
    if d == 0.0 {
        return Ok("0.000".to_owned());
    }
    let neg = d.is_sign_negative();
    let abs = d.abs();
    let sci = format!("{abs:e}");
    let (mantissa, exp_str) = sci.split_once('e').expect("scientific form");
    let exp: i32 = exp_str.parse().expect("exponent");
    let digits: Vec<u8> = mantissa
        .bytes()
        .filter(u8::is_ascii_digit)
        .map(|b| b - b'0')
        .collect();
    // Decimal point is at index `point = exp + 1` in `digits` (0.digits * 10^point).
    let point = exp + 1;
    let keep = point + 3;
    if keep <= 0 {
        return Ok("0.000".to_owned());
    }
    let digit_at = |i: i32| -> u8 {
        if i < 0 {
            0
        } else {
            digits.get(i as usize).copied().unwrap_or(0)
        }
    };
    let mut whole = String::new();
    if point <= 0 {
        whole.push('0');
    } else {
        for i in 0..point {
            whole.push(char::from(b'0' + digit_at(i)));
        }
    }
    let mut frac = String::with_capacity(3);
    for i in point..point + 3 {
        frac.push(char::from(b'0' + digit_at(i)));
    }
    let all_zero = whole == "0" && frac == "000";
    if neg && !all_zero {
        Ok(format!("-{whole}.{frac}"))
    } else {
        Ok(format!("{whole}.{frac}"))
    }
}
