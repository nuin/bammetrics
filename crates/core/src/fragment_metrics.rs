//! `CollectFragmentMetrics` (docs/07 wave W44): cell-free DNA (cfDNA)
//! fragmentomics metrics combining an insert-size histogram reused directly
//! from `CollectInsertSizeMetrics` (tier A histogram parity by reuse) with
//! short/mononucleosome/dinucleosome fragment ratios and 5' 4-mer end-motif
//! diversity (normalized Shannon entropy / MDS, Jiang et al. 2020).
//! Not a Picard tool.

use std::path::PathBuf;

use noodles::{bam, sam};

use crate::error::{Error, Result};
use crate::histogram::Histogram;
use crate::insert_size::{self, InsertSize, Orientation};
use crate::levels::Level;
use crate::metric::{
    HistogramSection, HistogramSeries, MetricRow, MetricsOutput, ToolOutput, Value,
};
use crate::pass::{self, Accumulator};
use crate::registry::{Invocation, Opt, Tool, check_writable};
use crate::site_counts::sample_name;

/// Primary metrics class (`bammetrics.qc.FragmentMetrics`).
pub const CLASS: &str = "bammetrics.qc.FragmentMetrics";
/// Sidecar end-motif metrics class (`bammetrics.qc.FragmentEndMotifMetrics`).
pub const END_MOTIF_CLASS: &str = "bammetrics.qc.FragmentEndMotifMetrics";

/// Default short cfDNA fragment window (bp, inclusive).
pub const DEFAULT_SHORT_MIN: i64 = 90;
pub const DEFAULT_SHORT_MAX: i64 = 150;
/// Default mononucleosome cfDNA fragment window (bp, inclusive).
pub const DEFAULT_LONG_MIN: i64 = 151;
pub const DEFAULT_LONG_MAX: i64 = 220;
/// Default dinucleosome cfDNA fragment window (bp, inclusive).
pub const DEFAULT_DINUC_MIN: i64 = 300;
pub const DEFAULT_DINUC_MAX: i64 = 400;

pub const TOOL: Tool = Tool {
    name: "CollectFragmentMetrics",
    summary: "computes cfDNA fragmentomics metrics: fragment-length distribution (reusing \
              CollectInsertSizeMetrics), short/mononucleosome/dinucleosome ratios, and 5' 4-mer \
              end-motif diversity (not a Picard tool).",
    options: &[
        Opt::path(
            &["END_MOTIF_OUTPUT", "EM"],
            "Optional path to write the 256-row 5' 4-mer end-motif frequency table.",
        )
        .written(),
        Opt::text(&["SAMPLE_NAME", "SM"], "Override sample name in output."),
        Opt::bool(
            &["INCLUDE_DUPLICATES"],
            "Count reads flagged as duplicates (default false).",
        ),
        Opt::int(
            &["SHORT_MIN"],
            "Minimum length (bp) for short cfDNA fragments (default 90).",
        ),
        Opt::int(
            &["SHORT_MAX"],
            "Maximum length (bp) for short cfDNA fragments (default 150).",
        ),
        Opt::int(
            &["LONG_MIN"],
            "Minimum length (bp) for mononucleosome fragments (default 151).",
        ),
        Opt::int(
            &["LONG_MAX"],
            "Maximum length (bp) for mononucleosome fragments (default 220).",
        ),
        Opt::int(
            &["DINUC_MIN"],
            "Minimum length (bp) for dinucleosome fragments (default 300).",
        ),
        Opt::int(
            &["DINUC_MAX"],
            "Maximum length (bp) for dinucleosome fragments (default 400).",
        ),
        crate::registry::STOP_AFTER_OPTION,
    ],
    run,
    collector: Some(collector),
    status: None,
};

#[derive(Clone, Debug)]
pub struct FragmentRow {
    pub sample: String,
    pub total_fragments: i64,
    pub median_fragment_length: f64,
    pub modal_fragment_length: i64,
    pub mean_fragment_length: f64,
    pub short_fragments: i64,
    pub mononucleosome_fragments: i64,
    pub dinucleosome_fragments: i64,
    pub short_fraction: f64,
    pub mononucleosome_fraction: f64,
    pub dinucleosome_fraction: f64,
    pub short_to_long_ratio: f64,
    pub end_motif_count: i64,
    pub end_motif_entropy: f64,
    pub top_end_motif: String,
    pub top_end_motif_fraction: f64,
}

impl MetricRow for FragmentRow {
    const CLASS: &'static str = CLASS;
    const COLUMNS: &'static [&'static str] = &[
        "SAMPLE",
        "TOTAL_FRAGMENTS",
        "MEDIAN_FRAGMENT_LENGTH",
        "MODAL_FRAGMENT_LENGTH",
        "MEAN_FRAGMENT_LENGTH",
        "SHORT_FRAGMENTS",
        "MONONUCLEOSOME_FRAGMENTS",
        "DINUCLEOSOME_FRAGMENTS",
        "SHORT_FRACTION",
        "MONONUCLEOSOME_FRACTION",
        "DINUCLEOSOME_FRACTION",
        "SHORT_TO_LONG_RATIO",
        "END_MOTIF_COUNT",
        "END_MOTIF_ENTROPY",
        "TOP_END_MOTIF",
        "TOP_END_MOTIF_FRACTION",
    ];

    fn values(&self) -> Vec<Value> {
        vec![
            self.sample.clone().into(),
            self.total_fragments.into(),
            self.median_fragment_length.into(),
            self.modal_fragment_length.into(),
            self.mean_fragment_length.into(),
            self.short_fragments.into(),
            self.mononucleosome_fragments.into(),
            self.dinucleosome_fragments.into(),
            self.short_fraction.into(),
            self.mononucleosome_fraction.into(),
            self.dinucleosome_fraction.into(),
            self.short_to_long_ratio.into(),
            self.end_motif_count.into(),
            self.end_motif_entropy.into(),
            self.top_end_motif.clone().into(),
            self.top_end_motif_fraction.into(),
        ]
    }
}

#[derive(Clone, Debug)]
pub struct EndMotifRow {
    pub motif: String,
    pub count: i64,
    pub fraction: f64,
}

impl MetricRow for EndMotifRow {
    const CLASS: &'static str = END_MOTIF_CLASS;
    const COLUMNS: &'static [&'static str] = &["MOTIF", "COUNT", "FRACTION"];

    fn values(&self) -> Vec<Value> {
        vec![
            self.motif.clone().into(),
            self.count.into(),
            self.fraction.into(),
        ]
    }
}

const BASES: [u8; 4] = *b"ACGT";

fn base_to_2bit(b: u8) -> Option<usize> {
    match b.to_ascii_uppercase() {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

fn comp_2bit(code: usize) -> usize {
    3 - code
}

/// Decodes a 4-mer index `0..256` to its uppercase ACGT string.
pub fn decode_4mer(idx: usize) -> String {
    let bytes = [
        BASES[(idx >> 6) & 3],
        BASES[(idx >> 4) & 3],
        BASES[(idx >> 2) & 3],
        BASES[idx & 3],
    ];
    String::from_utf8(bytes.to_vec()).expect("ASCII")
}

/// Extracts the 5' sequenced 4-mer end motif from a mapped record.
///
/// Forward-strand records carry their 5' end in the first 4 bases of `SEQ`.
/// Reverse-strand records are stored reverse-complemented in BAM, so their 5'
/// sequenced end is the reverse-complement of the last 4 bases of `SEQ`.
fn extract_5p_4mer(record: &bam::Record) -> Option<usize> {
    let seq = record.sequence();
    let len = seq.len();
    if len < 4 {
        return None;
    }
    if !record.flags().is_reverse_complemented() {
        let b0 = base_to_2bit(seq.get(0)?)?;
        let b1 = base_to_2bit(seq.get(1)?)?;
        let b2 = base_to_2bit(seq.get(2)?)?;
        let b3 = base_to_2bit(seq.get(3)?)?;
        Some((b0 << 6) | (b1 << 4) | (b2 << 2) | b3)
    } else {
        let b0 = comp_2bit(base_to_2bit(seq.get(len - 1)?)?);
        let b1 = comp_2bit(base_to_2bit(seq.get(len - 2)?)?);
        let b2 = comp_2bit(base_to_2bit(seq.get(len - 3)?)?);
        let b3 = comp_2bit(base_to_2bit(seq.get(len - 4)?)?);
        Some((b0 << 6) | (b1 << 4) | (b2 << 2) | b3)
    }
}

struct FragmentOpts {
    sample: String,
    include_duplicates: bool,
    short_min: i64,
    short_max: i64,
    long_min: i64,
    long_max: i64,
    dinuc_min: i64,
    dinuc_max: i64,
    end_motif_output: Option<PathBuf>,
}

struct FragmentAcc {
    opts: FragmentOpts,
    insert_size: InsertSize,
    motifs: [u64; 256],
}

impl FragmentAcc {
    fn new(opts: FragmentOpts, header: &sam::Header) -> Self {
        let is_opts = insert_size::Options {
            minimum_pct: 0.0,
            include_duplicates: opts.include_duplicates,
            levels: vec![Level::AllReads],
            ..insert_size::Options::default()
        };
        Self {
            opts,
            insert_size: InsertSize::new(&is_opts, header),
            motifs: [0u64; 256],
        }
    }
}

struct FragmentResult {
    row: FragmentRow,
    histogram: Histogram,
    motif_rows: Vec<EndMotifRow>,
    end_motif_output: Option<PathBuf>,
}

impl Accumulator for FragmentAcc {
    type Output = FragmentResult;

    fn accept(&mut self, record: &bam::Record) -> Result<()> {
        self.insert_size.accept(record)?;
        let f = record.flags();
        if f.is_segmented()
            && !f.is_unmapped()
            && !f.is_mate_unmapped()
            && !f.is_secondary()
            && !f.is_supplementary()
            && (self.opts.include_duplicates || !f.is_duplicate())
            && record.template_length() != 0
            && let Some(idx) = extract_5p_4mer(record)
        {
            self.motifs[idx] += 1;
        }
        Ok(())
    }

    fn finish(self) -> Result<FragmentResult> {
        let is_rows = self.insert_size.finish()?;
        // Prefer FR orientation (standard cfDNA library), matching CollectInsertSizeMetrics
        // FR histogram bin-for-bin; fall back to summing all orientations if no FR pairs exist.
        let mut hist = Histogram::new();
        if let Some(fr) = is_rows.iter().find(|r| r.orientation == Orientation::Fr) {
            hist = fr.histogram.clone();
        } else {
            for r in &is_rows {
                for k in r.histogram.keys() {
                    if let Some(v) = r.histogram.get(k) {
                        hist.increment_by(k, v);
                    }
                }
            }
        }

        let mut total_frags = 0u64;
        let mut sum_len = 0.0f64;
        let mut short_frags = 0u64;
        let mut mono_frags = 0u64;
        let mut dinuc_frags = 0u64;
        let mut mode_len = 0i64;
        let mut mode_count = 0u64;

        for len in hist.keys() {
            let cnt = hist.get(len).unwrap_or(0.0).round() as u64;
            total_frags += cnt;
            sum_len += (len as f64) * (cnt as f64);
            if cnt > mode_count {
                mode_count = cnt;
                mode_len = len;
            }
            if len >= self.opts.short_min && len <= self.opts.short_max {
                short_frags += cnt;
            }
            if len >= self.opts.long_min && len <= self.opts.long_max {
                mono_frags += cnt;
            }
            if len >= self.opts.dinuc_min && len <= self.opts.dinuc_max {
                dinuc_frags += cnt;
            }
        }

        let median = if total_frags == 0 { 0.0 } else { hist.median() };
        let mean = if total_frags == 0 {
            0.0
        } else {
            sum_len / (total_frags as f64)
        };
        let denom = total_frags as f64;
        let short_fraction = if total_frags == 0 {
            0.0
        } else {
            (short_frags as f64) / denom
        };
        let mononucleosome_fraction = if total_frags == 0 {
            0.0
        } else {
            (mono_frags as f64) / denom
        };
        let dinucleosome_fraction = if total_frags == 0 {
            0.0
        } else {
            (dinuc_frags as f64) / denom
        };
        let short_to_long_ratio = if mono_frags == 0 {
            0.0
        } else {
            (short_frags as f64) / (mono_frags as f64)
        };

        let motif_total: u64 = self.motifs.iter().sum();
        let mut entropy_bits = 0.0f64;
        let mut top_idx = 0usize;
        let mut top_cnt = 0u64;
        let mut motif_rows = Vec::with_capacity(256);
        for (idx, &cnt) in self.motifs.iter().enumerate() {
            let frac = if motif_total == 0 {
                0.0
            } else {
                (cnt as f64) / (motif_total as f64)
            };
            if frac > 0.0 {
                entropy_bits -= frac * frac.log2();
            }
            if cnt > top_cnt {
                top_cnt = cnt;
                top_idx = idx;
            }
            motif_rows.push(EndMotifRow {
                motif: decode_4mer(idx),
                count: cnt as i64,
                fraction: frac,
            });
        }
        // Normalized Shannon entropy (MDS = H / log2(256) = H / 8.0) in [0, 1].
        let end_motif_entropy = if motif_total == 0 {
            0.0
        } else {
            entropy_bits / 8.0
        };
        let (top_end_motif, top_end_motif_fraction) = if motif_total == 0 {
            (String::new(), 0.0)
        } else {
            (
                decode_4mer(top_idx),
                (top_cnt as f64) / (motif_total as f64),
            )
        };

        let row = FragmentRow {
            sample: self.opts.sample,
            total_fragments: total_frags as i64,
            median_fragment_length: median,
            modal_fragment_length: mode_len,
            mean_fragment_length: mean,
            short_fragments: short_frags as i64,
            mononucleosome_fragments: mono_frags as i64,
            dinucleosome_fragments: dinuc_frags as i64,
            short_fraction,
            mononucleosome_fraction,
            dinucleosome_fraction,
            short_to_long_ratio,
            end_motif_count: motif_total as i64,
            end_motif_entropy,
            top_end_motif,
            top_end_motif_fraction,
        };

        Ok(FragmentResult {
            row,
            histogram: hist,
            motif_rows,
            end_motif_output: self.opts.end_motif_output,
        })
    }
}

fn parse_range(
    inv: &Invocation,
    min_key: &str,
    max_key: &str,
    def_min: i64,
    def_max: i64,
) -> Result<(i64, i64)> {
    let lo: i64 = inv.parse(min_key, def_min)?;
    let hi: i64 = inv.parse(max_key, def_max)?;
    if lo < 1 || hi < lo {
        return Err(Error::Usage(format!(
            "{min_key}={lo}, {max_key}={hi}: expected 1 <= min <= max"
        )));
    }
    Ok((lo, hi))
}

fn run(inv: &Invocation) -> Result<ToolOutput> {
    inv.run_collector(collector)
}

/// The options of the tool but the sample, parsed without the header; no
/// file is opened.
pub struct Options {
    include_duplicates: bool,
    short: (i64, i64),
    long: (i64, i64),
    dinuc: (i64, i64),
    end_motif_output: Option<PathBuf>,
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        Ok(Self {
            include_duplicates: inv.flag("INCLUDE_DUPLICATES", false)?,
            short: parse_range(
                inv,
                "SHORT_MIN",
                "SHORT_MAX",
                DEFAULT_SHORT_MIN,
                DEFAULT_SHORT_MAX,
            )?,
            long: parse_range(
                inv,
                "LONG_MIN",
                "LONG_MAX",
                DEFAULT_LONG_MIN,
                DEFAULT_LONG_MAX,
            )?,
            dinuc: parse_range(
                inv,
                "DINUC_MIN",
                "DINUC_MAX",
                DEFAULT_DINUC_MIN,
                DEFAULT_DINUC_MAX,
            )?,
            end_motif_output: inv.get("END_MOTIF_OUTPUT").map(PathBuf::from),
        })
    }
}

fn collector(inv: &Invocation, header: &sam::Header) -> Result<Box<dyn pass::Collector>> {
    let Options {
        include_duplicates,
        short: (short_min, short_max),
        long: (long_min, long_max),
        dinuc: (dinuc_min, dinuc_max),
        end_motif_output,
    } = Options::from_invocation(inv)?;
    if let Some(ref p) = end_motif_output {
        let mut inputs = Vec::new();
        if !inv.input.as_os_str().is_empty() {
            inputs.push(inv.input.clone());
        }
        check_writable([p.as_path()], &inputs)?;
    }
    let sample = sample_name(header, inv.get("SAMPLE_NAME"));
    let opts = FragmentOpts {
        sample,
        include_duplicates,
        short_min,
        short_max,
        long_min,
        long_max,
        dinuc_min,
        dinuc_max,
        end_motif_output,
    };
    let acc = FragmentAcc::new(opts, header);
    Ok(pass::boxed(acc, |res| {
        let hist = if res.histogram.is_empty() {
            None
        } else {
            Some(HistogramSection {
                key_label: "FRAGMENT_LENGTH",
                key_class: crate::metrics_file::KeyClass::Integer,
                series: vec![HistogramSeries {
                    label: "FR_COUNT".to_owned(),
                    histogram: res.histogram,
                }],
            })
        };
        let mut output = ToolOutput::file(MetricsOutput::from_rows(&[res.row], hist));
        if let Some(path) = res.end_motif_output {
            output
                .extra
                .push((path, MetricsOutput::from_rows(&res.motif_rows, None)));
        }
        Ok(output)
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decode_4mer_corners_and_order() {
        assert_eq!(decode_4mer(0), "AAAA");
        assert_eq!(decode_4mer(1), "AAAC");
        assert_eq!(decode_4mer(84), "CCCA");
        assert_eq!(decode_4mer(85), "CCCC");
        assert_eq!(decode_4mer(255), "TTTT");
    }
}
