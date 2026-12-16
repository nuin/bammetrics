//! `CollectContaminationMetrics` (docs/07 wave W43): maximum-likelihood DNA
//! sample contamination (`FREEMIX` alpha in `[0, 0.5]`) using the VerifyBamID
//! site-frequency mixture model (Jun et al. 2012) over common biallelic SNPs.
//! Reports `STATUS = INCOMPLETE` when fewer than `MIN_SITES` (default 5,000)
//! sites meet the depth threshold. Not a Picard tool.

use std::path::Path;

use noodles::sam;

use crate::error::{Error, Result};
use crate::metric::{MetricRow, MetricsOutput, ToolOutput, Value};
use crate::pass;
use crate::registry::{Invocation, Opt, Tool};
use crate::site_counts::{DEFAULT_SEQ_ERROR, SiteSketch, SketchAcc, log_sum_exp3};

/// Metrics class (`bammetrics.qc.ContaminationMetrics`).
pub const CLASS: &str = "bammetrics.qc.ContaminationMetrics";
/// Default minimum covered sites required for a complete contamination call (docs/07 W43).
pub const DEFAULT_MIN_SITES: i64 = 5_000;

pub const TOOL: Tool = Tool {
    name: "CollectContaminationMetrics",
    summary: "estimates DNA sample contamination (FREEMIX) via maximum likelihood over common \
              biallelic SNPs; reports INCOMPLETE under MIN_SITES (default 5,000; not a Picard tool).",
    options: &[
        Opt::path(
            &["SITES", "S"],
            "Optional TSV site list (CHROM POS REF ALT AF); defaults to embedded GRCh37/GRCh38.",
        ),
        Opt::text(
            &["BUILD"],
            "Reference build for embedded sites: GRCh37 or GRCh38 (auto-detected when omitted).",
        ),
        Opt::text(&["SAMPLE_NAME", "SM"], "Override sample name in output."),
        Opt::int(
            &["MIN_MAPPING_Q", "MQ"],
            "Minimum mapping quality (default 20).",
        ),
        Opt::int(&["MIN_BASE_Q", "BQ"], "Minimum base quality (default 20)."),
        Opt::int(
            &["MIN_DEPTH"],
            "Minimum REF+ALT depth for a site to enter the likelihood (default 5).",
        ),
        Opt::int(
            &["MIN_SITES"],
            "Minimum covered sites required for STATUS=OK; fewer yields INCOMPLETE (default 5000).",
        ),
        Opt::float(
            &["ERROR_RATE"],
            "Assumed base-call error rate for site likelihoods (default 0.005).",
        ),
        crate::registry::STOP_AFTER_OPTION,
    ],
    run,
    collector: Some(collector),
    status: None,
};

#[derive(Clone, Debug)]
pub struct ContaminationRow {
    pub sample: String,
    pub build: String,
    pub sites_total: i64,
    pub sites_covered: i64,
    pub min_sites: i64,
    pub mean_depth: f64,
    pub freemix: f64,
    pub freemix_se: f64,
    pub llk0: f64,
    pub llk1: f64,
    pub status: String,
}

impl MetricRow for ContaminationRow {
    const CLASS: &'static str = CLASS;
    const COLUMNS: &'static [&'static str] = &[
        "SAMPLE",
        "BUILD",
        "SITES_TOTAL",
        "SITES_COVERED",
        "MIN_SITES",
        "MEAN_DEPTH",
        "FREEMIX",
        "FREEMIX_SE",
        "LLK0",
        "LLK1",
        "STATUS",
    ];

    fn values(&self) -> Vec<Value> {
        vec![
            self.sample.clone().into(),
            self.build.clone().into(),
            self.sites_total.into(),
            self.sites_covered.into(),
            self.min_sites.into(),
            self.mean_depth.into(),
            self.freemix.into(),
            self.freemix_se.into(),
            self.llk0.into(),
            self.llk1.into(),
            self.status.clone().into(),
        ]
    }
}

/// Site observations packed for fast log-likelihood evaluation during optimization.
struct Obs {
    ref_c: f64,
    alt_c: f64,
    log_priors: [f64; 3],
    p_contam: f64,
}

fn total_llk(obs: &[Obs], alpha: f64, err: f64) -> f64 {
    let one_m_a = 1.0 - alpha;
    let p_true = [err, 0.5, 1.0 - err];
    let mut sum = 0.0;
    for o in obs {
        let mut terms = [0.0f64; 3];
        for g in 0..3 {
            let p_alt = (one_m_a * p_true[g] + alpha * o.p_contam).clamp(1e-12, 1.0 - 1e-12);
            terms[g] = o.log_priors[g] + o.alt_c * p_alt.ln() + o.ref_c * (1.0 - p_alt).ln();
        }
        sum += log_sum_exp3(terms);
    }
    sum
}

/// Estimates `FREEMIX` alpha in `[0.0, 0.5]`, its approximate Fisher standard
/// error, `LLK0`, and `LLK1` from a [`SiteSketch`].
pub fn estimate_freemix(sketch: &SiteSketch, min_depth: u32, err: f64) -> (f64, f64, f64, f64) {
    let e = err.clamp(1e-6, 0.25);
    let mut obs = Vec::new();
    for entry in &sketch.entries {
        if entry.counts.ref_alt_depth() < min_depth {
            continue;
        }
        let f = entry.site.af.clamp(1e-4, 1.0 - 1e-4);
        let p0 = (1.0 - f) * (1.0 - f);
        let p1 = 2.0 * f * (1.0 - f);
        let p2 = f * f;
        let p_contam = f * (1.0 - e) + (1.0 - f) * e;
        obs.push(Obs {
            ref_c: f64::from(entry.counts.ref_count),
            alt_c: f64::from(entry.counts.alt_count),
            log_priors: [p0.ln(), p1.ln(), p2.ln()],
            p_contam,
        });
    }
    if obs.is_empty() {
        return (0.0, 0.0, 0.0, 0.0);
    }

    let llk0 = total_llk(&obs, 0.0, e);

    // Coarse grid over [0.0, 0.5] at step 0.005 (101 points).
    let mut best_a = 0.0f64;
    let mut best_llk = llk0;
    for step in 1..=100 {
        let a = (step as f64) * 0.005;
        let llk = total_llk(&obs, a, e);
        if llk > best_llk {
            best_llk = llk;
            best_a = a;
        }
    }

    // Golden-section refinement on [max(0, best_a - 0.005), min(0.5, best_a + 0.005)].
    let mut lo = (best_a - 0.005).max(0.0);
    let mut hi = (best_a + 0.005).min(0.5);
    let inv_phi = (5.0_f64.sqrt() - 1.0) * 0.5;
    let mut c = hi - inv_phi * (hi - lo);
    let mut d = lo + inv_phi * (hi - lo);
    let mut fc = total_llk(&obs, c, e);
    let mut fd = total_llk(&obs, d, e);
    for _ in 0..40 {
        if fc > fd {
            hi = d;
            d = c;
            fd = fc;
            c = hi - inv_phi * (hi - lo);
            fc = total_llk(&obs, c, e);
        } else {
            lo = c;
            c = d;
            fc = fd;
            d = lo + inv_phi * (hi - lo);
            fd = total_llk(&obs, d, e);
        }
    }
    let alpha = 0.5 * (lo + hi);
    let llk_alpha = total_llk(&obs, alpha, e);
    let (alpha_hat, llk1) = if llk0 >= llk_alpha {
        (0.0, llk0)
    } else {
        (alpha, llk_alpha)
    };

    // Approximate standard error from finite-difference observed Fisher information.
    let h = 1e-4;
    let a_lo = (alpha_hat - h).max(0.0);
    let a_hi = (alpha_hat + h).min(0.5);
    let span = a_hi - a_lo;
    let se = if span > 1e-6 {
        let mid = 0.5 * (a_lo + a_hi);
        let d2 = (total_llk(&obs, a_hi, e) - 2.0 * total_llk(&obs, mid, e)
            + total_llk(&obs, a_lo, e))
            / ((0.5 * span) * (0.5 * span));
        if d2 < -1e-9 { (-1.0 / d2).sqrt() } else { 0.0 }
    } else {
        0.0
    };

    (alpha_hat, se, llk0, llk1)
}

fn parse_u8_opt(inv: &Invocation, key: &str, default: i64) -> Result<u8> {
    let v: i64 = inv.parse(key, default)?;
    u8::try_from(v).map_err(|_| Error::Usage(format!("{key}={v}: expected 0 to 255")))
}

fn run(inv: &Invocation) -> Result<ToolOutput> {
    inv.run_collector(collector)
}

fn collector(inv: &Invocation, header: &sam::Header) -> Result<Box<dyn pass::Collector>> {
    let sites_path = inv.get("SITES").map(Path::new);
    let build_opt = inv.get("BUILD");
    let sample_override = inv.get("SAMPLE_NAME");
    let min_mq = parse_u8_opt(inv, "MIN_MAPPING_Q", 20)?;
    let min_bq = parse_u8_opt(inv, "MIN_BASE_Q", 20)?;
    let min_depth_raw: i64 = inv.parse("MIN_DEPTH", 5)?;
    let min_depth = u32::try_from(min_depth_raw)
        .ok()
        .filter(|&d| d >= 1)
        .ok_or_else(|| Error::Usage(format!("MIN_DEPTH={min_depth_raw}: must be at least 1")))?;
    let min_sites: i64 = inv.parse("MIN_SITES", DEFAULT_MIN_SITES)?;
    if min_sites < 1 {
        return Err(Error::Usage(format!(
            "MIN_SITES={min_sites}: must be at least 1"
        )));
    }
    let error_rate: f64 = inv.parse("ERROR_RATE", DEFAULT_SEQ_ERROR)?;
    if !error_rate.is_finite() || !(1e-6..=0.25).contains(&error_rate) {
        return Err(Error::Usage(format!(
            "ERROR_RATE={error_rate}: expected 1e-6 to 0.25"
        )));
    }

    let acc = SketchAcc::new(
        header,
        sites_path,
        build_opt,
        sample_override,
        min_mq,
        min_bq,
        min_depth,
    )?;

    Ok(pass::boxed(acc, move |sketch| {
        let mut covered = 0u64;
        let mut depth_sum = 0u64;
        for e in &sketch.entries {
            let d = u64::from(e.counts.ref_alt_depth());
            if d >= u64::from(min_depth) {
                covered += 1;
                depth_sum += d;
            }
        }
        let mean_depth = if covered == 0 {
            0.0
        } else {
            (depth_sum as f64) / (covered as f64)
        };
        let (freemix, freemix_se, llk0, llk1) = estimate_freemix(&sketch, min_depth, error_rate);
        let status = if (covered as i64) < min_sites {
            "INCOMPLETE"
        } else {
            "OK"
        };

        let row = ContaminationRow {
            sample: sketch.sample,
            build: sketch.build,
            sites_total: sketch.entries.len() as i64,
            sites_covered: covered as i64,
            min_sites,
            mean_depth,
            freemix,
            freemix_se,
            llk0,
            llk1,
            status: status.to_owned(),
        };

        Ok(MetricsOutput::from_rows(&[row], None).into())
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::site_counts::{Counts, HardGt, Site, SketchEntry};

    #[test]
    fn recovers_planted_contamination_at_0_1_2_5_10_percent() {
        // Deterministic LCG generating 5,000 sites at 30x depth for planted alpha.
        let mut seed = 123456789u64;
        let mut next_f64 = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((seed >> 11) as f64) / ((1u64 << 53) as f64)
        };
        let n_sites = 5_000usize;
        let depth = 30u32;
        let seq_err = 0.005;
        let mut sites_meta = Vec::with_capacity(n_sites);
        for i in 0..n_sites {
            let af = 0.25 + 0.50 * next_f64();
            let u = next_f64();
            let g_true = if u < (1.0 - af) * (1.0 - af) {
                0
            } else if u < 1.0 - af * af {
                1
            } else {
                2
            };
            sites_meta.push((i, af, g_true));
        }

        for true_alpha in [0.0, 0.01, 0.02, 0.05, 0.10] {
            let mut entries = Vec::with_capacity(n_sites);
            for &(i, af, g_true) in &sites_meta {
                let p_true = match g_true {
                    0 => seq_err,
                    1 => 0.5,
                    _ => 1.0 - seq_err,
                };
                let p_contam = af * (1.0 - seq_err) + (1.0 - af) * seq_err;
                let p_alt = (1.0 - true_alpha) * p_true + true_alpha * p_contam;
                let mut alt_c = 0u32;
                for _ in 0..depth {
                    if next_f64() < p_alt {
                        alt_c += 1;
                    }
                }
                entries.push(SketchEntry {
                    site: Site {
                        chrom: "chr1".to_owned(),
                        pos: (i as i64 + 1) * 100,
                        ref_base: b'A',
                        alt_base: b'G',
                        af,
                    },
                    counts: Counts {
                        ref_count: depth - alt_c,
                        alt_count: alt_c,
                        other_count: 0,
                    },
                    gt: HardGt::HomRef,
                });
            }
            let sketch = SiteSketch {
                sample: "SIM".to_owned(),
                build: "GRCh38".to_owned(),
                entries,
            };
            let (est, _, _, _) = estimate_freemix(&sketch, 5, seq_err);
            assert!(
                (est - true_alpha).abs() <= 0.005,
                "true={true_alpha} est={est}"
            );
        }
    }
}
