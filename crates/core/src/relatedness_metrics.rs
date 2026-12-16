//! `CollectRelatednessMetrics` (docs/07 wave W44): pairwise KING-robust
//! relatedness and relationship inference over explicit `bammetrics.sketch/1`
//! `SiteCounts` sketch files. Never discovers directories or stores state.
//! Not a Picard tool.

use std::path::Path;

use crate::error::{Error, Result};
use crate::metric::{MetricRow, MetricsOutput, ToolOutput, Value};
use crate::registry::{Invocation, Opt, Tool};
use crate::site_counts::{SiteSketch, compare_sketches};

/// Metrics class (`bammetrics.qc.RelatednessMetrics`).
pub const CLASS: &str = "bammetrics.qc.RelatednessMetrics";

/// Default minimum REF+ALT site depth for pairwise genotype comparison.
pub const DEFAULT_MIN_DEPTH: i64 = 5;
/// Default minimum shared covered sites required for relationship inference.
pub const DEFAULT_MIN_SHARED_SITES: i64 = 50;

pub const TOOL: Tool = Tool {
    name: "CollectRelatednessMetrics",
    summary: "computes pairwise KING-robust relatedness, IBS0/IBS1/IBS2, concordance, and \
              identity LOD across explicitly listed SiteCounts sketch files (never discovers \
              directories or stores state; not a Picard tool).",
    options: &[
        Opt::path(
            &["INPUT", "I"],
            "Explicit SiteCounts sketch file (bammetrics.sketch/1); repeat for 2 or more samples.",
        )
        .required()
        .repeated(),
        Opt::output(&["OUTPUT", "O"]),
        Opt::int(
            &["MIN_DEPTH"],
            "Minimum REF+ALT depth per site in both sketches (default 5).",
        ),
        Opt::int(
            &["MIN_SHARED_SITES"],
            "Minimum shared covered sites to infer a relationship (default 50).",
        ),
        crate::registry::STRINGENCY_NO_RECORDS,
        crate::registry::REFERENCE_NOT_DECODED,
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
    ],
    run,
    collector: None,
    status: None,
};

#[derive(Clone, Debug)]
pub struct RelatednessRow {
    pub sample_a: String,
    pub sample_b: String,
    pub shared_sites: i64,
    pub ibs0: i64,
    pub ibs1: i64,
    pub ibs2: i64,
    pub ibs0_rate: f64,
    pub concordance_rate: f64,
    pub identity_lod: f64,
    pub relatedness: f64,
    pub inferred_relationship: String,
}

impl MetricRow for RelatednessRow {
    const CLASS: &'static str = CLASS;
    const COLUMNS: &'static [&'static str] = &[
        "SAMPLE_A",
        "SAMPLE_B",
        "SHARED_SITES",
        "IBS0",
        "IBS1",
        "IBS2",
        "IBS0_RATE",
        "CONCORDANCE_RATE",
        "IDENTITY_LOD",
        "RELATEDNESS",
        "INFERRED_RELATIONSHIP",
    ];

    fn values(&self) -> Vec<Value> {
        vec![
            self.sample_a.clone().into(),
            self.sample_b.clone().into(),
            self.shared_sites.into(),
            self.ibs0.into(),
            self.ibs1.into(),
            self.ibs2.into(),
            self.ibs0_rate.into(),
            self.concordance_rate.into(),
            self.identity_lod.into(),
            self.relatedness.into(),
            self.inferred_relationship.clone().into(),
        ]
    }
}

/// Classifies pairwise relatedness using KING-robust relatedness (`2 * kinship`)
/// and IBS0 rate (Manichaikul et al. 2010 / somalier thresholds).
pub fn infer_relationship(
    shared_sites: u64,
    min_shared_sites: u64,
    relatedness: f64,
    ibs0_rate: f64,
) -> &'static str {
    if shared_sites < min_shared_sites {
        return "INSUFFICIENT_SITES";
    }
    if relatedness >= 0.85 && ibs0_rate < 0.01 {
        "SELF_OR_MZ"
    } else if relatedness >= 0.35 && ibs0_rate < 0.01 {
        "PARENT_OFFSPRING"
    } else if relatedness >= 0.35 {
        "FULL_SIB"
    } else if relatedness >= 0.15 {
        "SECOND_DEGREE"
    } else {
        "UNRELATED"
    }
}

fn run(inv: &Invocation) -> Result<ToolOutput> {
    let inputs = inv.all("INPUT");
    if inputs.len() < 2 {
        return Err(Error::Usage(
            "CollectRelatednessMetrics requires at least 2 explicit INPUT sketch files".to_owned(),
        ));
    }
    let min_depth_raw: i64 = inv.parse("MIN_DEPTH", DEFAULT_MIN_DEPTH)?;
    let min_depth = u32::try_from(min_depth_raw)
        .ok()
        .filter(|&d| d >= 1)
        .ok_or_else(|| Error::Usage(format!("MIN_DEPTH={min_depth_raw}: must be at least 1")))?;
    let min_shared_raw: i64 = inv.parse("MIN_SHARED_SITES", DEFAULT_MIN_SHARED_SITES)?;
    let min_shared = u64::try_from(min_shared_raw)
        .ok()
        .filter(|&n| n >= 1)
        .ok_or_else(|| {
            Error::Usage(format!(
                "MIN_SHARED_SITES={min_shared_raw}: must be at least 1"
            ))
        })?;

    // Explicitly refuse directories so no implicit directory scanning can ever occur.
    let mut sketches = Vec::with_capacity(inputs.len());
    for raw in inputs {
        let p = Path::new(raw);
        if p.is_dir() {
            return Err(Error::Usage(format!(
                "INPUT={raw}: directories are not accepted; pass explicit sketch file paths"
            )));
        }
        sketches.push(SiteSketch::read(p)?);
    }

    let mut rows = Vec::with_capacity(sketches.len() * (sketches.len() - 1) / 2);
    for i in 0..sketches.len() {
        for j in (i + 1)..sketches.len() {
            let a = &sketches[i];
            let b = &sketches[j];
            let pw = compare_sketches(a, b, min_depth);
            let ibs0_rate = if pw.shared_sites == 0 {
                0.0
            } else {
                (pw.ibs0 as f64) / (pw.shared_sites as f64)
            };
            let rel_label =
                infer_relationship(pw.shared_sites, min_shared, pw.relatedness, ibs0_rate);
            rows.push(RelatednessRow {
                sample_a: a.sample.clone(),
                sample_b: b.sample.clone(),
                shared_sites: pw.shared_sites as i64,
                ibs0: pw.ibs0 as i64,
                ibs1: pw.ibs1 as i64,
                ibs2: pw.ibs2 as i64,
                ibs0_rate,
                concordance_rate: pw.concordance_rate(),
                identity_lod: pw.lod_same_vs_unrelated,
                relatedness: pw.relatedness,
                inferred_relationship: rel_label.to_owned(),
            });
        }
    }

    Ok(ToolOutput::file(MetricsOutput::from_rows(&rows, None)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::site_counts::{Counts, HardGt, Site, SketchEntry};

    fn make_sketch(sample: &str, gts: &[u8]) -> SiteSketch {
        let entries = gts
            .iter()
            .enumerate()
            .map(|(i, &g)| {
                let (ref_count, alt_count, gt) = match g {
                    0 => (30, 0, HardGt::HomRef),
                    1 => (15, 15, HardGt::Het),
                    _ => (0, 30, HardGt::HomAlt),
                };
                SketchEntry {
                    site: Site {
                        chrom: "chr1".to_owned(),
                        pos: (i as i64 + 1) * 100,
                        ref_base: b'A',
                        alt_base: b'G',
                        af: 0.5,
                    },
                    counts: Counts {
                        ref_count,
                        alt_count,
                        other_count: 0,
                    },
                    gt,
                }
            })
            .collect();
        SiteSketch {
            sample: sample.to_owned(),
            build: "GRCh38".to_owned(),
            entries,
        }
    }

    #[test]
    fn classifies_self_parent_offspring_sibling_and_unrelated() {
        let mut seed = 987654321u64;
        let mut next = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((seed >> 33) & 1) as u8
        };
        let n = 4_000;
        let mut father = Vec::with_capacity(n);
        let mut mother = Vec::with_capacity(n);
        let mut child1 = Vec::with_capacity(n);
        let mut child2 = Vec::with_capacity(n);
        for _ in 0..n {
            let f1 = next();
            let f2 = next();
            let m1 = next();
            let m2 = next();
            father.push(f1 + f2);
            mother.push(m1 + m2);
            let c1_f = if next() == 0 { f1 } else { f2 };
            let c1_m = if next() == 0 { m1 } else { m2 };
            let c2_f = if next() == 0 { f1 } else { f2 };
            let c2_m = if next() == 0 { m1 } else { m2 };
            child1.push(c1_f + c1_m);
            child2.push(c2_f + c2_m);
        }
        let s_f = make_sketch("FATHER", &father);
        let s_f2 = make_sketch("FATHER_REP", &father);
        let s_m = make_sketch("MOTHER", &mother);
        let s_c1 = make_sketch("CHILD1", &child1);
        let s_c2 = make_sketch("CHILD2", &child2);

        let self_pw = compare_sketches(&s_f, &s_f2, 5);
        assert!((self_pw.relatedness - 1.0).abs() <= 0.02);
        assert_eq!(
            infer_relationship(
                self_pw.shared_sites,
                50,
                self_pw.relatedness,
                self_pw.ibs0 as f64 / self_pw.shared_sites as f64
            ),
            "SELF_OR_MZ"
        );

        let po_pw = compare_sketches(&s_f, &s_c1, 5);
        assert!(
            (po_pw.relatedness - 0.5).abs() <= 0.05,
            "po={}",
            po_pw.relatedness
        );
        assert_eq!(po_pw.ibs0, 0);
        assert_eq!(
            infer_relationship(
                po_pw.shared_sites,
                50,
                po_pw.relatedness,
                po_pw.ibs0 as f64 / po_pw.shared_sites as f64
            ),
            "PARENT_OFFSPRING"
        );

        let sib_pw = compare_sketches(&s_c1, &s_c2, 5);
        assert!(
            (sib_pw.relatedness - 0.5).abs() <= 0.06,
            "sib={}",
            sib_pw.relatedness
        );
        assert!(sib_pw.ibs0 > 100);
        assert_eq!(
            infer_relationship(
                sib_pw.shared_sites,
                50,
                sib_pw.relatedness,
                sib_pw.ibs0 as f64 / sib_pw.shared_sites as f64
            ),
            "FULL_SIB"
        );

        let un_pw = compare_sketches(&s_f, &s_m, 5);
        assert!(un_pw.relatedness.abs() <= 0.06, "un={}", un_pw.relatedness);
        assert_eq!(
            infer_relationship(
                un_pw.shared_sites,
                50,
                un_pw.relatedness,
                un_pw.ibs0 as f64 / un_pw.shared_sites as f64
            ),
            "UNRELATED"
        );
    }
}
