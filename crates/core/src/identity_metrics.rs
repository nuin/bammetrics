//! `CollectIdentityMetrics` (docs/07 wave W43): single-pass sample SNP
//! identity fingerprint, portable `SiteCounts` sketch writer
//! (`bammetrics.sketch/1`), and optional pairwise identity LOD comparison.
//! Not a Picard tool.

use std::path::PathBuf;

use noodles::sam;

use crate::error::Result;
use crate::metric::{MetricRow, MetricsOutput, ToolOutput, Value};
use crate::pass;
use crate::registry::{Invocation, Opt, Tool, check_writable};
use crate::site_counts::{HardGt, SiteOptions, SiteSketch, compare_sketches};

/// Metrics class (`bammetrics.qc.IdentityMetrics`).
pub const CLASS: &str = "bammetrics.qc.IdentityMetrics";

pub const TOOL: Tool = Tool {
    name: "CollectIdentityMetrics",
    summary: "computes sample SNP identity counts over common autosomal sites, writes a portable \
              SiteCounts sketch for relatedness checks, and optionally compares against another \
              sketch (not a Picard tool).",
    options: &[
        Opt::path(
            &["SITES", "S"],
            "Optional TSV site list (CHROM POS REF ALT AF); defaults to embedded GRCh37/GRCh38.",
        ),
        Opt::text(
            &["BUILD"],
            "Reference build for embedded sites: GRCh37 or GRCh38 (auto-detected when omitted).",
        ),
        Opt::path(
            &["SKETCH_OUTPUT", "SKETCH"],
            "Optional path to write the portable SiteCounts sketch (bammetrics.sketch/1).",
        )
        .written(),
        Opt::path(
            &["COMPARE_SKETCH"],
            "Optional second SiteCounts sketch to compute pairwise IBS0/IBS2 and identity LOD.",
        ),
        Opt::text(
            &["SAMPLE_NAME", "SM"],
            "Override sample name in output and sketch.",
        ),
        Opt::int(
            &["MIN_MAPPING_Q", "MQ"],
            "Minimum mapping quality (default 20).",
        ),
        Opt::int(&["MIN_BASE_Q", "BQ"], "Minimum base quality (default 20)."),
        Opt::int(
            &["MIN_DEPTH"],
            "Minimum REF+ALT depth to call a site genotype (default 5).",
        ),
        crate::registry::STOP_AFTER_OPTION,
    ],
    run,
    collector: Some(collector),
    status: None,
};

#[derive(Clone, Debug)]
pub struct IdentityRow {
    pub sample: String,
    pub build: String,
    pub sites_total: i64,
    pub sites_covered: i64,
    pub mean_depth: f64,
    pub n_hom_ref: i64,
    pub n_het: i64,
    pub n_hom_alt: i64,
    pub het_rate: f64,
    pub compare_sample: String,
    pub shared_sites: i64,
    pub ibs0: i64,
    pub ibs2: i64,
    pub concordance_rate: f64,
    pub identity_lod: f64,
}

impl MetricRow for IdentityRow {
    const CLASS: &'static str = CLASS;
    const COLUMNS: &'static [&'static str] = &[
        "SAMPLE",
        "BUILD",
        "SITES_TOTAL",
        "SITES_COVERED",
        "MEAN_DEPTH",
        "N_HOM_REF",
        "N_HET",
        "N_HOM_ALT",
        "HET_RATE",
        "COMPARE_SAMPLE",
        "SHARED_SITES",
        "IBS0",
        "IBS2",
        "CONCORDANCE_RATE",
        "IDENTITY_LOD",
    ];

    fn values(&self) -> Vec<Value> {
        vec![
            self.sample.clone().into(),
            self.build.clone().into(),
            self.sites_total.into(),
            self.sites_covered.into(),
            self.mean_depth.into(),
            self.n_hom_ref.into(),
            self.n_het.into(),
            self.n_hom_alt.into(),
            self.het_rate.into(),
            self.compare_sample.clone().into(),
            self.shared_sites.into(),
            self.ibs0.into(),
            self.ibs2.into(),
            self.concordance_rate.into(),
            self.identity_lod.into(),
        ]
    }
}

fn run(inv: &Invocation) -> Result<ToolOutput> {
    inv.run_collector(collector)
}

/// The options, parsed without the header; no file is opened.
pub struct Options {
    sites: SiteOptions,
    sketch_out: Option<PathBuf>,
    compare_path: Option<PathBuf>,
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        Ok(Self {
            sites: SiteOptions::from_invocation(inv)?,
            sketch_out: inv.get("SKETCH_OUTPUT").map(PathBuf::from),
            compare_path: inv.get("COMPARE_SKETCH").map(PathBuf::from),
        })
    }
}

fn collector(inv: &Invocation, header: &sam::Header) -> Result<Box<dyn pass::Collector>> {
    let Options {
        sites,
        sketch_out,
        compare_path,
    } = Options::from_invocation(inv)?;
    let min_depth = sites.min_depth;

    if let Some(ref p) = sketch_out {
        let mut inputs = Vec::new();
        if !inv.input.as_os_str().is_empty() {
            inputs.push(inv.input.clone());
        }
        check_writable([p.as_path()], &inputs)?;
    }

    // Pre-read compare sketch before streaming so missing/bad file fails fast.
    let compare_sketch = match compare_path {
        Some(ref cp) => Some(SiteSketch::read(cp)?),
        None => None,
    };

    let acc = sites.accumulator(header)?;

    Ok(pass::boxed(acc, move |sketch| {
        if let Some(ref p) = sketch_out {
            sketch.write_atomic(p)?;
        }

        let mut covered = 0u64;
        let mut depth_sum = 0u64;
        let mut n_hom_ref = 0u64;
        let mut n_het = 0u64;
        let mut n_hom_alt = 0u64;
        for e in &sketch.entries {
            let d = u64::from(e.counts.ref_alt_depth());
            depth_sum += d;
            if e.gt != HardGt::NoCall {
                covered += 1;
                match e.gt {
                    HardGt::HomRef => n_hom_ref += 1,
                    HardGt::Het => n_het += 1,
                    HardGt::HomAlt => n_hom_alt += 1,
                    HardGt::NoCall => {}
                }
            }
        }
        let total = sketch.entries.len() as u64;
        let mean_depth = if total == 0 {
            0.0
        } else {
            (depth_sum as f64) / (total as f64)
        };
        let het_rate = if covered == 0 {
            0.0
        } else {
            (n_het as f64) / (covered as f64)
        };

        let (compare_sample, shared_sites, ibs0, ibs2, concordance_rate, identity_lod) =
            if let Some(other) = compare_sketch {
                let pw = compare_sketches(&sketch, &other, min_depth);
                (
                    other.sample,
                    pw.shared_sites as i64,
                    pw.ibs0 as i64,
                    pw.ibs2 as i64,
                    pw.concordance_rate(),
                    pw.lod_same_vs_unrelated,
                )
            } else {
                (String::new(), 0, 0, 0, 0.0, 0.0)
            };

        let row = IdentityRow {
            sample: sketch.sample,
            build: sketch.build,
            sites_total: total as i64,
            sites_covered: covered as i64,
            mean_depth,
            n_hom_ref: n_hom_ref as i64,
            n_het: n_het as i64,
            n_hom_alt: n_hom_alt as i64,
            het_rate,
            compare_sample,
            shared_sites,
            ibs0,
            ibs2,
            concordance_rate,
            identity_lod,
        };

        Ok(MetricsOutput::from_rows(&[row], None).into())
    }))
}
