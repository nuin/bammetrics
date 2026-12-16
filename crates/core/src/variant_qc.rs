//! `CollectVariantQcMetrics` (docs/07 wave W42): single-pass VCF/BCF quality
//! control whose site and per-sample counts match `bcftools stats` (`SN`,
//! `TSTV`, `IDD`, and `PSC`) exactly, plus per-sample `MEAN_GQ` and
//! `HET_HOMVAR_RATIO`. Not a Picard tool.

use std::collections::BTreeMap;
use std::path::Path;

use crate::error::{Error, Result};
use crate::histogram::Histogram;
use crate::metric::{
    HistogramSection, HistogramSeries, MetricRow, MetricsOutput, ToolOutput, Value,
};
use crate::metrics_file::KeyClass;
use crate::registry::{Invocation, Opt, Tool};
use crate::vcf::{Allele, Variant, VcfReader};

/// Metrics class (`bammetrics.qc.VariantQcMetrics`).
pub const CLASS: &str = "bammetrics.qc.VariantQcMetrics";
/// Histogram key label for the signed indel-length distribution.
pub const KEY_LABEL: &str = "INDEL_LENGTH";

pub const TOOL: Tool = Tool {
    name: "CollectVariantQcMetrics",
    summary: "single-pass VCF/BCF quality control matching bcftools stats counts (records, \
              SNPs, MNPs, indels, multiallelics, transitions/transversions, indel-length \
              distribution, and per-sample het/hom/missing/DP/GQ; not a Picard tool).",
    options: &[
        Opt::output(&["OUTPUT", "O"]),
        Opt::bool(
            &["PASS_ONLY"],
            "When true, count only records whose FILTER is PASS or '.' (default false).",
        ),
        Opt::text(
            &["SAMPLE"],
            "When set, emit per-sample counts for this sample only (in addition to ALL_SITES).",
        ),
        Opt::path(
            &["INTERVALS", "L"],
            "Optional BED or Picard interval list restricting counted sites.",
        ),
        crate::registry::STRINGENCY_NO_RECORDS,
        crate::registry::REFERENCE_NOT_DECODED,
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
    ],
    run,
    collector: None,
    status: None,
};

/// Simple 1-based closed interval table for BED and interval_list filtering.
#[derive(Clone, Debug, Default)]
pub(crate) struct RegionFilter {
    by_contig: BTreeMap<String, Vec<(i64, i64)>>,
}

impl RegionFilter {
    pub(crate) fn load(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path).map_err(|source| Error::Input {
            path: path.to_path_buf(),
            source,
        })?;
        let mut by_contig: BTreeMap<String, Vec<(i64, i64)>> = BTreeMap::new();
        let mut is_interval_list = false;
        for (line_no, raw) in text.lines().enumerate() {
            let line = raw.trim_end_matches('\r');
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            if line.starts_with('@') {
                is_interval_list = true;
                continue;
            }
            let fields: Vec<&str> = line.split('\t').collect();
            if fields.len() < 3 {
                return Err(Error::Intervals {
                    path: path.to_path_buf(),
                    message: format!(
                        "line {}: expected at least 3 tab-separated fields",
                        line_no + 1
                    ),
                });
            }
            let contig = fields[0].to_owned();
            let start: i64 = fields[1].parse().map_err(|_| Error::Intervals {
                path: path.to_path_buf(),
                message: format!("line {}: invalid start {:?}", line_no + 1, fields[1]),
            })?;
            let end: i64 = fields[2].parse().map_err(|_| Error::Intervals {
                path: path.to_path_buf(),
                message: format!("line {}: invalid end {:?}", line_no + 1, fields[2]),
            })?;
            let (s1, e1) = if is_interval_list {
                (start, end)
            } else {
                // BED is 0-based half-open -> 1-based inclusive.
                (start + 1, end)
            };
            if s1 <= e1 {
                by_contig.entry(contig).or_default().push((s1, e1));
            }
        }
        // Sort and merge overlapping/adjacent intervals per contig for O(log N) lookup.
        for ranges in by_contig.values_mut() {
            ranges.sort_unstable();
            let mut merged: Vec<(i64, i64)> = Vec::with_capacity(ranges.len());
            for (s, e) in ranges.drain(..) {
                if let Some(last) = merged.last_mut()
                    && s <= last.1 + 1
                {
                    if e > last.1 {
                        last.1 = e;
                    }
                    continue;
                }
                merged.push((s, e));
            }
            *ranges = merged;
        }
        Ok(Self { by_contig })
    }

    pub(crate) fn overlaps(&self, contig: &str, start: i64, end: i64) -> bool {
        let Some(ranges) = self.by_contig.get(contig) else {
            return false;
        };
        let idx = ranges.partition_point(|&(_, e)| e < start);
        idx < ranges.len() && ranges[idx].0 <= end
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum AltClass {
    Snp { transition: bool },
    Mnp,
    Indel { diff: i64 },
    Other,
}

fn is_transition(r: u8, a: u8) -> bool {
    matches!(
        (r, a),
        (b'A', b'G') | (b'G', b'A') | (b'C', b'T') | (b'T', b'C')
    )
}

/// Classifies one alternate allele against REF following `bcftools stats`
/// (`bcf_get_variant_type` in htslib).
fn classify_alt(ref_allele: &Allele, alt: &Allele) -> AltClass {
    if alt.symbolic || alt.bases == "*" {
        return AltClass::Other;
    }
    let rb = ref_allele.bases.as_bytes();
    let ab = alt.bases.as_bytes();
    if rb.len() != ab.len() {
        return AltClass::Indel {
            diff: ab.len() as i64 - rb.len() as i64,
        };
    }
    // Same length: count differing positions (excluding identical prefix/suffix).
    let mut diffs = 0usize;
    let mut last_r = 0u8;
    let mut last_a = 0u8;
    for (&r, &a) in rb.iter().zip(ab.iter()) {
        if r != a {
            diffs += 1;
            last_r = r;
            last_a = a;
        }
    }
    match diffs {
        0 => AltClass::Other,
        1 => AltClass::Snp {
            transition: is_transition(last_r, last_a),
        },
        _ => AltClass::Mnp,
    }
}

#[derive(Clone, Default)]
struct SampleAcc {
    name: String,
    n_ref_hom: u64,
    n_non_ref_hom: u64,
    n_hets: u64,
    n_transitions: u64,
    n_transversions: u64,
    n_indels: u64,
    n_insertions: u64,
    n_deletions: u64,
    n_missing: u64,
    dp_sum: u64,
    dp_count: u64,
    gq_sum: u64,
    gq_count: u64,
}

impl SampleAcc {
    fn new(name: String) -> Self {
        Self {
            name,
            ..Self::default()
        }
    }

    fn accept(&mut self, var: &Variant, alt_classes: &[AltClass], sample_idx: usize) {
        let Some(gt) = var.genotypes.get(sample_idx) else {
            self.n_missing += 1;
            return;
        };
        if gt.dp >= 0 {
            self.dp_sum += gt.dp as u64;
            self.dp_count += 1;
        }
        if gt.gq >= 0 {
            self.gq_sum += gt.gq as u64;
            self.gq_count += 1;
        }

        if gt.alleles.is_empty() || gt.alleles.iter().all(|a| a.is_none()) {
            self.n_missing += 1;
            return;
        }
        let called: Vec<usize> = gt.alleles.iter().filter_map(|&a| a).collect();
        if called.is_empty() {
            self.n_missing += 1;
            return;
        }
        if called.iter().all(|&a| a == 0) {
            self.n_ref_hom += 1;
            return;
        }

        // Check called non-ref alleles (mirroring bcftools stats PSC).
        let mut has_indel = false;
        let mut has_ins = false;
        let mut has_del = false;
        let mut all_snp_alts = true;
        let mut distinct_alts: Vec<usize> = Vec::new();
        for &a in &called {
            if a > 0 && !distinct_alts.contains(&a) {
                distinct_alts.push(a);
            }
        }
        for &a in &distinct_alts {
            if let Some(cls) = alt_classes.get(a - 1) {
                match *cls {
                    AltClass::Indel { diff } => {
                        has_indel = true;
                        if diff > 0 {
                            has_ins = true;
                        } else {
                            has_del = true;
                        }
                        all_snp_alts = false;
                    }
                    AltClass::Snp { transition } => {
                        if transition {
                            self.n_transitions += 1;
                        } else {
                            self.n_transversions += 1;
                        }
                    }
                    AltClass::Mnp | AltClass::Other => {
                        all_snp_alts = false;
                    }
                }
            } else {
                all_snp_alts = false;
            }
        }

        if has_indel {
            self.n_indels += 1;
            if has_ins {
                self.n_insertions += 1;
            }
            if has_del {
                self.n_deletions += 1;
            }
        } else if all_snp_alts && called.len() >= 2 {
            let first = called[0];
            if called.iter().all(|&a| a == first) {
                self.n_non_ref_hom += 1;
            } else {
                self.n_hets += 1;
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct VariantQcRow {
    pub sample: String,
    pub total_records: i64,
    pub no_alts: i64,
    pub snps: i64,
    pub mnps: i64,
    pub indels: i64,
    pub others: i64,
    pub multiallelic_sites: i64,
    pub multiallelic_snp_sites: i64,
    pub transitions: i64,
    pub transversions: i64,
    pub titv_ratio: f64,
    pub insertions: i64,
    pub deletions: i64,
    pub ins_del_ratio: f64,
    pub n_ref_hom: i64,
    pub n_non_ref_hom: i64,
    pub n_hets: i64,
    pub het_homvar_ratio: f64,
    pub n_missing: i64,
    pub mean_dp: f64,
    pub mean_gq: f64,
}

impl MetricRow for VariantQcRow {
    const CLASS: &'static str = CLASS;
    const COLUMNS: &'static [&'static str] = &[
        "SAMPLE",
        "TOTAL_RECORDS",
        "NO_ALTS",
        "SNPS",
        "MNPS",
        "INDELS",
        "OTHERS",
        "MULTIALLELIC_SITES",
        "MULTIALLELIC_SNP_SITES",
        "TRANSITIONS",
        "TRANSVERSIONS",
        "TITV_RATIO",
        "INSERTIONS",
        "DELETIONS",
        "INS_DEL_RATIO",
        "N_REF_HOM",
        "N_NON_REF_HOM",
        "N_HETS",
        "HET_HOMVAR_RATIO",
        "N_MISSING",
        "MEAN_DP",
        "MEAN_GQ",
    ];

    fn values(&self) -> Vec<Value> {
        vec![
            self.sample.clone().into(),
            self.total_records.into(),
            self.no_alts.into(),
            self.snps.into(),
            self.mnps.into(),
            self.indels.into(),
            self.others.into(),
            self.multiallelic_sites.into(),
            self.multiallelic_snp_sites.into(),
            self.transitions.into(),
            self.transversions.into(),
            self.titv_ratio.into(),
            self.insertions.into(),
            self.deletions.into(),
            self.ins_del_ratio.into(),
            self.n_ref_hom.into(),
            self.n_non_ref_hom.into(),
            self.n_hets.into(),
            self.het_homvar_ratio.into(),
            self.n_missing.into(),
            self.mean_dp.into(),
            self.mean_gq.into(),
        ]
    }
}

fn ratio(num: u64, den: u64) -> f64 {
    if den == 0 {
        0.0
    } else {
        (num as f64) / (den as f64)
    }
}

fn run(inv: &Invocation) -> Result<ToolOutput> {
    let input = Path::new(
        inv.get("INPUT")
            .ok_or_else(|| Error::Usage("INPUT is required".to_owned()))?,
    );
    let pass_only = inv.flag("PASS_ONLY", false)?;
    let filter_sample = inv.get("SAMPLE");
    let regions = match inv.get("INTERVALS") {
        Some(p) => Some(RegionFilter::load(Path::new(p))?),
        None => None,
    };

    let mut reader = VcfReader::open(input)?;
    let samples = reader.samples();
    let sample_indices: Vec<usize> = match filter_sample {
        Some(target) => {
            let idx = samples
                .iter()
                .position(|s| s == target)
                .ok_or_else(|| Error::Usage(format!("SAMPLE={target} not found in VCF header")))?;
            vec![idx]
        }
        None => (0..samples.len()).collect(),
    };
    let mut sample_accs: Vec<SampleAcc> = sample_indices
        .iter()
        .map(|&i| SampleAcc::new(samples[i].clone()))
        .collect();

    let mut total_records = 0u64;
    let mut no_alts = 0u64;
    let mut snps = 0u64;
    let mut mnps = 0u64;
    let mut indels = 0u64;
    let mut others = 0u64;
    let mut multiallelic_sites = 0u64;
    let mut multiallelic_snp_sites = 0u64;
    let mut transitions = 0u64;
    let mut transversions = 0u64;
    let mut insertions = 0u64;
    let mut deletions = 0u64;
    let mut indel_hist = Histogram::default();

    while let Some(var) = reader.next_variant()? {
        if pass_only && var.filtered {
            continue;
        }
        if let Some(ref rf) = regions
            && !rf.overlaps(&var.contig, var.start, var.end)
        {
            continue;
        }
        total_records += 1;
        let ref_allele = &var.alleles[0];
        let alts = &var.alleles[1..];
        if alts.is_empty() {
            no_alts += 1;
        }
        let alt_classes: Vec<AltClass> = alts.iter().map(|a| classify_alt(ref_allele, a)).collect();

        let mut has_snp = false;
        let mut has_mnp = false;
        let mut has_indel = false;
        let mut has_other = false;
        let mut all_snp = !alt_classes.is_empty();

        for cls in &alt_classes {
            match *cls {
                AltClass::Snp { transition } => {
                    has_snp = true;
                    if transition {
                        transitions += 1;
                    } else {
                        transversions += 1;
                    }
                }
                AltClass::Mnp => {
                    has_mnp = true;
                    all_snp = false;
                }
                AltClass::Indel { diff } => {
                    has_indel = true;
                    all_snp = false;
                    if diff > 0 {
                        insertions += 1;
                    } else {
                        deletions += 1;
                    }
                    indel_hist.increment(diff);
                }
                AltClass::Other => {
                    has_other = true;
                    all_snp = false;
                }
            }
        }
        if has_snp {
            snps += 1;
        }
        if has_mnp {
            mnps += 1;
        }
        if has_indel {
            indels += 1;
        }
        if has_other {
            others += 1;
        }
        if alts.len() > 1 {
            multiallelic_sites += 1;
            if all_snp {
                multiallelic_snp_sites += 1;
            }
        }

        for (slot, &s_idx) in sample_indices.iter().enumerate() {
            sample_accs[slot].accept(&var, &alt_classes, s_idx);
        }
    }

    let mut rows = Vec::with_capacity(1 + sample_accs.len());
    let total_dp_sum: u64 = sample_accs.iter().map(|s| s.dp_sum).sum();
    let total_dp_cnt: u64 = sample_accs.iter().map(|s| s.dp_count).sum();
    let total_gq_sum: u64 = sample_accs.iter().map(|s| s.gq_sum).sum();
    let total_gq_cnt: u64 = sample_accs.iter().map(|s| s.gq_count).sum();
    rows.push(VariantQcRow {
        sample: "ALL_SITES".to_owned(),
        total_records: total_records as i64,
        no_alts: no_alts as i64,
        snps: snps as i64,
        mnps: mnps as i64,
        indels: indels as i64,
        others: others as i64,
        multiallelic_sites: multiallelic_sites as i64,
        multiallelic_snp_sites: multiallelic_snp_sites as i64,
        transitions: transitions as i64,
        transversions: transversions as i64,
        titv_ratio: ratio(transitions, transversions),
        insertions: insertions as i64,
        deletions: deletions as i64,
        ins_del_ratio: ratio(insertions, deletions),
        n_ref_hom: sample_accs.iter().map(|s| s.n_ref_hom).sum::<u64>() as i64,
        n_non_ref_hom: sample_accs.iter().map(|s| s.n_non_ref_hom).sum::<u64>() as i64,
        n_hets: sample_accs.iter().map(|s| s.n_hets).sum::<u64>() as i64,
        het_homvar_ratio: ratio(
            sample_accs.iter().map(|s| s.n_hets).sum(),
            sample_accs.iter().map(|s| s.n_non_ref_hom).sum(),
        ),
        n_missing: sample_accs.iter().map(|s| s.n_missing).sum::<u64>() as i64,
        mean_dp: ratio(total_dp_sum, total_dp_cnt),
        mean_gq: ratio(total_gq_sum, total_gq_cnt),
    });

    for s in sample_accs {
        let s_snps = s.n_non_ref_hom + s.n_hets;
        rows.push(VariantQcRow {
            sample: s.name,
            total_records: total_records as i64,
            no_alts: no_alts as i64,
            snps: s_snps as i64,
            mnps: 0,
            indels: s.n_indels as i64,
            others: 0,
            multiallelic_sites: 0,
            multiallelic_snp_sites: 0,
            transitions: s.n_transitions as i64,
            transversions: s.n_transversions as i64,
            titv_ratio: ratio(s.n_transitions, s.n_transversions),
            insertions: s.n_insertions as i64,
            deletions: s.n_deletions as i64,
            ins_del_ratio: ratio(s.n_insertions, s.n_deletions),
            n_ref_hom: s.n_ref_hom as i64,
            n_non_ref_hom: s.n_non_ref_hom as i64,
            n_hets: s.n_hets as i64,
            het_homvar_ratio: ratio(s.n_hets, s.n_non_ref_hom),
            n_missing: s.n_missing as i64,
            mean_dp: ratio(s.dp_sum, s.dp_count),
            mean_gq: ratio(s.gq_sum, s.gq_count),
        });
    }

    let histogram = if indel_hist.is_empty() {
        None
    } else {
        Some(HistogramSection {
            key_label: KEY_LABEL,
            key_class: KeyClass::Integer,
            series: vec![HistogramSeries {
                label: "INDEL_COUNT".to_owned(),
                histogram: indel_hist,
            }],
        })
    };

    Ok(ToolOutput::file(MetricsOutput::from_rows(&rows, histogram)))
}
