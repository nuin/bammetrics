//! `CollectStratifiedConcordanceMetrics` (docs/07 waves W42 & W47): variant
//! benchmarking stratified by variant type and indel size bin with
//! Tan et al. (2015) parsimonious left-alignment and trimming against an
//! optional indexed reference FASTA, plus optional diploid haplotype
//! variant-path matching (`MATCH_MODE=HAPLOTYPE`). Not a Picard tool.

use std::collections::{BTreeMap, HashMap};
use std::path::Path;

use crate::error::{Error, Result};
use crate::indexed_fasta::{self, IndexedFasta, Opened};
use crate::metric::{MetricRow, MetricsOutput, ToolOutput, Value};
use crate::registry::{Invocation, Opt, Tool};
use crate::variant_qc::RegionFilter;
use crate::vcf::{Allele, Variant, VcfReader};

/// Metrics class (`bammetrics.qc.StratifiedConcordanceMetrics`).
pub const CLASS: &str = "bammetrics.qc.StratifiedConcordanceMetrics";

pub const TOOL: Tool = Tool {
    name: "CollectStratifiedConcordanceMetrics",
    summary: "benchmarks a call VCF against a truth VCF stratified by variant type and indel \
              size bin after parsimonious left-alignment and trimming (not a Picard tool).",
    options: &[
        Opt::path(&["TRUTH_VCF", "TV"], "Truth VCF/VCF.GZ/BCF file.").required(),
        Opt::path(&["CALL_VCF", "CV"], "Query/call VCF/VCF.GZ/BCF file.").required(),
        Opt::output(&["OUTPUT", "O"]),
        Opt::text(
            &["TRUTH_SAMPLE", "TS"],
            "Sample name in TRUTH_VCF (defaults to the single sample if unambiguous).",
        ),
        Opt::text(
            &["CALL_SAMPLE", "CS"],
            "Sample name in CALL_VCF (defaults to the single sample if unambiguous).",
        ),
        Opt::path(
            &["REFERENCE_SEQUENCE", "R"],
            "Indexed reference FASTA (.fai) used for exact parsimonious indel left-alignment.",
        ),
        Opt::path(
            &["CONFIDENT_REGIONS", "INTERVALS", "L"],
            "Optional BED or Picard interval list restricting evaluation to confident regions.",
        ),
        Opt::bool(
            &["PASS_ONLY"],
            "Evaluate only records whose FILTER is PASS or '.' (default true).",
        ),
        Opt::bool(
            &["MATCH_GENOTYPE"],
            "Require matching zygosity (HET vs HOM_ALT) for TP calls (default true).",
        ),
        Opt::text(
            &["MATCH_MODE"],
            "Variant matching mode: EXACT (default) or HAPLOTYPE (diploid variant-path matching; requires -R).",
        ),
        Opt::int(
            &["HAPLOTYPE_WINDOW"],
            "Max distance (bp) to cluster nearby unmatched variants in HAPLOTYPE mode (default 50).",
        ),
        crate::registry::STRINGENCY_NO_RECORDS,
        Opt::rejected(&["INPUT", "I"]),
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
    ],
    run,
    collector: None,
    status: None,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Zygosity {
    Het,
    HomAlt,
    Present,
}

#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) struct NormKey {
    pub contig: String,
    pub pos: i64,
    pub ref_bases: Vec<u8>,
    pub alt_bases: Vec<u8>,
}

#[derive(Clone, Debug)]
pub(crate) struct NormVariant {
    pub key: NormKey,
    pub zygosity: Zygosity,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum VarKind {
    Snp,
    Indel,
    All,
}

impl VarKind {
    fn as_str(self) -> &'static str {
        match self {
            VarKind::Snp => "SNP",
            VarKind::Indel => "INDEL",
            VarKind::All => "ALL",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum SizeBin {
    Snp1bp,
    Ins1to5,
    Ins6to15,
    Ins16to50,
    Ins51Plus,
    Del1to5,
    Del6to15,
    Del16to50,
    Del51Plus,
    All,
}

impl SizeBin {
    fn as_str(self) -> &'static str {
        match self {
            SizeBin::Snp1bp => "1bp",
            SizeBin::Ins1to5 => "INS_1_5",
            SizeBin::Ins6to15 => "INS_6_15",
            SizeBin::Ins16to50 => "INS_16_50",
            SizeBin::Ins51Plus => "INS_51_PLUS",
            SizeBin::Del1to5 => "DEL_1_5",
            SizeBin::Del6to15 => "DEL_6_15",
            SizeBin::Del16to50 => "DEL_16_50",
            SizeBin::Del51Plus => "DEL_51_PLUS",
            SizeBin::All => "ALL",
        }
    }
}

fn classify_norm(key: &NormKey) -> (VarKind, SizeBin, Option<bool>) {
    let rl = key.ref_bases.len();
    let al = key.alt_bases.len();
    if rl == 1 && al == 1 {
        let r = key.ref_bases[0];
        let a = key.alt_bases[0];
        let ts = matches!(
            (r, a),
            (b'A', b'G') | (b'G', b'A') | (b'C', b'T') | (b'T', b'C')
        );
        (VarKind::Snp, SizeBin::Snp1bp, Some(ts))
    } else if rl == al {
        // MNP grouped with INDEL/ALL under complex length bin (size = rl).
        let bin = match rl {
            1..=5 => SizeBin::Ins1to5,
            6..=15 => SizeBin::Ins6to15,
            16..=50 => SizeBin::Ins16to50,
            _ => SizeBin::Ins51Plus,
        };
        (VarKind::Indel, bin, None)
    } else if al > rl {
        let diff = al - rl;
        let bin = match diff {
            1..=5 => SizeBin::Ins1to5,
            6..=15 => SizeBin::Ins6to15,
            16..=50 => SizeBin::Ins16to50,
            _ => SizeBin::Ins51Plus,
        };
        (VarKind::Indel, bin, None)
    } else {
        let diff = rl - al;
        let bin = match diff {
            1..=5 => SizeBin::Del1to5,
            6..=15 => SizeBin::Del6to15,
            16..=50 => SizeBin::Del16to50,
            _ => SizeBin::Del51Plus,
        };
        (VarKind::Indel, bin, None)
    }
}

/// Tan et al. (2015) parsimonious left-alignment and trimming of a single
/// `(pos, ref, alt)` allele against an optional indexed reference FASTA.
pub(crate) fn normalize_allele(
    contig: &str,
    mut pos: i64,
    ref_in: &[u8],
    alt_in: &[u8],
    fasta: Option<&mut IndexedFasta>,
) -> Result<NormKey> {
    let mut r = ref_in.to_ascii_uppercase();
    let mut a = alt_in.to_ascii_uppercase();

    // 1. Right-trim common suffix while keeping at least 1 base in each allele.
    while r.len() > 1 && a.len() > 1 && r.last() == a.last() {
        r.pop();
        a.pop();
    }

    // 2. If reference FASTA is available and alleles differ in length (indel),
    //    shift left while the last bases match or while one allele becomes empty.
    if r.len() != a.len()
        && let Some(fa) = fasta
        && let Some(contig_idx) = fa.find(contig)
    {
        // Step 1 of Tan et al.: while alleles end in the same base (or one is empty after trim),
        // pop last base and if either becomes empty, prepend ref[pos - 1] and decrement pos.
        loop {
            let mut changed = false;
            if r.last() == a.last() && !r.is_empty() && !a.is_empty() {
                if r.len() > 1 && a.len() > 1 {
                    r.pop();
                    a.pop();
                    changed = true;
                } else if pos > 1 {
                    // Pop last base -> one allele becomes empty, so prepend previous reference base.
                    let mut prev = 0u8;
                    fa.subsequence(contig_idx, pos - 1, pos - 1, false, |chunk| {
                        if let Some(&b) = chunk.first() {
                            prev = b.to_ascii_uppercase();
                        }
                    })?;
                    if prev != 0 {
                        r.pop();
                        a.pop();
                        r.insert(0, prev);
                        a.insert(0, prev);
                        pos -= 1;
                        changed = true;
                    }
                }
            }
            if !changed {
                break;
            }
        }
    }

    // 3. Left-trim common prefix while keeping at least 1 base in both alleles.
    let mut lead = 0usize;
    while r.len() - lead > 1 && a.len() - lead > 1 && r[lead] == a[lead] {
        lead += 1;
    }
    if lead > 0 {
        r.drain(..lead);
        a.drain(..lead);
        pos += lead as i64;
    }

    Ok(NormKey {
        contig: contig.to_owned(),
        pos,
        ref_bases: r,
        alt_bases: a,
    })
}

fn resolve_sample_index(
    samples: &[String],
    requested: Option<&str>,
    label: &str,
) -> Result<Option<usize>> {
    if samples.is_empty() {
        if let Some(name) = requested {
            return Err(Error::Usage(format!(
                "{label}={name}: VCF has no sample columns"
            )));
        }
        return Ok(None);
    }
    match requested {
        Some(name) => samples
            .iter()
            .position(|s| s == name)
            .map(Some)
            .ok_or_else(|| Error::Usage(format!("{label}={name} not found in VCF"))),
        None if samples.len() == 1 => Ok(Some(0)),
        None => Ok(Some(0)),
    }
}

fn read_normalized_variants(
    path: &Path,
    sample_opt: Option<&str>,
    sample_label: &str,
    pass_only: bool,
    regions: Option<&RegionFilter>,
    mut fasta: Option<&mut IndexedFasta>,
) -> Result<Vec<NormVariant>> {
    let mut reader = VcfReader::open(path)?;
    let samples = reader.samples();
    let sample_idx = resolve_sample_index(&samples, sample_opt, sample_label)?;
    let mut out = Vec::new();
    while let Some(var) = reader.next_variant()? {
        if pass_only && var.filtered {
            continue;
        }
        if let Some(rf) = regions
            && !rf.overlaps(&var.contig, var.start, var.end)
        {
            continue;
        }
        extract_record_alleles(&var, sample_idx, fasta.as_deref_mut(), &mut out)?;
    }
    Ok(out)
}

fn extract_record_alleles(
    var: &Variant,
    sample_idx: Option<usize>,
    mut fasta: Option<&mut IndexedFasta>,
    out: &mut Vec<NormVariant>,
) -> Result<()> {
    let ref_allele = &var.alleles[0];
    let alts = &var.alleles[1..];
    if alts.is_empty() {
        return Ok(());
    }
    if let Some(idx) = sample_idx {
        let Some(gt) = var.genotypes.get(idx) else {
            return Ok(());
        };
        if gt.filtered {
            return Ok(());
        }
        let called: Vec<usize> = gt.alleles.iter().filter_map(|&a| a).collect();
        if called.is_empty() || called.iter().all(|&a| a == 0) {
            return Ok(());
        }
        let mut counts: HashMap<usize, usize> = HashMap::new();
        for &a in &called {
            if a > 0 {
                *counts.entry(a).or_insert(0) += 1;
            }
        }
        let ploidy = called.len();
        let mut alt_ids: Vec<usize> = counts.keys().copied().collect();
        alt_ids.sort_unstable();
        for alt_id in alt_ids {
            let Some(alt) = alts.get(alt_id - 1) else {
                continue;
            };
            if skip_allele(alt) {
                continue;
            }
            let zyg = if ploidy >= 2 && counts[&alt_id] == ploidy {
                Zygosity::HomAlt
            } else {
                Zygosity::Het
            };
            let key = normalize_allele(
                &var.contig,
                var.start,
                ref_allele.bases.as_bytes(),
                alt.bases.as_bytes(),
                fasta.as_deref_mut(),
            )?;
            if key.ref_bases != key.alt_bases {
                out.push(NormVariant { key, zygosity: zyg });
            }
        }
    } else {
        // Sites-only VCF: every ALT allele is treated as present.
        for alt in alts {
            if skip_allele(alt) {
                continue;
            }
            let key = normalize_allele(
                &var.contig,
                var.start,
                ref_allele.bases.as_bytes(),
                alt.bases.as_bytes(),
                fasta.as_deref_mut(),
            )?;
            if key.ref_bases != key.alt_bases {
                out.push(NormVariant {
                    key,
                    zygosity: Zygosity::Present,
                });
            }
        }
    }
    Ok(())
}

fn skip_allele(alt: &Allele) -> bool {
    alt.symbolic || alt.bases == "*"
}

#[derive(Clone, Default)]
struct BinStats {
    tp: u64,
    call_tp: u64,
    fn_count: u64,
    fp: u64,
    gt_matched: u64,
    gt_total: u64,
    ts_tp: u64,
    tv_tp: u64,
    ts_fp: u64,
    tv_fp: u64,
    het_tp: u64,
    hom_tp: u64,
}

impl BinStats {
    fn record_truth_tp(&mut self, gt_ok: bool, snp_ts: Option<bool>, zyg: Zygosity) {
        self.tp += 1;
        self.gt_total += 1;
        if gt_ok {
            self.gt_matched += 1;
        }
        if let Some(ts) = snp_ts {
            if ts {
                self.ts_tp += 1;
            } else {
                self.tv_tp += 1;
            }
        }
        match zyg {
            Zygosity::Het => self.het_tp += 1,
            Zygosity::HomAlt => self.hom_tp += 1,
            Zygosity::Present => {}
        }
    }

    fn record_call_tp(&mut self) {
        self.call_tp += 1;
    }

    fn record_fn(&mut self) {
        self.fn_count += 1;
    }

    fn record_fp(&mut self, snp_ts: Option<bool>) {
        self.fp += 1;
        if let Some(ts) = snp_ts {
            if ts {
                self.ts_fp += 1;
            } else {
                self.tv_fp += 1;
            }
        }
    }

    fn to_row(&self, kind: VarKind, bin: SizeBin, subset: &str) -> StratifiedConcordanceRow {
        let truth_total = self.tp + self.fn_count;
        let query_total = self.call_tp + self.fp;
        let precision = if query_total == 0 {
            0.0
        } else {
            (self.call_tp as f64) / (query_total as f64)
        };
        let recall = if truth_total == 0 {
            0.0
        } else {
            (self.tp as f64) / (truth_total as f64)
        };
        let f1 = if precision + recall == 0.0 {
            0.0
        } else {
            2.0 * precision * recall / (precision + recall)
        };
        let gt_conc = if self.gt_total == 0 {
            0.0
        } else {
            (self.gt_matched as f64) / (self.gt_total as f64)
        };
        let titv_tp = if self.tv_tp == 0 {
            0.0
        } else {
            (self.ts_tp as f64) / (self.tv_tp as f64)
        };
        let titv_fp = if self.tv_fp == 0 {
            0.0
        } else {
            (self.ts_fp as f64) / (self.tv_fp as f64)
        };
        let het_hom_tp = if self.hom_tp == 0 {
            0.0
        } else {
            (self.het_tp as f64) / (self.hom_tp as f64)
        };
        StratifiedConcordanceRow {
            variant_type: kind.as_str().to_owned(),
            size_bin: bin.as_str().to_owned(),
            subset: subset.to_owned(),
            truth_total: truth_total as i64,
            truth_tp: self.tp as i64,
            truth_fn: self.fn_count as i64,
            query_total: query_total as i64,
            query_fp: self.fp as i64,
            precision,
            recall,
            f1_score: f1,
            genotype_concordance: gt_conc,
            titv_tp,
            titv_fp,
            het_hom_tp,
        }
    }
}

#[derive(Clone, Debug)]
pub struct StratifiedConcordanceRow {
    pub variant_type: String,
    pub size_bin: String,
    pub subset: String,
    pub truth_total: i64,
    pub truth_tp: i64,
    pub truth_fn: i64,
    pub query_total: i64,
    pub query_fp: i64,
    pub precision: f64,
    pub recall: f64,
    pub f1_score: f64,
    pub genotype_concordance: f64,
    pub titv_tp: f64,
    pub titv_fp: f64,
    pub het_hom_tp: f64,
}

impl MetricRow for StratifiedConcordanceRow {
    const CLASS: &'static str = CLASS;
    const COLUMNS: &'static [&'static str] = &[
        "TYPE",
        "SIZE_BIN",
        "SUBSET",
        "TRUTH_TOTAL",
        "TRUTH_TP",
        "TRUTH_FN",
        "QUERY_TOTAL",
        "QUERY_FP",
        "PRECISION",
        "RECALL",
        "F1_SCORE",
        "GENOTYPE_CONCORDANCE",
        "TITV_TP",
        "TITV_FP",
        "HET_HOM_TP",
    ];

    fn values(&self) -> Vec<Value> {
        vec![
            self.variant_type.clone().into(),
            self.size_bin.clone().into(),
            self.subset.clone().into(),
            self.truth_total.into(),
            self.truth_tp.into(),
            self.truth_fn.into(),
            self.query_total.into(),
            self.query_fp.into(),
            self.precision.into(),
            self.recall.into(),
            self.f1_score.into(),
            self.genotype_concordance.into(),
            self.titv_tp.into(),
            self.titv_fp.into(),
            self.het_hom_tp.into(),
        ]
    }
}

fn open_optional_fasta(path: Option<&str>) -> Result<Option<IndexedFasta>> {
    let Some(p) = path else {
        return Ok(None);
    };
    let path_ref = Path::new(p);
    match indexed_fasta::open(path_ref)? {
        Opened::Indexed(fa) => Ok(Some(fa)),
        Opened::Unindexed { .. } => Err(Error::Reference {
            path: path_ref.to_path_buf(),
            message: "indexed FASTA (.fai) is required for indel left-alignment".to_owned(),
        }),
    }
}

fn run(inv: &Invocation) -> Result<ToolOutput> {
    let truth_path = Path::new(
        inv.get("TRUTH_VCF")
            .ok_or_else(|| Error::Usage("TRUTH_VCF is required".to_owned()))?,
    );
    let call_path = Path::new(
        inv.get("CALL_VCF")
            .ok_or_else(|| Error::Usage("CALL_VCF is required".to_owned()))?,
    );
    let truth_sample = inv.get("TRUTH_SAMPLE");
    let call_sample = inv.get("CALL_SAMPLE");
    let pass_only = inv.flag("PASS_ONLY", true)?;
    let match_gt = inv.flag("MATCH_GENOTYPE", true)?;
    let match_mode = inv
        .get("MATCH_MODE")
        .unwrap_or("EXACT")
        .to_ascii_uppercase();
    let haplotype_mode = match match_mode.as_str() {
        "EXACT" => false,
        "HAPLOTYPE" => true,
        other => {
            return Err(Error::Usage(format!(
                "MATCH_MODE={other}: expected EXACT or HAPLOTYPE"
            )));
        }
    };
    let hap_window: i64 = inv.parse("HAPLOTYPE_WINDOW", 50)?;
    if !(0..=1_000).contains(&hap_window) {
        return Err(Error::Usage(format!(
            "HAPLOTYPE_WINDOW={hap_window}: expected 0 to 1000"
        )));
    }
    let regions = match inv.get("CONFIDENT_REGIONS") {
        Some(p) => Some(RegionFilter::load(Path::new(p))?),
        None => None,
    };
    let subset_label = if regions.is_some() {
        "CONFIDENT"
    } else {
        "ALL"
    };

    let mut fasta = open_optional_fasta(inv.get("REFERENCE_SEQUENCE"))?;
    if haplotype_mode && fasta.is_none() {
        return Err(Error::Usage(
            "MATCH_MODE=HAPLOTYPE requires REFERENCE_SEQUENCE (-R) with .fai".to_owned(),
        ));
    }
    let truth_vars = read_normalized_variants(
        truth_path,
        truth_sample,
        "TRUTH_SAMPLE",
        pass_only,
        regions.as_ref(),
        fasta.as_mut(),
    )?;
    let call_vars = read_normalized_variants(
        call_path,
        call_sample,
        "CALL_SAMPLE",
        pass_only,
        regions.as_ref(),
        fasta.as_mut(),
    )?;

    // Build lookup map of truth variants by normalized key.
    let mut truth_map: HashMap<NormKey, Zygosity> = HashMap::with_capacity(truth_vars.len());
    for tv in truth_vars {
        truth_map.entry(tv.key).or_insert(tv.zygosity);
    }
    let mut call_map: HashMap<NormKey, Zygosity> = HashMap::with_capacity(call_vars.len());
    for cv in call_vars {
        call_map.entry(cv.key).or_insert(cv.zygosity);
    }

    let mut bins: BTreeMap<(VarKind, SizeBin), BinStats> = BTreeMap::new();
    let record_truth_tp = |bins: &mut BTreeMap<(VarKind, SizeBin), BinStats>,
                           kind: VarKind,
                           bin: SizeBin,
                           gt_ok: bool,
                           ts: Option<bool>,
                           zyg: Zygosity| {
        bins.entry((kind, bin))
            .or_default()
            .record_truth_tp(gt_ok, ts, zyg);
        bins.entry((kind, SizeBin::All))
            .or_default()
            .record_truth_tp(gt_ok, ts, zyg);
        bins.entry((VarKind::All, SizeBin::All))
            .or_default()
            .record_truth_tp(gt_ok, ts, zyg);
    };
    let record_call_tp =
        |bins: &mut BTreeMap<(VarKind, SizeBin), BinStats>, kind: VarKind, bin: SizeBin| {
            bins.entry((kind, bin)).or_default().record_call_tp();
            bins.entry((kind, SizeBin::All))
                .or_default()
                .record_call_tp();
            bins.entry((VarKind::All, SizeBin::All))
                .or_default()
                .record_call_tp();
        };
    let record_fn =
        |bins: &mut BTreeMap<(VarKind, SizeBin), BinStats>, kind: VarKind, bin: SizeBin| {
            bins.entry((kind, bin)).or_default().record_fn();
            bins.entry((kind, SizeBin::All)).or_default().record_fn();
            bins.entry((VarKind::All, SizeBin::All))
                .or_default()
                .record_fn();
        };
    let record_fp = |bins: &mut BTreeMap<(VarKind, SizeBin), BinStats>,
                     kind: VarKind,
                     bin: SizeBin,
                     ts: Option<bool>| {
        bins.entry((kind, bin)).or_default().record_fp(ts);
        bins.entry((kind, SizeBin::All)).or_default().record_fp(ts);
        bins.entry((VarKind::All, SizeBin::All))
            .or_default()
            .record_fp(ts);
    };

    let mut unmatched_truth: Vec<(NormKey, Zygosity)> = Vec::new();
    let mut unmatched_calls: Vec<(NormKey, Zygosity)> = Vec::new();
    let mut exact_matched_keys: std::collections::HashSet<NormKey> =
        std::collections::HashSet::new();

    for (key, &t_zyg) in &truth_map {
        let (kind, bin, ts) = classify_norm(key);
        match call_map.get(key) {
            Some(&c_zyg) => {
                let gt_ok =
                    t_zyg == c_zyg || t_zyg == Zygosity::Present || c_zyg == Zygosity::Present;
                if !match_gt || gt_ok {
                    record_truth_tp(&mut bins, kind, bin, gt_ok, ts, c_zyg);
                    record_call_tp(&mut bins, kind, bin);
                    exact_matched_keys.insert(key.clone());
                } else {
                    unmatched_truth.push((key.clone(), t_zyg));
                    unmatched_calls.push((key.clone(), c_zyg));
                }
            }
            None => unmatched_truth.push((key.clone(), t_zyg)),
        }
    }
    for (key, &c_zyg) in &call_map {
        if !truth_map.contains_key(key) && !exact_matched_keys.contains(key) {
            unmatched_calls.push((key.clone(), c_zyg));
        }
    }

    let (hap_truth_set, hap_call_set) = if haplotype_mode
        && let Some(ref mut fa) = fasta
        && !unmatched_truth.is_empty()
        && !unmatched_calls.is_empty()
    {
        let (mt, mc) = crate::haplotype_match::match_unmatched(
            &unmatched_truth,
            &unmatched_calls,
            match_gt,
            hap_window,
            fa,
        )?;
        let ts: std::collections::HashSet<usize> = mt.into_iter().collect();
        let cs: std::collections::HashSet<usize> = mc.into_iter().collect();
        (ts, cs)
    } else {
        (
            std::collections::HashSet::new(),
            std::collections::HashSet::new(),
        )
    };

    for (idx, (key, t_zyg)) in unmatched_truth.iter().enumerate() {
        let (kind, bin, ts) = classify_norm(key);
        if hap_truth_set.contains(&idx) {
            record_truth_tp(&mut bins, kind, bin, match_gt, ts, *t_zyg);
        } else {
            record_fn(&mut bins, kind, bin);
        }
    }
    for (idx, (key, _)) in unmatched_calls.iter().enumerate() {
        let (kind, bin, ts) = classify_norm(key);
        if hap_call_set.contains(&idx) {
            record_call_tp(&mut bins, kind, bin);
        } else {
            record_fp(&mut bins, kind, bin, ts);
        }
    }

    // Emit rows in deterministic order: SNP (1bp, ALL), INDEL (size bins present, ALL), ALL (ALL).
    let order = [
        (VarKind::Snp, SizeBin::Snp1bp),
        (VarKind::Snp, SizeBin::All),
        (VarKind::Indel, SizeBin::Ins1to5),
        (VarKind::Indel, SizeBin::Ins6to15),
        (VarKind::Indel, SizeBin::Ins16to50),
        (VarKind::Indel, SizeBin::Ins51Plus),
        (VarKind::Indel, SizeBin::Del1to5),
        (VarKind::Indel, SizeBin::Del6to15),
        (VarKind::Indel, SizeBin::Del16to50),
        (VarKind::Indel, SizeBin::Del51Plus),
        (VarKind::Indel, SizeBin::All),
        (VarKind::All, SizeBin::All),
    ];
    let mut rows = Vec::new();
    for (kind, bin) in order {
        if let Some(stats) = bins.get(&(kind, bin)) {
            rows.push(stats.to_row(kind, bin, subset_label));
        } else if matches!(
            (kind, bin),
            (VarKind::Snp, SizeBin::All)
                | (VarKind::Indel, SizeBin::All)
                | (VarKind::All, SizeBin::All)
        ) {
            rows.push(BinStats::default().to_row(kind, bin, subset_label));
        }
    }

    Ok(ToolOutput::file(MetricsOutput::from_rows(&rows, None)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tan_2015_left_aligns_homopolymer_deletion() {
        let dir =
            std::env::temp_dir().join(format!("bammetrics_w42_norm_test_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("ref.fa");
        // 1-based positions: 1=C, 2..=7=AAAAAA, 8=G
        std::fs::write(&fa, ">chr1\nCAAAAAAG\n").unwrap();
        std::fs::write(dir.join("ref.fa.fai"), "chr1\t8\t6\t8\t9\n").unwrap();

        let mut indexed = open_optional_fasta(Some(fa.to_str().unwrap()))
            .unwrap()
            .unwrap();
        // Right-shifted 1-bp deletion at pos 6 (AA -> A) should shift left to pos 1 (CA -> C)!
        let left = normalize_allele("chr1", 6, b"AA", b"A", Some(&mut indexed)).unwrap();
        assert_eq!(left.pos, 1);
        assert_eq!(left.ref_bases, b"CA");
        assert_eq!(left.alt_bases, b"C");

        // Already left-aligned at pos 1 (CA -> C) matches identically!
        let already = normalize_allele("chr1", 1, b"CA", b"C", Some(&mut indexed)).unwrap();
        assert_eq!(left, already);
        let _ = std::fs::remove_dir_all(&dir);
    }
}
