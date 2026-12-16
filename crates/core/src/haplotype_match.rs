//! Haplotype-aware diploid variant-path matching for
//! `CollectStratifiedConcordanceMetrics` (docs/07 wave W47, Cleary et al. 2015 /
//! `rtg vcfeval` model).
//!
//! Unmatched normalized truth and call variants on each contig are partitioned
//! into independent clusters separated by more than `window_bp` bp. Within each
//! cluster, non-overlapping diploid haplotype assignments are applied to the
//! reference slice from `IndexedFasta`, and meet-in-the-middle canonical
//! haplotype hashing finds the subset pair maximizing matched truth and call
//! variants whose reconstructed diploid haplotypes are sequence-identical.

use std::collections::{BTreeMap, HashMap};

use crate::error::Result;
use crate::indexed_fasta::IndexedFasta;
use crate::stratified_concordance::{NormKey, Zygosity};

/// Hostile-input cap on unmatched variants per side inside a single sync cluster.
const MAX_CLUSTER_VARIANTS: usize = 10;

/// One indexed unmatched variant reduced to its minimal edit (VCF anchor bases
/// stripped so adjacent SNP + left-aligned indel do not falsely overlap on the
/// unchanged anchor base).
#[derive(Clone, Copy)]
struct VarRef<'a> {
    orig_idx: usize,
    pos: i64,
    ref_len: usize,
    alt: &'a [u8],
    zyg: Zygosity,
}

impl<'a> VarRef<'a> {
    fn from_key(orig_idx: usize, key: &'a NormKey, zyg: Zygosity) -> Self {
        let mut r = key.ref_bases.as_slice();
        let mut a = key.alt_bases.as_slice();
        let mut pos = key.pos;
        while !r.is_empty() && !a.is_empty() && r[r.len() - 1] == a[a.len() - 1] {
            r = &r[..r.len() - 1];
            a = &a[..a.len() - 1];
        }
        while !r.is_empty() && !a.is_empty() && r[0] == a[0] {
            r = &r[1..];
            a = &a[1..];
            pos += 1;
        }
        Self {
            orig_idx,
            pos,
            ref_len: r.len(),
            alt: a,
            zyg,
        }
    }

    fn start(self) -> i64 {
        self.pos
    }

    fn end(self) -> i64 {
        self.pos + self.ref_len.max(1) as i64 - 1
    }
}

/// Applies a single haplotype's selected variants (sorted by minimal edit) to
/// `ref_seq` covering 1-based `[win_start, win_start + ref_seq.len() - 1]`.
/// Returns `None` if any two selected variants overlap or fail reference bounds.
fn replay_haplotype(
    ref_seq: &[u8],
    win_start: i64,
    vars: &[VarRef<'_>],
    hap_mask: u16,
) -> Option<Vec<u8>> {
    let mut out = Vec::with_capacity(ref_seq.len() + 16);
    let mut cursor = 0usize; // 0-based offset inside ref_seq
    for (i, v) in vars.iter().enumerate() {
        if (hap_mask & (1u16 << i)) == 0 {
            continue;
        }
        let rel_start = usize::try_from(v.pos - win_start).ok()?;
        let rel_end = rel_start + v.ref_len;
        if rel_start < cursor || rel_end > ref_seq.len() {
            return None;
        }
        out.extend_from_slice(&ref_seq[cursor..rel_start]);
        out.extend_from_slice(v.alt);
        cursor = rel_end;
    }
    out.extend_from_slice(&ref_seq[cursor..]);
    Some(out)
}

/// Allowed diploid placement codes for one variant:
/// `0` = excluded, `1` = hap 0 only, `2` = hap 1 only, `3` = both haplotypes.
fn allowed_choices(zyg: Zygosity, match_gt: bool) -> &'static [u8] {
    match (zyg, match_gt) {
        (Zygosity::HomAlt, true) => &[0, 3],
        (Zygosity::Het, true) => &[0, 1, 2],
        _ => &[0, 1, 2, 3],
    }
}

struct EnumCtx<'a> {
    ref_seq: &'a [u8],
    win_start: i64,
    vars: &'a [VarRef<'a>],
    match_gt: bool,
}

#[derive(Clone, Copy)]
struct HapState {
    m0: u16,
    m1: u16,
    end0: (i64, bool),
    end1: (i64, bool),
}

/// Enumerates all valid non-overlapping diploid assignments for `vars`,
/// invoking `visit(selected_mask, canonical_hap_pair)` for every non-empty
/// selection.
fn enumerate_diploid(ctx: &EnumCtx<'_>, visit: &mut impl FnMut(u16, (Vec<u8>, Vec<u8>))) {
    fn dfs(
        ctx: &EnumCtx<'_>,
        idx: usize,
        st: HapState,
        visit: &mut impl FnMut(u16, (Vec<u8>, Vec<u8>)),
    ) {
        if idx == ctx.vars.len() {
            let sel = st.m0 | st.m1;
            if sel == 0 {
                return;
            }
            if let (Some(h0), Some(h1)) = (
                replay_haplotype(ctx.ref_seq, ctx.win_start, ctx.vars, st.m0),
                replay_haplotype(ctx.ref_seq, ctx.win_start, ctx.vars, st.m1),
            ) {
                let pair = if h0 <= h1 { (h0, h1) } else { (h1, h0) };
                visit(sel, pair);
            }
            return;
        }
        let v = ctx.vars[idx];
        let bit = 1u16 << idx;
        let v_start = v.pos;
        let is_ins = v.ref_len == 0;
        let v_next = (v.pos + v.ref_len as i64, is_ins);
        for &choice in allowed_choices(v.zyg, ctx.match_gt) {
            let (m0, end0) = if (choice & 1) != 0 {
                if v_start < st.end0.0 || (is_ins && v_start == st.end0.0 && st.end0.1) {
                    continue;
                }
                (st.m0 | bit, v_next)
            } else {
                (st.m0, st.end0)
            };
            let (m1, end1) = if (choice & 2) != 0 {
                if v_start < st.end1.0 || (is_ins && v_start == st.end1.0 && st.end1.1) {
                    continue;
                }
                (st.m1 | bit, v_next)
            } else {
                (st.m1, st.end1)
            };
            dfs(ctx, idx + 1, HapState { m0, m1, end0, end1 }, visit);
        }
    }

    let init = HapState {
        m0: 0,
        m1: 0,
        end0: (0, false),
        end1: (0, false),
    };
    dfs(ctx, 0, init, visit);
}

/// Solves one cluster of truth + call variants on `contig`, returning the
/// original indices of haplotype-matched truth and call variants.
fn solve_cluster(
    contig: &str,
    truth_vars: &[VarRef<'_>],
    call_vars: &[VarRef<'_>],
    match_gt: bool,
    fasta: &mut IndexedFasta,
) -> Result<(Vec<usize>, Vec<usize>)> {
    if truth_vars.is_empty()
        || call_vars.is_empty()
        || truth_vars.len() > MAX_CLUSTER_VARIANTS
        || call_vars.len() > MAX_CLUSTER_VARIANTS
    {
        return Ok((Vec::new(), Vec::new()));
    }
    let Some(contig_idx) = fasta.find(contig) else {
        return Ok((Vec::new(), Vec::new()));
    };
    let contig_len = fasta.entries()[contig_idx].length;
    let min_pos = truth_vars
        .iter()
        .chain(call_vars.iter())
        .map(|v| v.start())
        .min()
        .unwrap_or(1);
    let max_end = truth_vars
        .iter()
        .chain(call_vars.iter())
        .map(|v| v.end())
        .max()
        .unwrap_or(min_pos);
    let win_start = (min_pos - 2).max(1);
    let win_end = (max_end + 2).min(contig_len);
    if win_start > win_end {
        return Ok((Vec::new(), Vec::new()));
    }

    let mut ref_seq = Vec::with_capacity((win_end - win_start + 1) as usize);
    fasta.subsequence(contig_idx, win_start, win_end, false, |chunk| {
        for &b in chunk {
            ref_seq.push(b.to_ascii_uppercase());
        }
    })?;

    // Map each canonical diploid haplotype pair produced by truth subsets to
    // the truth mask with the most matched truth variants.
    let mut truth_haps: HashMap<(Vec<u8>, Vec<u8>), (u16, u32)> = HashMap::new();
    let truth_ctx = EnumCtx {
        ref_seq: &ref_seq,
        win_start,
        vars: truth_vars,
        match_gt,
    };
    enumerate_diploid(&truth_ctx, &mut |mask, pair| {
        let count = mask.count_ones();
        truth_haps
            .entry(pair)
            .and_modify(|best| {
                if count > best.1 {
                    *best = (mask, count);
                }
            })
            .or_insert((mask, count));
    });

    // Find the call subset whose canonical diploid haplotype pair matches a
    // truth pair, maximizing (truth_matched, call_matched).
    let mut best_score = (0u32, 0u32);
    let mut best_masks = (0u16, 0u16);
    let call_ctx = EnumCtx {
        ref_seq: &ref_seq,
        win_start,
        vars: call_vars,
        match_gt,
    };
    enumerate_diploid(&call_ctx, &mut |c_mask, pair| {
        if let Some(&(t_mask, t_cnt)) = truth_haps.get(&pair) {
            let score = (t_cnt, c_mask.count_ones());
            if score > best_score {
                best_score = score;
                best_masks = (t_mask, c_mask);
            }
        }
    });

    let matched_truth = truth_vars
        .iter()
        .enumerate()
        .filter(|(i, _)| (best_masks.0 & (1u16 << i)) != 0)
        .map(|(_, v)| v.orig_idx)
        .collect();
    let matched_call = call_vars
        .iter()
        .enumerate()
        .filter(|(i, _)| (best_masks.1 & (1u16 << i)) != 0)
        .map(|(_, v)| v.orig_idx)
        .collect();
    Ok((matched_truth, matched_call))
}

/// Clusters unmatched truth and call variants within `window_bp` on each contig
/// and returns `(matched_truth_indices, matched_call_indices)` that produce
/// sequence-identical diploid haplotypes.
pub(crate) fn match_unmatched(
    truth: &[(NormKey, Zygosity)],
    calls: &[(NormKey, Zygosity)],
    match_gt: bool,
    window_bp: i64,
    fasta: &mut IndexedFasta,
) -> Result<(Vec<usize>, Vec<usize>)> {
    let mut by_contig: BTreeMap<&str, Vec<(bool, VarRef<'_>)>> = BTreeMap::new();
    for (idx, (key, zyg)) in truth.iter().enumerate() {
        by_contig
            .entry(key.contig.as_str())
            .or_default()
            .push((true, VarRef::from_key(idx, key, *zyg)));
    }
    for (idx, (key, zyg)) in calls.iter().enumerate() {
        by_contig
            .entry(key.contig.as_str())
            .or_default()
            .push((false, VarRef::from_key(idx, key, *zyg)));
    }

    let mut matched_truth = Vec::new();
    let mut matched_call = Vec::new();

    for (contig, mut items) in by_contig {
        items.sort_by_key(|&(_, v)| (v.pos, v.ref_len, v.orig_idx));
        let mut cluster_t: Vec<VarRef<'_>> = Vec::new();
        let mut cluster_c: Vec<VarRef<'_>> = Vec::new();
        let mut cluster_end = i64::MIN;

        for (is_truth, v) in items {
            if cluster_end != i64::MIN && v.start() > cluster_end + window_bp {
                let (mt, mc) = solve_cluster(contig, &cluster_t, &cluster_c, match_gt, fasta)?;
                matched_truth.extend(mt);
                matched_call.extend(mc);
                cluster_t.clear();
                cluster_c.clear();
                cluster_end = i64::MIN;
            }
            cluster_end = cluster_end.max(v.end());
            if is_truth {
                cluster_t.push(v);
            } else {
                cluster_c.push(v);
            }
        }
        if !cluster_t.is_empty() && !cluster_c.is_empty() {
            let (mt, mc) = solve_cluster(contig, &cluster_t, &cluster_c, match_gt, fasta)?;
            matched_truth.extend(mt);
            matched_call.extend(mc);
        }
    }

    Ok((matched_truth, matched_call))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::indexed_fasta::{self, Opened};

    fn temp_fasta(seq: &str) -> (std::path::PathBuf, IndexedFasta) {
        let dir = std::env::temp_dir().join(format!(
            "bammetrics_w47_hap_{}_{}",
            std::process::id(),
            seq.len()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("dir");
        let fa = dir.join("ref.fa");
        std::fs::write(&fa, format!(">chr1\n{seq}\n")).expect("fa");
        let len = seq.len();
        std::fs::write(
            dir.join("ref.fa.fai"),
            format!("chr1\t{len}\t6\t{len}\t{}\n", len + 1),
        )
        .expect("fai");
        let Opened::Indexed(indexed) = indexed_fasta::open(&fa).expect("open") else {
            panic!("expected indexed fasta");
        };
        (dir, indexed)
    }

    fn key(pos: i64, r: &[u8], a: &[u8]) -> NormKey {
        NormKey {
            contig: "chr1".to_owned(),
            pos,
            ref_bases: r.to_vec(),
            alt_bases: a.to_vec(),
        }
    }

    #[test]
    fn matches_mnp_against_two_adjacent_snps_and_enforces_genotype() {
        // 1-based: 1..20 = "CCCCATGGGGAAAATTTTCC"
        let (dir, mut fa) = temp_fasta("CCCCATGGGGAAAATTTTCC");
        let truth = vec![
            (key(5, b"A", b"G"), Zygosity::Het),
            (key(6, b"T", b"C"), Zygosity::Het),
        ];
        let call_het = vec![(key(5, b"AT", b"GC"), Zygosity::Het)];
        let (mt, mc) = match_unmatched(&truth, &call_het, true, 50, &mut fa).expect("match");
        assert_eq!(mt, vec![0, 1]);
        assert_eq!(mc, vec![0]);

        // HomAlt MNP cannot match two Het SNPs when match_gt=true.
        let call_hom = vec![(key(5, b"AT", b"GC"), Zygosity::HomAlt)];
        let (mt2, mc2) = match_unmatched(&truth, &call_hom, true, 50, &mut fa).expect("match");
        assert!(mt2.is_empty() && mc2.is_empty());

        // When match_gt=false, allele-only match succeeds.
        let (mt3, mc3) = match_unmatched(&truth, &call_hom, false, 50, &mut fa).expect("match");
        assert_eq!(mt3, vec![0, 1]);
        assert_eq!(mc3, vec![0]);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn matches_complex_indel_split_representation() {
        // 1-based: 1..16 = "GGGGACGTAAAACCCC" -> pos 5..=7 is "ACG"
        let (dir, mut fa) = temp_fasta("GGGGACGTAAAACCCC");
        // Truth: single complex substitution ACG -> T (pos 5)
        let truth = vec![(key(5, b"ACG", b"T"), Zygosity::HomAlt)];
        // Valid VCF split on "GGGGACGT": pos 5 A->T and pos 6 CGT->T (deletes CG).
        let calls = vec![
            (key(5, b"A", b"T"), Zygosity::HomAlt),
            (key(6, b"CGT", b"T"), Zygosity::HomAlt),
        ];
        let (mt, mc) = match_unmatched(&truth, &calls, true, 50, &mut fa).expect("match");
        assert_eq!(mt, vec![0]);
        assert_eq!(mc, vec![0, 1]);

        // After Tan 2015 left-normalization, pos 6 CGT->T becomes pos 5 ACG->A,
        // sharing anchor pos 5 with A->T yet editing disjoint bases once stripped.
        let calls_norm = vec![
            (key(5, b"A", b"T"), Zygosity::HomAlt),
            (key(5, b"ACG", b"A"), Zygosity::HomAlt),
        ];
        let (mt2, mc2) = match_unmatched(&truth, &calls_norm, true, 50, &mut fa).expect("match");
        assert_eq!(mt2, vec![0]);
        assert_eq!(mc2, vec![0, 1]);
        let _ = std::fs::remove_dir_all(&dir);
    }
}
