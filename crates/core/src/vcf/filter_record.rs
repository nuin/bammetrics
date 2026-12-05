//! The per-record work of Picard 3.5.0 `FilterVcf`
//! (`FilterApplyingVariantIterator.next`): the site filters `AlleleBalance`,
//! `StrandBias` and `LowQD`, the genotype filters `LowGQ` and `LowDP`, and
//! `AllGtsFiltered`, then the record written as htsjdk 5.0.0's `VCFEncoder`
//! writes a context whose genotypes were rebuilt.
//!
//! - The genotypes are always decoded (the allele balance filter asks for
//!   the het count), so their errors come first and every record's
//!   genotypes are written anew ([`super::encode_genotypes`]): `GT` then
//!   the sorted keys, `FT` only when a genotype of the record is filtered,
//!   `GQ` over 99 as 99, `GL` as `PL`.
//! - `AlleleBalance`: over the het genotypes with `AD`, grouped by their
//!   allele list in `GT` order (`0/1` and `1/0` are two groups), the `AD`
//!   of the first two alleles summed as Java `int`s; a group whose smaller
//!   sum over the total is under `MIN_AB` filters the site. An `AD` shorter
//!   than an allele index fails the run, whatever `MIN_AB`.
//! - `StrandBias`: `FS` (0 when absent) over `MAX_FS`. `LowQD`: `QD` (-1
//!   when absent) at least 0 and under `MIN_QD`. Both are parsed on every
//!   record: a list, a flag or a text that is no double fails the run.
//! - `LowGQ` when `GQ` is under `MIN_GQ`, `LowDP` when `DP` is under
//!   `MIN_DP`, a missing value being -1, so a genotype without one is
//!   filtered at the defaults of 0. The input's `FT` is replaced.
//! - `AllGtsFiltered` when some genotype is called and not hom-ref and
//!   every such genotype is filtered.
//! - The input `FILTER` is replaced: `PASS` when no site filter fires,
//!   else the names sorted and joined by `;`.

use super::encode::{parse_info, write_filters, write_info, write_site_columns};
use super::encode_genotypes::{self, Call};
use super::full_header::{Count, StructuredLine, VcfHeader};
use super::site::{self, Rules, split_condensed};
use super::{InfoMap, InfoValue, Site};
use crate::bcf::SideRecord;

pub const ALL_GTS_FILTERED: &str = "AllGtsFiltered";
pub const ALLELE_BALANCE: &str = "AlleleBalance";
pub const STRAND_BIAS: &str = "StrandBias";
pub const LOW_QD: &str = "LowQD";
pub const LOW_GQ: &str = "LowGQ";
pub const LOW_DP: &str = "LowDP";

/// The thresholds of `FilterVcf`, Picard's defaults by [`Default`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Thresholds {
    pub min_ab: f64,
    pub min_dp: i32,
    pub min_gq: i32,
    pub max_fs: f64,
    pub min_qd: f64,
}

impl Default for Thresholds {
    fn default() -> Self {
        Self {
            min_ab: 0.0,
            min_dp: 0,
            min_gq: 0,
            max_fs: f64::MAX,
            min_qd: 0.0,
        }
    }
}

/// The lines `FilterVcf` adds to the header, in the order it adds them;
/// each only when no line of its kind holds its `ID`
/// ([`VcfHeader::add_if_absent`]).
pub fn header_lines() -> [StructuredLine; 5] {
    let filter = |id: &str, description: &str| StructuredLine::Filter {
        id: id.to_owned(),
        description: description.to_owned(),
    };
    [
        filter(
            ALL_GTS_FILTERED,
            "Site filtered out because all genotypes are filtered out.",
        ),
        StructuredLine::Format {
            id: "FT".to_owned(),
            number: Count::Unbounded,
            ty: "String".to_owned(),
            description: "Genotype filters.".to_owned(),
        },
        filter(
            ALLELE_BALANCE,
            "Heterozygote allele balance below required threshold.",
        ),
        filter(
            STRAND_BIAS,
            "Site exhibits excessive allele/strand correlation.",
        ),
        filter(LOW_QD, "Site exhibits QD value below a hard limit."),
    ]
}

/// htsjdk's `GenotypeType`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum GenotypeType {
    Unavailable,
    NoCall,
    Mixed,
    HomRef,
    HomVar,
    Het,
}

/// `Genotype.determineType` over the allele indexes (0 is the reference).
fn genotype_type(alleles: &[Option<usize>]) -> GenotypeType {
    if alleles.is_empty() {
        return GenotypeType::Unavailable;
    }
    let mut no_call = false;
    let mut first = None;
    let mut several = false;
    for allele in alleles {
        match (allele, first) {
            (None, _) => no_call = true,
            (Some(a), None) => first = Some(*a),
            (Some(a), Some(f)) => several |= *a != f,
        }
    }
    match (no_call, first) {
        (true, None) => GenotypeType::NoCall,
        (true, Some(_)) => GenotypeType::Mixed,
        (false, _) if several => GenotypeType::Het,
        (false, Some(0)) => GenotypeType::HomRef,
        (false, _) => GenotypeType::HomVar,
    }
}

/// Java's `ArrayIndexOutOfBoundsException` text.
fn out_of_bounds(index: usize, length: usize) -> String {
    format!(
        "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length \
         {length}"
    )
}

/// `AlleleBalanceFilter.filter`: true when a group of het genotypes is
/// under `min_ab`.
fn allele_balance(calls: &[Call<'_>], min_ab: f64) -> Result<bool, String> {
    if !calls
        .iter()
        .any(|c| genotype_type(c.alleles) == GenotypeType::Het)
    {
        return Ok(false);
    }
    // Groups by allele list; few per record, so a scan.
    let mut groups: Vec<(&[Option<usize>], i32, i32)> = Vec::new();
    for call in calls {
        let Some(ad) = call.ad else { continue };
        if genotype_type(call.alleles) != GenotypeType::Het {
            continue;
        }
        let depth = |at: usize| {
            // A het genotype has no no-call allele.
            let index = call.alleles[at].unwrap_or_default();
            ad.get(index)
                .copied()
                .ok_or_else(|| out_of_bounds(index, ad.len()))
        };
        let (first, second) = (depth(0)?, depth(1)?);
        match groups.iter_mut().find(|g| g.0 == call.alleles) {
            Some(group) => {
                group.1 = group.1.wrapping_add(first);
                group.2 = group.2.wrapping_add(second);
            }
            None => groups.push((call.alleles, first, second)),
        }
    }
    Ok(groups.iter().any(|&(_, a, b)| {
        let total = a.wrapping_add(b);
        total > 0 && f64::from(a.min(b)) / f64::from(total) < min_ab
    }))
}

/// `CommonInfo.getAttributeAsDouble(key, default)` over the codec's INFO
/// map: a list or a flag fails the cast, a text goes through
/// `VCFUtils.parseVcfDouble`.
///
/// For a record read from a BCF, a single float `side` holds is the
/// value: htsjdk widens the stored float, which the printed line rounds.
fn info_double(
    info: &InfoMap,
    key: &str,
    default: f64,
    side: Option<&SideRecord>,
) -> Result<f64, String> {
    if let (Some(InfoValue::Text(text)), Some(side)) = (info.get(key), side) {
        if side.info_is_null(key) {
            return Ok(default);
        }
        let stored = side.info_floats.iter().find(|(k, _)| k == key);
        if let Some((_, values)) = stored.filter(|_| !text.contains(','))
            && let [value] = values.as_slice()
        {
            return Ok(f64::from(*value));
        }
    }
    match info.get(key) {
        None => Ok(default),
        Some(InfoValue::Flag) => Err(
            "java.lang.ClassCastException: class java.lang.Boolean cannot be cast to class \
             java.lang.String"
                .to_owned(),
        ),
        Some(InfoValue::Text(text)) if text.contains(',') => Err(
            "java.lang.ClassCastException: class java.util.ArrayList cannot be cast to class \
             java.lang.String"
                .to_owned(),
        ),
        Some(InfoValue::Text(text)) => encode_genotypes::vcf_double(text)
            .map_err(|e| format!("java.lang.NumberFormatException: {e}")),
    }
}

/// The genotype filters of `call` (`GenotypeQualityFilter`, then
/// `DepthFilter`), sorted and joined by `;` as `GenotypeBuilder.filters`
/// joins them; `None` for none.
fn genotype_filters(call: &Call<'_>, t: &Thresholds) -> Option<String> {
    let low_gq = call.gq.unwrap_or(-1) < t.min_gq;
    let low_dp = call.dp.unwrap_or(-1) < t.min_dp;
    match (low_dp, low_gq) {
        (true, true) => Some(format!("{LOW_DP};{LOW_GQ}")),
        (true, false) => Some(LOW_DP.to_owned()),
        (false, true) => Some(LOW_GQ.to_owned()),
        (false, false) => None,
    }
}

/// `AllGtsFiltered`: some genotype is called and not hom-ref
/// (`isCalled() && !isHomRef()`, a mixed `./1` included), and every such
/// genotype is filtered.
fn all_variants_filtered(calls: &[Call<'_>], filters: &[Option<String>]) -> bool {
    let mut variants = calls.iter().zip(filters).filter(|(call, _)| {
        !matches!(
            genotype_type(call.alleles),
            GenotypeType::Unavailable | GenotypeType::NoCall | GenotypeType::HomRef
        )
    });
    variants.next().is_some_and(|(_, f)| f.is_some()) && variants.all(|(_, f)| f.is_some())
}

/// One record line in, the filtered record line out.
#[derive(Clone, Debug)]
pub struct RecordFilter {
    rules: Rules,
    thresholds: Thresholds,
    allow_missing: bool,
}

impl RecordFilter {
    /// A filter of lines read under `header` (the header with the added
    /// lines: they change nothing the codec reads).
    pub fn new(header: &VcfHeader, thresholds: Thresholds) -> Self {
        Self {
            rules: Rules::of(header.site()),
            thresholds,
            allow_missing: false,
        }
    }

    /// Write a key the header lacks as read
    /// ([`super::Encoder::allow_missing_fields`]).
    pub fn allow_missing_fields(&mut self, allow: bool) {
        self.allow_missing = allow;
    }

    /// Append the filtered form of `line` (no line end) to `out`, written
    /// under `header`; `None` for a line that starts with `#`.
    pub fn edit(
        &self,
        header: &VcfHeader,
        line: &str,
        side: Option<&SideRecord>,
        out: &mut String,
    ) -> Result<Option<Site>, String> {
        let Some((site, allele_count, genotype_text)) = site::parse_fixed(line, &self.rules)?
        else {
            return Ok(None);
        };
        let with_samples = self.rules.samples > 0;
        let mut decoding = if with_samples {
            Some(encode_genotypes::decode(
                header,
                genotype_text,
                allele_count,
                &site,
            )?)
        } else {
            None
        };
        let max = if with_samples { 9 } else { 8 };
        let parts = split_condensed(line, max);
        let info = parse_info(parts[7], header, self.rules.percent_decoded);
        let t = &self.thresholds;
        let mut names: Vec<&str> = Vec::new();
        let mut calls = decoding
            .as_ref()
            .map(encode_genotypes::Decoding::calls)
            .unwrap_or_default();
        if let Some(side) = side {
            // A BCF's line prints `GQ` at most 99; the filter reads the
            // stored value.
            for (at, call) in calls.iter_mut().enumerate() {
                if let Some(gq) = side.gq(at) {
                    call.gq = Some(gq);
                }
            }
        }
        let calls = calls.as_slice();
        if allele_balance(calls, t.min_ab)? {
            names.push(ALLELE_BALANCE);
        }
        if info_double(&info, "FS", 0.0, side)? > t.max_fs {
            names.push(STRAND_BIAS);
        }
        let qd = info_double(&info, "QD", -1.0, side)?;
        if qd >= 0.0 && qd < t.min_qd {
            names.push(LOW_QD);
        }
        let filters: Vec<Option<String>> =
            calls.iter().map(|call| genotype_filters(call, t)).collect();
        if all_variants_filtered(calls, &filters) {
            names.push(ALL_GTS_FILTERED);
        }
        if let Some(decoding) = &mut decoding {
            decoding.set_filters(filters);
        }
        write_site_columns(&parts, &site, out)?;
        write_filters(&names, header, &site, self.allow_missing, out)?;
        out.push('\t');
        write_info(&info, header, &site, self.allow_missing, out)?;
        if let Some(decoding) = &decoding {
            out.push('\t');
            encode_genotypes::write_decoded(header, decoding, &site, self.allow_missing, out)?;
        }
        Ok(Some(site))
    }
}

#[cfg(test)]
mod tests;
