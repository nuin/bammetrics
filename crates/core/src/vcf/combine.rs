//! One record of Picard 3.5.0 `CombineGenotypingArrayVcfs` from the records
//! of its inputs at one site, as `CombineGenotypingArrayVcfs.merge` builds
//! the `VariantContext` and htsjdk 5.0.0's `VCFEncoder` writes it.
//!
//! Each input record is checked against the first, in input order (the
//! first against itself): contig and start, `ID` as text, `REF`, the
//! alternate count, then each alternate. Then, record by record: its
//! genotypes are decoded and appended (each input's genotypes in the order
//! of its sorted sample names, the order of the output columns); the first
//! `QUAL` that is not missing is kept (`.`, `-1` and `-10` are missing);
//! the filter names are pooled, and the filters count as applied when any
//! record has `PASS` or a name; an `INFO` `DP` is added up; every `INFO`
//! key but `AC`, `AF`, `AN`, `devX_AB`, `devY_AB`, `SOURCE` and `refSNP`
//! must be in the first record with the same value (the first record's key
//! need not be in a later one).
//!
//! A `DP` sum above 0 fails as Picard fails: it puts the sum into the first
//! record's attributes, which htsjdk holds unmodifiable
//! (`java.lang.UnsupportedOperationException`).
//!
//! The record written: the first record's columns up to `ALT`, the `QUAL`
//! kept, `.` when no filter was applied, `PASS` when no name was pooled,
//! else the names sorted; the first record's `INFO` with `AN`, `AC` and
//! `AF` computed over the pooled genotypes when there is one
//! (`calculateChromosomeCounts`: a genotype with a filter counts nowhere,
//! `AF` is `AC / AN` printed by `formatVCFDouble`, `AC` and `AF` dropped
//! without an alternate); `FORMAT` and the genotypes decoded and written
//! anew (`GT` first, then every key a genotype holds, sorted), even for a
//! single input.

use std::sync::Arc;

use super::encode::{
    InfoMap, InfoValue, alternates, format_vcf_double, parse_info, write_filters, write_info,
    write_site_columns,
};
use super::encode_genotypes::Pooled;
use super::full_header::{VcfHeader, java_compare};
use super::site::{self, Rules, java_split, split_condensed};
use crate::bcf::SideRecord;

/// The `INFO` keys whose values may differ among the inputs.
const UNCHECKED: [&str; 7] = ["AC", "AF", "AN", "devX_AB", "devY_AB", "SOURCE", "refSNP"];

/// One input: the header its records are read under, its decode rules and
/// the column of each of its samples in sorted order.
struct Input {
    header: Arc<VcfHeader>,
    rules: Rules,
    picks: Vec<usize>,
}

/// A record line read as the codec reads it under one header.
pub struct LineCheck(Rules);

impl LineCheck {
    pub fn new(header: &VcfHeader) -> Self {
        Self(Rules::of(header.site()))
    }

    /// Read `line` as the codec reads it, its errors included: false for a
    /// line that starts with `#`, which the codec skips.
    pub fn check(&self, line: &str) -> Result<bool, String> {
        Ok(site::parse_line(line, &self.0)?.is_some())
    }
}

/// The merge of one record per input, written under the output header.
pub struct Combiner {
    inputs: Vec<Input>,
    output: Arc<VcfHeader>,
    allow_missing: bool,
}

/// The columns of one input record the merge reads.
struct Record<'l> {
    site: super::Site,
    alleles: usize,
    genotypes: &'l str,
    parts: Vec<&'l str>,
}

impl Combiner {
    /// A merge of records read under `inputs`, in input order, written
    /// under `output`; with `allow_missing` an `INFO`, `FILTER` or `FORMAT`
    /// key `output` lacks is written as read.
    pub fn new(inputs: &[Arc<VcfHeader>], output: Arc<VcfHeader>, allow_missing: bool) -> Self {
        let inputs = inputs
            .iter()
            .map(|header| {
                let names = header.samples();
                let mut picks: Vec<usize> = (0..names.len()).collect();
                picks.sort_by(|&a, &b| java_compare(&names[a], &names[b]));
                Input {
                    rules: Rules::of(header.site()),
                    header: Arc::clone(header),
                    picks,
                }
            })
            .collect();
        Self {
            inputs,
            output,
            allow_missing,
        }
    }

    fn read<'l>(&self, input: usize, line: &'l str) -> Result<Record<'l>, String> {
        let rules = &self.inputs[input].rules;
        let (site, alleles, genotypes) = site::parse_fixed(line, rules)?
            .ok_or_else(|| "a header line where a record was expected".to_owned())?;
        let max = if rules.samples > 0 { 9 } else { 8 };
        Ok(Record {
            site,
            alleles,
            genotypes,
            parts: split_condensed(line, max),
        })
    }

    /// Append the merged record of `lines`, one record line per input in
    /// input order, to `out` (no line end).
    pub fn merge(&self, lines: &[&str], out: &mut String) -> Result<(), String> {
        self.merge_with(lines, &[], out).map(|_| ())
    }

    /// [`Combiner::merge`], with the side record of each line read from a
    /// BCF in `sides` (one per input, or none), and the side record of the
    /// merged record for a BCF writer: the values Picard's
    /// `VariantContext` holds that its printed line loses. `QUAL` is the
    /// kept record's float; `INFO` floats are the first record's, `AF`
    /// the `Double` `calculateChromosomeCounts` puts (`count / called`,
    /// written as a `float`); `FORMAT` floats are each input's, moved to
    /// the columns its samples take.
    pub fn merge_with(
        &self,
        lines: &[&str],
        sides: &[Option<&SideRecord>],
        out: &mut String,
    ) -> Result<SideRecord, String> {
        let side_of = |at: usize| sides.get(at).copied().flatten();
        let mut merged = SideRecord {
            checked_info: side_of(0).is_none(),
            ..SideRecord::default()
        };
        let mut kept_quality: Option<usize> = None;
        let mut column = 0usize;
        let first = self.read(0, lines[0])?;
        let first_input = &self.inputs[0];
        let first_info = parse_info(
            first.parts[7],
            &first_input.header,
            first_input.rules.percent_decoded,
        );
        let first_alternates = alternates(first.parts[4]);
        let mut pooled = Pooled::default();
        let mut quality: Option<&str> = None;
        let mut filters: Vec<&str> = Vec::new();
        let mut applied = false;
        let mut depth = 0i32;
        for (at, line) in lines.iter().enumerate() {
            let record = self.read(at, line)?;
            check_site(&first, &first_alternates, &record)?;
            let input = &self.inputs[at];
            if let Some(side) = side_of(at) {
                let place = |c: usize| input.picks.iter().position(|&p| p == c).map(|j| column + j);
                for (key, c, values) in &side.format_floats {
                    if let Some(to) = place(*c) {
                        merged.format_floats.push((key.clone(), to, values.clone()));
                    }
                }
                merged
                    .ploidy_zero
                    .extend(side.ploidy_zero.iter().filter_map(|&c| place(c)));
            }
            column += input.rules.samples;
            if input.rules.samples > 0 {
                pooled.add(
                    record.genotypes,
                    input.rules.samples,
                    record.alleles,
                    input.rules.percent_decoded,
                    &input.picks,
                    &record.site,
                )?;
            }
            if quality.is_none() && site::log10_p_error(record.parts[5])?.is_some() {
                quality = Some(record.parts[5]);
                kept_quality = Some(at);
            }
            match record.parts[6] {
                "." => {}
                "PASS" => applied = true,
                names => {
                    applied = true;
                    for name in java_split(names, ';') {
                        if !filters.contains(&name) {
                            filters.push(name);
                        }
                    }
                }
            }
            let info = parse_info(record.parts[7], &input.header, input.rules.percent_decoded);
            depth = depth.wrapping_add(depth_of(&info, record.parts[7])?);
            check_info(&first_info, &info)?;
        }
        if depth > 0 {
            return Err("java.lang.UnsupportedOperationException".to_owned());
        }
        merged.qual = kept_quality.and_then(side_of).and_then(|side| side.qual);
        if let Some(side) = side_of(0) {
            merged.info_floats = side.info_floats.clone();
            // The first record's map, in the order the codec made it; the
            // line written is never the first record's (`info_hash` 0).
            merged.info = side.info.clone();
        }
        let mut info = first_info;
        if let Some((called, counts)) = pooled.counts(first_alternates.len()) {
            merged.info_floats.retain(|(key, _)| key != "AF");
            info.insert("AN", InfoValue::Text(called.to_string()));
            if counts.is_empty() {
                info.remove("AC");
                info.remove("AF");
            } else {
                let join = |values: Vec<String>| values.join(",");
                info.insert(
                    "AC",
                    InfoValue::Text(join(counts.iter().map(i32::to_string).collect())),
                );
                let frequency = |count: i32| {
                    if called == 0 {
                        0.0
                    } else {
                        f64::from(count) / f64::from(called)
                    }
                };
                info.insert(
                    "AF",
                    InfoValue::Text(join(
                        counts
                            .iter()
                            .map(|&count| format_vcf_double(frequency(count)))
                            .collect(),
                    )),
                );
                merged.info_floats.push((
                    "AF".to_owned(),
                    counts
                        .iter()
                        .map(|&count| frequency(count) as f32)
                        .collect(),
                ));
            }
        }
        let mut columns = first.parts[..5].to_vec();
        columns.push(quality.unwrap_or("."));
        let site = &first.site;
        write_site_columns(&columns, site, out)?;
        if applied {
            write_filters(&filters, &self.output, site, self.allow_missing, out)?;
        } else {
            out.push('.');
        }
        out.push('\t');
        write_info(&info, &self.output, site, self.allow_missing, out)?;
        if !self.output.samples().is_empty() {
            out.push('\t');
            pooled.write(&self.output, site, self.allow_missing, out)?;
        }
        Ok(merged)
    }
}

/// The site checks of `merge`, in Picard's order.
fn check_site(first: &Record, first_alternates: &[String], record: &Record) -> Result<(), String> {
    if record.site.start != first.site.start || record.site.contig != first.site.contig {
        return Err("Mismatch in loci among input VCFs".to_owned());
    }
    if record.parts[2] != first.parts[2] {
        return Err("Mismatch in ID field among input VCFs".to_owned());
    }
    if !record.parts[3].eq_ignore_ascii_case(first.parts[3]) {
        return Err("Mismatch in REF allele among input VCFs".to_owned());
    }
    let alternates = alternates(record.parts[4]);
    if alternates.len() != first_alternates.len() {
        return Err("Mismatch in ALT allele count among input VCFs".to_owned());
    }
    if alternates != first_alternates {
        return Err(format!(
            "Mismatch in ALT allele among input VCFs for {}.{}",
            first.site.contig, first.site.start
        ));
    }
    Ok(())
}

/// `vc.getAttributeAsInt("DP", 0)` when the record has `DP`: 0 for a key
/// alone under a header that declares it no flag (the codec's missing
/// value), else `Integer.valueOf` of its text.
fn depth_of(info: &InfoMap, text: &str) -> Result<i32, String> {
    let Some(value) = info.get("DP") else {
        return Ok(0);
    };
    match value {
        InfoValue::Flag => Err(
            "java.lang.ClassCastException: class java.lang.Boolean cannot be \
                                cast to class java.lang.String"
                .to_owned(),
        ),
        InfoValue::Text(_) if text.split(';').rev().find(|e| is_key(e, "DP")) == Some("DP") => {
            Ok(0)
        }
        InfoValue::Text(value) if value.contains(',') => Err(
            "java.lang.ClassCastException: class java.util.ArrayList cannot be cast to class \
             java.lang.String"
                .to_owned(),
        ),
        InfoValue::Text(value) => crate::java::parse_integer(value, 32)
            .map(|n| n as i32)
            .map_err(|message| format!("java.lang.NumberFormatException: {message}")),
    }
}

/// True when the `INFO` entry `entry` is of `key`.
fn is_key(entry: &str, key: &str) -> bool {
    entry.split_once('=').map_or(entry, |(k, _)| k) == key
}

/// The `INFO` check of `merge` for one record: its keys in the order of
/// the `HashMap` htsjdk holds them in, the first key that the first record
/// lacks or holds with another value failing.
fn check_info(first: &InfoMap, info: &InfoMap) -> Result<(), String> {
    let entries: Vec<(&str, &InfoValue)> = info.iter().collect();
    let failure = |key: &str, value: &InfoValue| -> Option<String> {
        if UNCHECKED.contains(&key) {
            return None;
        }
        match first.get(key) {
            None => Some(format!("Attribute '{key}' not found in all VCFs")),
            Some(kept) if kept != value => Some(format!(
                "Values for attribute '{key}' disagrees among input VCFs"
            )),
            Some(_) => None,
        }
    };
    if entries
        .iter()
        .all(|(key, value)| failure(key, value).is_none())
    {
        return Ok(());
    }
    // `new HashMap<>()` then `putAll` of `s` entries: a table of
    // `tableSizeFor((int) (s / 0.75f + 1))` slots.
    let hashes: Vec<i32> = entries
        .iter()
        .map(|(key, _)| crate::java::string_hash_code(key))
        .collect();
    let initial = (entries.len() as f32 / 0.75 + 1.0) as usize;
    let order = crate::java::hash_map_order_sized(&hashes, initial)
        .unwrap_or_else(|| (0..entries.len()).collect());
    Err(order
        .into_iter()
        .find_map(|at| failure(entries[at].0, entries[at].1))
        .unwrap_or_default())
}

#[cfg(test)]
mod tests;
