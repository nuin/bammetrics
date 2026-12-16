//! A decoded BCF record printed as htsjdk 5.0.0's `VCFEncoder` prints a
//! decoded `VariantContext` (what Picard `VcfFormatConverter` writes from
//! a BCF):
//!
//! - `QUAL` from `log10PError` (`%.2f`, `.00` cut; a `log10PError` of 1.0
//!   is htsjdk's "none" and prints `.`).
//! - `FILTER` `.`, `PASS`, or the names sorted and joined by `;`.
//! - `INFO` keys sorted; an `Integer` by `toString`, a `Double` by
//!   `formatVCFDouble`, a flag as the key alone, `null` as `KEY=.`, a list
//!   joined by `,`.
//! - `FORMAT` keys `GT` first when a genotype has alleles, then sorted
//!   (`GQ`, `DP`, `AD`, `PL` when one has a value, `FT` when one is
//!   filtered); `GQ` at most 99, `FT` `PASS` for an unfiltered genotype,
//!   an absent value `.`, trailing missing values cut per sample.
//!
//! A line that grows past the reader's cap (`crate::vcf::MAX_LINE_BYTES`,
//! the cap of a text line) fails as soon as it does, before the rest is
//! printed.
//!
//! A key the header lacks fails as `VCFEncoder` fails. A sample with no
//! alleles beside called ones prints `.` and is named in the side record
//! (htsjdk fails when it writes it).

use super::decode::Typed;
use super::record::{Filters, Genotype, Info, Record};
use super::side::SideRecord;
use crate::vcf::{
    InfoMap, InfoValue, Site, VcfHeader, format_quality, format_vcf_double, java_compare,
    write_filters, write_info,
};

/// `formatVCFField` of a decoded value.
fn push_typed(out: &mut String, value: &Typed) {
    use std::fmt::Write as _;
    match value {
        Typed::Null => out.push('.'),
        Typed::Int(v) => {
            let _ = write!(out, "{v}");
        }
        Typed::Float(v) => out.push_str(&format_vcf_double(f64::from(*v))),
        Typed::Str(s) => out.push_str(s),
        Typed::Ints(values) => {
            for (i, v) in values.iter().enumerate() {
                if i > 0 {
                    out.push(',');
                }
                let _ = write!(out, "{v}");
            }
        }
        Typed::Floats(values) => {
            for (i, v) in values.iter().enumerate() {
                if i > 0 {
                    out.push(',');
                }
                out.push_str(&format_vcf_double(f64::from(*v)));
            }
        }
        Typed::Strs(values) => out.push_str(&values.join(",")),
    }
}

/// The floats of a value, for the side record.
fn floats(value: &Typed) -> Option<Vec<f32>> {
    match value {
        Typed::Float(v) => Some(vec![*v]),
        Typed::Floats(values) => Some(values.clone()),
        _ => None,
    }
}

/// `isMissingValue`: only `.` and `,`.
fn is_missing(value: &str) -> bool {
    value.bytes().all(|b| b == b'.' || b == b',')
}

/// Fail when `bytes` is over `cap`, as `crate::vcf`'s line cap fails.
fn check_cap(bytes: usize, cap: usize) -> Result<(), String> {
    if bytes > cap {
        return Err(format!("a line is over {cap} bytes"));
    }
    Ok(())
}

/// Print `record` into `out` (cleared first) and fill `side`; a line over
/// `cap` bytes fails.
pub(super) fn render(
    record: &Record,
    header: &VcfHeader,
    out: &mut String,
    side: &mut SideRecord,
    cap: usize,
) -> Result<(), String> {
    use std::fmt::Write as _;
    out.clear();
    let site = Site {
        contig: record.contig.clone(),
        start: record.pos,
        end: record.stop,
        id: record.id.clone(),
        filtered: matches!(record.filters, Filters::Names(_)),
    };
    let _ = write!(out, "{}\t{}\t", record.contig, record.pos);
    out.push_str(record.id.as_deref().unwrap_or("."));
    out.push('\t');
    out.push_str(&record.alleles[0]);
    out.push('\t');
    if record.alleles.len() == 1 {
        out.push('.');
    } else {
        out.push_str(&record.alleles[1..].join(","));
    }
    out.push('\t');
    match record.log10_p_error {
        Some(log10) if log10 != 1.0 => out.push_str(&format_quality(log10 * -10.0 + 0.0)),
        _ => out.push('.'),
    }
    out.push('\t');
    match &record.filters {
        Filters::Unfiltered => out.push('.'),
        Filters::Pass => out.push_str("PASS"),
        Filters::Names(names) => {
            let names: Vec<&str> = names.iter().map(String::as_str).collect();
            write_filters(&names, header, &site, false, out)?;
        }
    }
    out.push('\t');
    let mut info = InfoMap::default();
    let mut text = String::new();
    for (key, value) in &record.info {
        match value {
            Info::Flag => info.insert(key, InfoValue::Flag),
            Info::Value(value) => {
                text.clear();
                push_typed(&mut text, value);
                info.insert(key, InfoValue::Text(text.clone()));
                if let Some(values) = floats(value) {
                    side.info_floats.push((key.clone(), values));
                }
            }
        }
    }
    write_info(&info, header, &site, false, out)?;
    check_cap(out.len(), cap)?;
    if !header.samples().is_empty() {
        out.push('\t');
        write_genotypes(record, header, &site, out, side, cap)?;
    }
    Ok(())
}

/// `calcVCFGenotypeKeys`.
fn genotype_keys(genotypes: &[Genotype]) -> Vec<String> {
    let mut names: Vec<String> = Vec::new();
    let add = |name: &str, names: &mut Vec<String>| {
        if !names.iter().any(|n| n == name) {
            names.push(name.to_owned());
        }
    };
    for genotype in genotypes {
        for (key, _) in &genotype.attributes {
            add(key, &mut names);
        }
    }
    let any = |test: fn(&Genotype) -> bool| genotypes.iter().any(test);
    for (name, present) in [
        ("GQ", any(|g| g.gq != -1)),
        ("DP", any(|g| g.dp != -1)),
        ("AD", any(|g| g.ad.is_some())),
        ("PL", any(|g| g.pl.is_some())),
        ("FT", any(|g| g.filters.is_some())),
    ] {
        if present {
            add(name, &mut names);
        }
    }
    names.sort_by(|a, b| java_compare(a, b));
    if any(|g| !g.alleles.is_empty()) {
        names.insert(0, "GT".to_owned());
    }
    if names.is_empty() {
        names.push("GT".to_owned());
    }
    names
}

fn push_ints(out: &mut String, values: Option<&[i32]>) {
    use std::fmt::Write as _;
    match values {
        None => out.push('.'),
        Some(values) => {
            for (i, v) in values.iter().enumerate() {
                if i > 0 {
                    out.push(',');
                }
                let _ = write!(out, "{v}");
            }
        }
    }
}

fn write_genotypes(
    record: &Record,
    header: &VcfHeader,
    site: &Site,
    out: &mut String,
    side: &mut SideRecord,
    cap: usize,
) -> Result<(), String> {
    use std::fmt::Write as _;
    let names = genotype_keys(&record.genotypes);
    if let Some(name) = names
        .iter()
        .find(|n| *n != "GT" && header.format(n).is_none())
    {
        return Err(format!(
            "Key {name} found in VariantContext field FORMAT at {}:{} but this key isn't defined \
             in the VCFHeader.  We require all VCFs to have complete VCF headers by default.",
            site.contig, site.start
        ));
    }
    out.push_str(&names.join(":"));
    let with_gt = names.first().is_some_and(|n| n == "GT");
    let others = if with_gt { &names[1..] } else { &names[..] };
    if record.genotypes.iter().any(|g| g.gq != -1) {
        side.gq_uncapped = record
            .genotypes
            .iter()
            .map(|g| (g.gq != -1).then_some(g.gq))
            .collect();
    }
    let mut values = String::new();
    let mut ends: Vec<usize> = Vec::with_capacity(others.len());
    for (sample, genotype) in record.genotypes.iter().enumerate() {
        out.push('\t');
        if with_gt {
            if genotype.alleles.is_empty() {
                side.ploidy_zero.push(sample);
                out.push('.');
            }
            let separator = if genotype.phased { '|' } else { '/' };
            for (i, allele) in genotype.alleles.iter().enumerate() {
                if i > 0 {
                    out.push(separator);
                }
                match allele {
                    Some(index) => {
                        let _ = write!(out, "{index}");
                    }
                    None => out.push('.'),
                }
            }
        }
        for (key, value) in &genotype.attributes {
            if let Some(values) = floats(value) {
                side.format_floats.push((key.clone(), sample, values));
            }
        }
        values.clear();
        ends.clear();
        for name in others {
            match name.as_str() {
                "AD" => push_ints(&mut values, genotype.ad.as_deref()),
                "PL" => push_ints(&mut values, genotype.pl.as_deref()),
                "FT" => values.push_str(genotype.filters.as_deref().unwrap_or("PASS")),
                "GQ" if genotype.gq != -1 => {
                    let _ = write!(values, "{}", genotype.gq.min(99));
                }
                "DP" if genotype.dp != -1 => {
                    let _ = write!(values, "{}", genotype.dp);
                }
                "GQ" | "DP" => values.push('.'),
                _ => match genotype.attributes.iter().find(|(k, _)| k == name) {
                    Some((_, value)) => push_typed(&mut values, value),
                    None => values.push('.'),
                },
            }
            ends.push(values.len());
            check_cap(out.len().saturating_add(values.len()), cap)?;
        }
        let mut kept = ends.len();
        while kept > 0 {
            let start = if kept > 1 { ends[kept - 2] } else { 0 };
            if !is_missing(&values[start..ends[kept - 1]]) {
                break;
            }
            kept -= 1;
        }
        let mut start = 0;
        for (i, &end) in ends[..kept].iter().enumerate() {
            if i > 0 || with_gt {
                out.push(':');
            }
            out.push_str(&values[start..end]);
            start = end;
        }
        check_cap(out.len(), cap)?;
    }
    Ok(())
}
