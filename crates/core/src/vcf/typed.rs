//! A record line read as htsjdk 5.0.0's `VCFCodec` reads it and fully
//! decoded as `VariantContext.fullyDecode` decodes it, into the record the
//! BCF writer encodes ([`crate::bcf::Vc`]).
//!
//! - `INFO` as `parseInfo` holds it (a key alone a flag or `.`, `FLAG=0`
//!   dropped, a list for a value with commas), then each value decoded by
//!   the type of its header line (the `##FORMAT` line of the `ID` first,
//!   then the `##INFO` line, as `getMetaDataForField` looks): `.` is
//!   `null`, an `Integer` a Java `int`, a `Float` `parseVcfDouble`, a
//!   `Flag` true. A value whose count differs from a fixed or per-allele
//!   `Number` fails (`Discordant field size`); a key with no line fails.
//! - The map order: the codec's `HashMap`, the builder's copy, the
//!   decoder's `HashMap(10)` and the builder's copy again, each iterating
//!   by bucket with ties in the order before ([`java::hash_map_order_sized`]).
//! - `FILTER` names in the order of `new HashSet<>(names)`.
//! - The genotypes decoded by the codec ([`super::encode_genotypes`]),
//!   their other keys decoded as `INFO` values are, the count left
//!   unchecked (lenient).
//!
//! A line read from a BCF carries its [`SideRecord`]: while the line
//! prints what the record held, the record's own floats, `QUAL`, key and
//! filter order and genotype block are taken in place of the printed
//! ones, as htsjdk writes the `VariantContext` its BCF codec decoded (no
//! `fullyDecode`, so no count check).

use super::encode::{Encoder, alternates, format_quality, format_vcf_double};
use super::encode_genotypes;
use super::full_header::{Count, ValueType, VcfHeader};
use super::site::{self, java_split, percent_decode, split_condensed};
use crate::bcf::{Filters, Genotype, Qual, SideRecord, Value, Vc, text_hash};
use crate::java;

/// An `INFO` value as `parseInfo` holds it.
enum Raw {
    /// `Boolean.TRUE`.
    Flag,
    Text(String),
    List(Vec<String>),
}

/// `tableSizeFor(ceil(size / 0.75))`: the table `putAll` sizes an empty
/// `HashMap` to.
fn copied_capacity(size: usize) -> usize {
    (size * 4).div_ceil(3)
}

/// Reorder `order` (keys by index into `hashes`) through `HashMap`s of the
/// given initial capacities, each filled in the iteration order of the
/// one before.
fn through_maps(hashes: &[i32], mut order: Vec<usize>, capacities: &[usize]) -> Vec<usize> {
    for &capacity in capacities {
        let in_order: Vec<i32> = order.iter().map(|&i| hashes[i]).collect();
        if let Some(next) = java::hash_map_order_sized(&in_order, capacity) {
            order = next.into_iter().map(|i| order[i]).collect();
        }
    }
    order
}

/// `parseInfo` of `text` under `input`, in the order each key first came,
/// the last value of a repeated key kept.
fn parse_info(text: &str, input: &VcfHeader, percent: bool) -> Vec<(String, Raw)> {
    let mut out: Vec<(String, Raw)> = Vec::new();
    if text == "." {
        return out;
    }
    let decode = |value: &str| {
        if percent {
            percent_decode(value)
        } else {
            value.to_owned()
        }
    };
    for entry in text.split(';') {
        let (key, value) = match entry.split_once('=') {
            Some((key, raw)) => {
                if raw.contains(',') {
                    (key, Raw::List(raw.split(',').map(decode).collect()))
                } else {
                    let value = decode(raw);
                    if value == "0" && input.info(key).is_some_and(|d| d.flag) {
                        continue;
                    }
                    let value = if value.is_empty() {
                        ".".to_owned()
                    } else {
                        value
                    };
                    (key, Raw::Text(value))
                }
            }
            None => match input.info(entry) {
                Some(definition) if !definition.flag => (entry, Raw::Text(".".to_owned())),
                _ => (entry, Raw::Flag),
            },
        };
        match out.iter_mut().find(|(k, _)| k == key) {
            Some(slot) => slot.1 = value,
            None => out.push((key.to_owned(), value)),
        }
    }
    out
}

/// The type and count `getMetaDataForField` finds for `field`: its
/// `##FORMAT` line, else its `##INFO` line.
fn metadata(header: &VcfHeader, field: &str) -> Result<(ValueType, Count, &'static str), String> {
    if let Some(d) = header.format(field) {
        return Ok((d.ty, d.count, "FORMAT"));
    }
    if let Some(d) = header.info(field) {
        return Ok((d.ty, d.count, "INFO"));
    }
    Err(format!(
        "Fully decoding VariantContext requires header line for all fields, but none was found \
         for {field}"
    ))
}

/// `decodeOne`.
fn decode_one(field: &str, text: &str, ty: ValueType, place: &str) -> Result<Value, String> {
    if text == "." {
        return Ok(Value::Null);
    }
    let failed = |name: &str| {
        format!("Could not decode field {field} with value {text} of declared type {name}")
    };
    match ty {
        ValueType::Character | ValueType::String => Ok(Value::Str(text.to_owned())),
        ValueType::Flag => {
            if text.eq_ignore_ascii_case("true") || text == "1" {
                Ok(Value::Flag)
            } else {
                Err(format!(
                    "VariantContext FLAG fields {field} cannot contain false values as seen at \
                     {place}"
                ))
            }
        }
        ValueType::Integer => java::parse_integer(text, 32)
            .map(|v| Value::Int(v as i32))
            .map_err(|_| failed("Integer")),
        ValueType::Float => super::encode_genotypes::vcf_double(text)
            .map(Value::Float)
            .map_err(|_| failed("Float")),
    }
}

/// `decodeValue`: a text with commas split as `String.split` splits it.
fn decode_value(field: &str, raw: &Raw, ty: ValueType, place: &str) -> Result<Value, String> {
    match raw {
        Raw::Flag => Ok(Value::Flag),
        Raw::Text(text) if text.contains(',') => Ok(Value::List(
            java_split(text, ',')
                .into_iter()
                .map(|piece| decode_one(field, piece, ty, place))
                .collect::<Result<_, _>>()?,
        )),
        Raw::Text(text) => decode_one(field, text, ty, place),
        Raw::List(items) => Ok(Value::List(
            items
                .iter()
                .map(|piece| decode_one(field, piece, ty, place))
                .collect::<Result<_, _>>()?,
        )),
    }
}

/// The text a value of `floats` prints as in a line from a BCF.
fn printed(floats: &[f32]) -> String {
    floats
        .iter()
        .map(|&f| format_vcf_double(f64::from(f)))
        .collect::<Vec<_>>()
        .join(",")
}

/// The record's floats in place of `value` when `text` is what they print.
fn stored_floats(value: Value, text: &str, floats: Option<&[f32]>) -> Value {
    let Some(floats) = floats else {
        return value;
    };
    if floats.is_empty() || printed(floats) != text {
        return value;
    }
    if floats.len() == 1 {
        Value::Float(f64::from(floats[0]))
    } else {
        Value::List(floats.iter().map(|&f| Value::Float(f64::from(f))).collect())
    }
}

fn raw_text(raw: &Raw) -> String {
    match raw {
        Raw::Flag => String::new(),
        Raw::Text(text) => text.clone(),
        Raw::List(items) => items.join(","),
    }
}

/// `true` when `a` and `b` hold the same names.
fn same_set(a: &[String], b: &[String]) -> bool {
    a.len() == b.len() && a.iter().all(|x| b.contains(x))
}

/// `parseInfo` then `fullyDecodeInfo` of the `INFO` column `text`: the
/// values in the map order of the decoded record. A line from a BCF
/// (`side`) is not checked against the header's counts, and its floats
/// are the record's while they print as the line does.
#[allow(clippy::too_many_arguments)]
fn decode_info(
    header: &VcfHeader,
    input: &VcfHeader,
    percent: bool,
    text: &str,
    side: Option<&SideRecord>,
    place: &str,
    alleles: usize,
    max_ploidy: usize,
) -> Result<Vec<(String, Value)>, String> {
    let entries = parse_info(text, input, percent);
    let hashes: Vec<i32> = entries
        .iter()
        .map(|(k, _)| java::string_hash_code(k))
        .collect();
    let size = entries.len();
    let copied = copied_capacity(size);
    // The codec's `HashMap`, the builder's copy (the order decoded in),
    // then the decoder's `HashMap(10)` and the builder's copy.
    let decoded = through_maps(&hashes, (0..size).collect(), &[16, copied]);
    let order = through_maps(&hashes, decoded.clone(), &[16, copied]);
    let mut values: Vec<Option<Value>> = (0..size).map(|_| None).collect();
    for &i in &decoded {
        let (key, raw) = &entries[i];
        let value = match side.filter(|s| !s.checked_info) {
            Some(_) => {
                let ty = metadata(header, key).map_or(ValueType::String, |(ty, _, _)| ty);
                decode_value(key, raw, ty, place)?
            }
            None => {
                let (ty, count, kind) = metadata(header, key)?;
                let value = decode_value(key, raw, ty, place)?;
                if value != Value::Null && count != Count::Unbounded && ty != ValueType::Flag {
                    let observed = match &value {
                        Value::List(items) => items.len(),
                        _ => 1,
                    } as i64;
                    let expected = count.values(alleles, max_ploidy);
                    if observed != expected {
                        let line = header.compound_line_text(kind, key).unwrap_or_default();
                        return Err(format!(
                            "Your input file has a malformed header: Discordant field size \
                             detected for field {key} at {place}.  Field had {observed} values \
                             but the header says this should have {expected} values based on \
                             header record {line}"
                        ));
                    }
                }
                value
            }
        };
        let floats = side.and_then(|s| {
            s.info_floats
                .iter()
                .find(|(k, _)| k == key)
                .map(|(_, v)| v.as_slice())
        });
        values[i] = Some(stored_floats(value, &raw_text(raw), floats));
    }
    Ok(order
        .iter()
        .map(|&i| {
            (
                entries[i].0.clone(),
                values[i].take().unwrap_or(Value::Null),
            )
        })
        .collect())
}

/// The `INFO` map of a record a tool edited after the BCF codec decoded
/// it: the codec's map ([`SideRecord::info`] through its `HashMap(n)` and
/// the builder's copy), then `new HashMap<>(attributes)` of it, a key the
/// edit dropped left out, then each key the edit added put in the order
/// the line holds them (`VariantContextBuilder.attribute` copies the map
/// once, then puts; a copy of an empty map starts at 16 slots). A key
/// the edit added under a `Number=1` `String` line holds the one `String`
/// the tool put, commas and all (`LiftoverVcf`'s `AttemptedAlleles`).
fn edited_order(
    header: &VcfHeader,
    side: &SideRecord,
    decoded: Vec<(String, Value)>,
) -> Vec<(String, Value)> {
    let stored: Vec<i32> = side
        .info
        .iter()
        .map(|(k, _)| java::string_hash_code(k))
        .collect();
    let size = stored.len();
    let codec = through_maps(
        &stored,
        (0..size).collect(),
        &[size.max(1), copied_capacity(size)],
    );
    let mut values: Vec<Option<(String, Value)>> = decoded.into_iter().map(Some).collect();
    let mut sequence: Vec<(String, Value)> = Vec::with_capacity(values.len());
    for i in codec {
        let key = &side.info[i].0;
        if let Some(at) = values
            .iter()
            .position(|v| v.as_ref().is_some_and(|(k, _)| k == key))
        {
            sequence.extend(values[at].take());
        }
    }
    let kept = sequence.len();
    sequence.extend(values.into_iter().flatten().map(|(key, value)| {
        let single = matches!(
            metadata(header, &key),
            Ok((ValueType::String, Count::Fixed(1), _))
        );
        match value {
            Value::List(items) if single && items.iter().all(|v| matches!(v, Value::Str(_))) => {
                let text: Vec<String> = items
                    .into_iter()
                    .map(|v| match v {
                        Value::Str(t) => t,
                        _ => String::new(),
                    })
                    .collect();
                (key, Value::Str(text.join(",")))
            }
            value => (key, value),
        }
    }));
    if kept == sequence.len() {
        return sequence;
    }
    let hashes: Vec<i32> = sequence
        .iter()
        .map(|(k, _)| java::string_hash_code(k))
        .collect();
    // `new HashMap<>(empty)` sizes no table: the first put makes 16 slots.
    let capacity = if kept == 0 { 16 } else { copied_capacity(kept) };
    let order = through_maps(&hashes, (0..sequence.len()).collect(), &[capacity]);
    let mut slots: Vec<Option<(String, Value)>> = sequence.into_iter().map(Some).collect();
    order.into_iter().filter_map(|i| slots[i].take()).collect()
}

/// The record `line` gives the BCF writer under `header`, the header it is
/// written under, read by `encoder`'s rules; `None` for a line that starts
/// with `#`.
pub(crate) fn typed_record<'s>(
    encoder: &Encoder,
    header: &VcfHeader,
    line: &str,
    side: Option<&'s SideRecord>,
) -> Result<Option<Vc<'s>>, String> {
    let rules = encoder.rules();
    let Some((site, allele_count, genotype_text)) = site::parse_fixed(line, rules)? else {
        return Ok(None);
    };
    let input = encoder.input(header);
    let early = if rules.eager_genotypes {
        Some(encode_genotypes::decode(
            input,
            genotype_text,
            allele_count,
            &site,
        )?)
    } else {
        None
    };
    let max = if rules.samples > 0 { 9 } else { 8 };
    let parts = split_condensed(line, max);
    let place = format!("{}:{}", site.contig, site.start);

    let qual = match site::log10_p_error(parts[5])? {
        None => Qual::Missing,
        Some(log10) => {
            let phred = log10 * -10.0;
            match side.and_then(|s| s.qual) {
                Some(bits)
                    if format_quality(f64::from(f32::from_bits(bits)) / -10.0 * -10.0 + 0.0)
                        == parts[5] =>
                {
                    Qual::Bits(bits)
                }
                _ => Qual::Phred(phred),
            }
        }
    };

    let filters = match parts[6] {
        "." => Filters::Unfiltered,
        "PASS" => Filters::Pass,
        text => {
            let listed: Vec<&str> = if text.contains(';') {
                java_split(text, ';')
            } else {
                vec![text]
            };
            let mut names: Vec<String> = Vec::new();
            for name in &listed {
                if !names.iter().any(|n| n == name) {
                    names.push((*name).to_owned());
                }
            }
            if names.is_empty() {
                Filters::Pass
            } else {
                match side {
                    Some(side) if same_set(&side.filter_order, &names) => {
                        let mut stored: Vec<String> = Vec::new();
                        for name in &side.filter_order {
                            if !stored.contains(name) {
                                stored.push(name.clone());
                            }
                        }
                        Filters::Names(stored)
                    }
                    _ => {
                        // `new HashSet<>(list)`: `HashMap.newHashMap(max(size, 12))`.
                        let hashes: Vec<i32> =
                            names.iter().map(|n| java::string_hash_code(n)).collect();
                        let capacity = copied_capacity(listed.len().max(12));
                        let order = through_maps(&hashes, (0..names.len()).collect(), &[capacity]);
                        Filters::Names(order.into_iter().map(|i| names[i].clone()).collect())
                    }
                }
            }
        }
    };

    let owned = match early {
        Some(decoding) => Some(decoding.owned()),
        None if max == 9 => {
            Some(encode_genotypes::decode(input, genotype_text, allele_count, &site)?.owned())
        }
        None => None,
    };
    // A sample the BCF held with no alleles prints `.`, ploidy 1.
    let ploidy_zero = |column: usize| side.is_some_and(|s| s.ploidy_zero.contains(&column));
    let max_ploidy = match owned
        .iter()
        .flatten()
        .enumerate()
        .map(|(column, g)| {
            if ploidy_zero(column) {
                0
            } else {
                g.alleles.len()
            }
        })
        .max()
    {
        None | Some(0) => 2,
        Some(p) => p,
    };

    let stored = side.filter(|s| s.info_hash == text_hash(parts[7]));
    let info = match stored {
        Some(side) => {
            // The `VariantContext` the BCF codec made: its `HashMap(n)` of
            // the keys in stored order, then the builder's copy.
            let hashes: Vec<i32> = side
                .info
                .iter()
                .map(|(k, _)| java::string_hash_code(k))
                .collect();
            let size = hashes.len();
            through_maps(
                &hashes,
                (0..size).collect(),
                &[size.max(1), copied_capacity(size)],
            )
            .into_iter()
            .map(|i| side.info[i].clone())
            .collect()
        }
        None => {
            let decoded = decode_info(
                header,
                input,
                rules.percent_decoded,
                parts[7],
                side,
                &place,
                allele_count,
                max_ploidy,
            )?;
            match side.filter(|s| !s.checked_info) {
                Some(side) => edited_order(header, side, decoded),
                None => decoded,
            }
        }
    };

    let mut genotypes: Vec<Genotype> = Vec::new();
    for (column, g) in owned.into_iter().flatten().enumerate() {
        let mut attributes = Vec::with_capacity(g.attributes.len());
        for (key, text) in &g.attributes {
            let (ty, _, _) = metadata(header, key)?;
            let value = decode_value(key, &Raw::Text(text.clone()), ty, &place)?;
            let floats = side.and_then(|s| {
                s.format_floats
                    .iter()
                    .find(|(k, c, _)| k == key && *c == column)
                    .map(|(_, _, v)| v.as_slice())
            });
            attributes.push((key.clone(), stored_floats(value, text, floats)));
        }
        let mut alleles = g.alleles;
        if ploidy_zero(column) && alleles == [None] {
            alleles.clear();
        }
        genotypes.push(Genotype {
            alleles,
            phased: g.phased,
            gq: g.gq.unwrap_or(-1),
            dp: g.dp.unwrap_or(-1),
            ad: g.ad,
            pl: g.pl,
            filters: g.filters,
            attributes,
        });
    }

    let raw = side
        .and_then(|s| s.raw_genotypes.as_ref())
        .filter(|raw| max == 9 && raw.text_hash == text_hash(genotype_text));

    let mut alleles = vec![parts[3].to_uppercase()];
    alleles.extend(alternates(parts[4]));
    Ok(Some(Vc {
        contig: site.contig.clone(),
        start: site.start,
        end: site.end,
        qual,
        id: parts[2].to_owned(),
        alleles,
        filters,
        info,
        samples: input.samples().to_vec(),
        genotypes,
        raw,
        genotype_error: side.and_then(|s| s.genotype_error.as_deref()),
    }))
}
