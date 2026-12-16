//! A record line read as htsjdk 5.0.0's `VCFCodec` reads it and written
//! again as its `VCFEncoder` writes it (`VCFWriter.add`), one line at a
//! time.
//!
//! The line is first checked as [`super::site::parse_line`] checks it, so
//! a line the codec refuses is refused here with the codec's reason. Then:
//!
//! - `CHROM` and `ID` as given; `POS` as a Java `int` prints (`+10` and
//!   `010` print `10`).
//! - `REF` upper-cased; each `ALT` upper-cased unless symbolic, a `.`
//!   dropped, trailing empty ones dropped, `.` when none is left.
//! - `QUAL` from `log10PError` (`QUAL / -10`): missing prints `.`, any
//!   other value `String.format("%.2f")` of `log10PError * -10` with a
//!   trailing `.00` cut (`30.0` prints `30`, `12.345` prints `12.35`).
//!   Java rounds half up on the shortest decimal form of the double. A
//!   `QUAL` of `-0` prints `0`, as Picard 3.5.0 writes it.
//! - `FILTER`: `.` and `PASS` as given; names split on `;`, each once,
//!   sorted (`String.compareTo`) and joined by `;`. A name with no
//!   `##FILTER` line fails.
//! - `INFO`: `.` stays. Each `;` entry is `KEY=VALUE` or a key alone; a
//!   key alone is a flag when its `##INFO` line declares one or none, else
//!   it gets the value `.`; an empty value is `.`; `FLAG=0` for a declared
//!   flag is dropped; a later entry of a key replaces an earlier one. The
//!   keys print in sorted order, a key whose `Number` is 0 without its
//!   value. A key with no
//!   `##INFO` line fails (a `FILTER` or `FORMAT` key too) unless
//!   [`Encoder::allow_missing_fields`] is set. From VCF 4.3 each value is percent-decoded.
//! - `FORMAT` and the samples are written as they were read
//!   (`LazyGenotypesContext`), unless the header's sample names are not in
//!   sorted order: then the codec decodes them and the encoder writes them
//!   anew ([`super::encode_genotypes`]).

use std::collections::BTreeMap;
use std::sync::Arc;

use super::full_header::{Count, VcfHeader, java_compare};
use super::site::{self, Rules, java_split, percent_decode, split_condensed};
use super::{Site, VariantType, encode_genotypes};

/// One record line in, one record line out.
#[derive(Clone, Debug)]
pub struct Encoder {
    /// The decode rules of the header the lines are read under.
    rules: Rules,
    /// That header when it is not the one the lines are written under
    /// ([`Encoder::new_for`]): its `##INFO` lines rule what the codec
    /// reads (the `FLAG=0` drop, a key alone).
    input: Option<Arc<VcfHeader>>,
    /// `Options.ALLOW_MISSING_FIELDS_IN_HEADER`: an `INFO`, `FILTER` or
    /// `FORMAT` key the header lacks is written as read.
    allow_missing: bool,
    /// Decoded genotypes written in this order of the columns read
    /// ([`Encoder::reorder`]).
    picks: Option<Arc<[usize]>>,
}

/// The keys of one record that `FixVcfHeader` looks up in a header: the
/// filter names, the `INFO` keys and the extended `FORMAT` keys, as the
/// codec reads them ([`Encoder::keys`]).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct RecordKeys {
    pub filters: Vec<String>,
    pub info: Vec<String>,
    pub format: Vec<String>,
}

/// A key of the INFO map, ordered as Java's `TreeMap<String, _>` orders it.
#[derive(Clone, Debug, PartialEq, Eq)]
struct JavaKey(String);

impl PartialOrd for JavaKey {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for JavaKey {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        java_compare(&self.0, &other.0)
    }
}

/// An INFO value as `parseInfo` holds it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum InfoValue {
    /// A key alone, read as a flag (`Boolean.TRUE`).
    Flag,
    /// The value as read, `.` for an empty one; a list keeps its commas.
    Text(String),
}

/// The INFO attributes of a record as `AbstractVCFCodec.parseInfo` reads
/// them, keys in Java's `TreeMap` order; empty for `.`.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct InfoMap(BTreeMap<JavaKey, InfoValue>);

impl InfoMap {
    pub fn get(&self, key: &str) -> Option<&InfoValue> {
        self.0.get(&JavaKey(key.to_owned()))
    }

    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// `Map.put`: `value` under `key`, in place of any value it had.
    pub fn insert(&mut self, key: &str, value: InfoValue) {
        self.0.insert(JavaKey(key.to_owned()), value);
    }

    /// `Map.remove`.
    pub fn remove(&mut self, key: &str) {
        self.0.remove(&JavaKey(key.to_owned()));
    }

    /// The keys and values in written order.
    pub fn iter(&self) -> impl Iterator<Item = (&str, &InfoValue)> {
        self.0
            .iter()
            .map(|(JavaKey(key), value)| (key.as_str(), value))
    }
}

/// `parseInfo` of the `INFO` column `text` under `header`, the header the
/// line is read under: each `;` entry is `KEY=VALUE` or a key alone; a key
/// alone is a flag when its `##INFO` line declares one or none, else it
/// gets the value `.`; an empty value is `.`; `FLAG=0` for a declared
/// flag is dropped; a later entry of a key replaces an earlier one. With
/// `percent` (VCF 4.3 or later) each value is percent-decoded.
pub fn parse_info(text: &str, header: &VcfHeader, percent: bool) -> InfoMap {
    let mut map = BTreeMap::new();
    if text == "." {
        return InfoMap(map);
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
                let value = if raw.contains(',') {
                    raw.split(',').map(decode).collect::<Vec<_>>().join(",")
                } else {
                    let value = decode(raw);
                    if value == "0" && header.info(key).is_some_and(|d| d.flag) {
                        continue;
                    }
                    value
                };
                let value = if value.is_empty() {
                    ".".to_owned()
                } else {
                    value
                };
                (key, InfoValue::Text(value))
            }
            None => match header.info(entry) {
                Some(definition) if !definition.flag => (entry, InfoValue::Text(".".to_owned())),
                _ => (entry, InfoValue::Flag),
            },
        };
        map.insert(JavaKey(key.to_owned()), value);
    }
    InfoMap(map)
}

/// `VCFEncoder.writeInfoString` of `info` under `header`, the header the
/// line is written under: `.` for none, else the keys in order, a key
/// whose `Number` is 0 without its value; a key `header` lacks fails
/// unless `allow_missing`.
pub fn write_info(
    info: &InfoMap,
    header: &VcfHeader,
    site: &Site,
    allow_missing: bool,
    out: &mut String,
) -> Result<(), String> {
    if info.is_empty() {
        out.push('.');
        return Ok(());
    }
    for (i, (key, value)) in info.iter().enumerate() {
        let definition = header.info(key);
        if definition.is_none() && !allow_missing {
            return Err(missing_from_header(key, "INFO", site));
        }
        if i > 0 {
            out.push(';');
        }
        out.push_str(key);
        if let InfoValue::Text(value) = value
            && !value.is_empty()
            && definition.is_none_or(|d| d.count != Count::Fixed(0))
        {
            out.push('=');
            out.push_str(value);
        }
    }
    Ok(())
}

/// `VCFEncoder.fieldIsMissingFromHeaderError`.
fn missing_from_header(key: &str, field: &str, site: &Site) -> String {
    format!(
        "Key {key} found in VariantContext field {field} at {}:{} but this key isn't defined in \
         the VCFHeader.  We require all VCFs to have complete VCF headers by default.",
        site.contig, site.start
    )
}

/// The columns `CHROM` to `QUAL` of the record whose columns are `parts`,
/// as `VCFEncoder` writes them, each followed by a tab: `POS` as a Java
/// `int` prints, `REF` upper case, the kept alternates, `QUAL` from
/// `log10PError`.
pub fn write_site_columns(parts: &[&str], site: &Site, out: &mut String) -> Result<(), String> {
    out.push_str(parts[0]);
    out.push('\t');
    out.push_str(&site.start.to_string());
    out.push('\t');
    out.push_str(parts[2]);
    out.push('\t');
    out.push_str(&parts[3].to_ascii_uppercase());
    out.push('\t');
    let alternates = alternates(parts[4]);
    if alternates.is_empty() {
        out.push('.');
    } else {
        out.push_str(&alternates.join(","));
    }
    out.push('\t');
    match site::log10_p_error(parts[5])? {
        None => out.push('.'),
        // `-0.0 + 0.0` is `0.0`: a `QUAL` of `-0` prints `0`.
        Some(log10) => out.push_str(&format_quality(log10 * -10.0 + 0.0)),
    }
    out.push('\t');
    Ok(())
}

impl Encoder {
    pub fn new(header: &VcfHeader) -> Self {
        Self {
            rules: Rules::of(header.site()),
            input: None,
            allow_missing: false,
            picks: None,
        }
    }

    /// An encoder of lines read under `input` and written under `output`
    /// (the header [`Encoder::encode`] is then given): the codec's lookups
    /// (the decode rules, the `##INFO` lines that make a key alone a flag
    /// or drop `FLAG=0`, the sample count and version the genotypes are
    /// decoded by) come from `input`; the writer's (a key the header
    /// lacks, `Number=0`, the `FILTER` and `FORMAT` keys) from `output`.
    /// `new_for(h, h)` is `new(h)`.
    pub fn new_for(input: &VcfHeader, output: &VcfHeader) -> Self {
        // One header for both needs no copy: `encode` is given it.
        let same = std::ptr::eq(input, output);
        Self {
            rules: Rules::of(input.site()),
            input: (!same).then(|| Arc::new(input.clone())),
            allow_missing: false,
            picks: None,
        }
    }

    /// Write decoded genotypes in the order of `picks`: column `i` takes
    /// the genotype read in column `picks[i]`. Text that is not decoded
    /// (the input's samples in sorted order) goes through as read, as
    /// htsjdk's lazy genotypes do.
    pub fn reorder(&mut self, picks: Vec<usize>) {
        self.picks = Some(picks.into());
    }

    /// The keys of `line` read under `header`, the header of this
    /// encoder's rules; `None` for a line that starts with `#`. Every
    /// genotype is decoded, as `VariantContext.getGenotypes` decodes them,
    /// so a bad one fails here.
    pub fn keys(&self, header: &VcfHeader, line: &str) -> Result<Option<RecordKeys>, String> {
        let Some((site, allele_count, genotype_text)) = site::parse_fixed(line, &self.rules)?
        else {
            return Ok(None);
        };
        let max = if self.rules.samples > 0 { 9 } else { 8 };
        let parts = split_condensed(line, max);
        let mut keys = RecordKeys::default();
        if !matches!(parts[6], "." | "PASS") {
            for name in java_split(parts[6], ';') {
                if !keys.filters.iter().any(|f| f == name) {
                    keys.filters.push(name.to_owned());
                }
            }
        }
        let info = parse_info(parts[7], header, self.rules.percent_decoded);
        keys.info = info.iter().map(|(key, _)| key.to_owned()).collect();
        if max == 9 {
            keys.format = encode_genotypes::extended_keys(
                genotype_text,
                header.samples().len(),
                allele_count,
                header.minor() >= 3,
                &site,
            )?;
        }
        Ok(Some(keys))
    }

    /// Write a key the header lacks as read in place of failing
    /// (`Options.ALLOW_MISSING_FIELDS_IN_HEADER`, which Picard sets for
    /// every VCF writer that keeps its default options when
    /// `VALIDATION_STRINGENCY` is not `STRICT`).
    pub fn allow_missing_fields(&mut self, allow: bool) {
        self.allow_missing = allow;
    }

    /// True when a key the header lacks is written as read.
    pub fn allows_missing_fields(&self) -> bool {
        self.allow_missing
    }

    /// The rules the lines are read by.
    pub(super) fn rules(&self) -> &Rules {
        &self.rules
    }

    /// The header the lines are read under: the input of
    /// [`Encoder::new_for`], else `output`.
    pub(super) fn input<'h>(&'h self, output: &'h VcfHeader) -> &'h VcfHeader {
        self.input.as_deref().unwrap_or(output)
    }

    /// Append the encoded form of `line` (no line end) to `out` under
    /// `header`, the header it is written under; `None` for a line that
    /// starts with `#`, which the codec skips.
    pub fn encode(
        &self,
        header: &VcfHeader,
        line: &str,
        out: &mut String,
    ) -> Result<Option<Site>, String> {
        let Some((site, allele_count, genotype_text)) = site::parse_fixed(line, &self.rules)?
        else {
            return Ok(None);
        };
        let input = self.input.as_deref().unwrap_or(header);
        // htsjdk decodes the genotypes as it reads the record, so their
        // errors come before the encoder's.
        let decoded = if self.rules.eager_genotypes {
            Some(encode_genotypes::decode(
                input,
                genotype_text,
                allele_count,
                &site,
            )?)
        } else {
            None
        };
        let max = if self.rules.samples > 0 { 9 } else { 8 };
        let parts = split_condensed(line, max);
        write_site_columns(&parts, &site, out)?;
        out.push_str(&filters(parts[6], header, &site, self.allow_missing)?);
        out.push('\t');
        let info = parse_info(parts[7], input, self.rules.percent_decoded);
        write_info(&info, header, &site, self.allow_missing, out)?;
        if max == 9 {
            out.push('\t');
            match decoded {
                Some(decoded) => match &self.picks {
                    Some(picks) => encode_genotypes::write_decoded_picked(
                        header,
                        decoded,
                        picks,
                        &site,
                        self.allow_missing,
                        out,
                    )?,
                    None => encode_genotypes::write_decoded(
                        header,
                        &decoded,
                        &site,
                        self.allow_missing,
                        out,
                    )?,
                },
                None => out.push_str(parts[8]),
            }
        } else if !header.samples().is_empty() {
            // A record of a file with no samples under a header with some
            // (`MergeVcfs`): `VCFEncoder` writes `GT` and a no-call of
            // ploidy 2 per sample, "in case all samples are no-calls".
            out.push_str("\tGT");
            for _ in header.samples() {
                out.push_str("\t./.");
            }
        }
        Ok(Some(site))
    }

    /// Read `line` as the codec reads it, its errors included, and give the
    /// record's `VariantContext.getType`; `None` for a line that starts
    /// with `#`. Nothing is encoded (`SplitVcfs` picks a writer by it).
    pub fn read_type(&self, line: &str) -> Result<Option<VariantType>, String> {
        if site::parse_line(line, &self.rules)?.is_none() {
            return Ok(None);
        }
        let parts = split_condensed(line, 6);
        Ok(Some(site::kind_of(&parts[3].to_uppercase(), parts[4])))
    }
}

/// The alternates `parseAlleles` keeps, as `Allele.getDisplayString`
/// prints them.
pub(super) fn alternates(text: &str) -> Vec<String> {
    let alts = if text.contains(',') {
        java_split(text, ',')
    } else {
        vec![text]
    };
    alts.into_iter()
        .filter(|alt| *alt != ".")
        .map(|alt| {
            if site::is_symbolic(alt.as_bytes()) {
                alt.to_owned()
            } else {
                alt.to_ascii_uppercase()
            }
        })
        .collect()
}

/// `VCFEncoder.getFilterString` over the codec's filters.
fn filters(
    text: &str,
    header: &VcfHeader,
    site: &Site,
    allow_missing: bool,
) -> Result<String, String> {
    if matches!(text, "." | "PASS") {
        return Ok(text.to_owned());
    }
    let mut out = String::new();
    write_filters(
        &java_split(text, ';'),
        header,
        site,
        allow_missing,
        &mut out,
    )?;
    Ok(out)
}

/// `VCFEncoder.getFilterString` of a filtered record whose filter names
/// are `names`: each once, sorted (`String.compareTo`) and joined by `;`;
/// `PASS` for none. A name `header` lacks fails unless `allow_missing`.
pub fn write_filters(
    names: &[&str],
    header: &VcfHeader,
    site: &Site,
    allow_missing: bool,
    out: &mut String,
) -> Result<(), String> {
    let mut names: Vec<&str> = names.to_vec();
    names.sort_by(|a, b| java_compare(a, b));
    names.dedup();
    if names.is_empty() {
        out.push_str("PASS");
        return Ok(());
    }
    if let Some(missing) = names
        .iter()
        .find(|name| !allow_missing && !header.has_filter(name))
    {
        return Err(missing_from_header(missing, "FILTER", site));
    }
    out.push_str(&names.join(";"));
    Ok(())
}

/// `VCFEncoder.formatQualValue`: `String.format(Locale.US, "%.2f", q)`
/// with a trailing `.00` cut.
pub fn format_quality(quality: f64) -> String {
    let text = format_fixed2(quality);
    match text.strip_suffix(".00") {
        Some(cut) => cut.to_owned(),
        None => text,
    }
}

/// Java's `%.2f`: the shortest decimal digits of the double rounded half
/// up at the second decimal (`FormattedFloatingDecimal.applyPrecision`
/// looks at the first digit dropped).
pub fn format_fixed2(value: f64) -> String {
    format_fixed(value, 2)
}

/// `NaN` and the infinities as Java's `Formatter` prints them.
fn non_finite(value: f64) -> Option<String> {
    if value.is_nan() {
        return Some("NaN".to_owned());
    }
    if value.is_infinite() {
        return Some(if value > 0.0 { "Infinity" } else { "-Infinity" }.to_owned());
    }
    None
}

/// The shortest decimal digits of `|value|` and the exponent of the first,
/// as `Double.toString` finds them: `0.0625` is `[6, 2, 5]` and `-2`.
fn shortest_digits(value: f64) -> (Vec<u8>, i64) {
    let scientific = format!("{:e}", value.abs());
    let (mantissa, exponent) = scientific.split_once('e').unwrap_or((&scientific, "0"));
    let digits = mantissa
        .bytes()
        .filter(u8::is_ascii_digit)
        .map(|b| b - b'0')
        .collect();
    (digits, exponent.parse().unwrap_or(0))
}

/// Add one at the last of `kept`, carrying; true when the carry runs out
/// past the first digit (a `1` is then put in front).
fn round_up(kept: &mut Vec<u8>) -> bool {
    for digit in kept.iter_mut().rev() {
        if *digit == 9 {
            *digit = 0;
        } else {
            *digit += 1;
            return false;
        }
    }
    kept.insert(0, 1);
    true
}

/// `VCFEncoder.formatVCFDouble`: `%.3e` under 0.01 (`0.00` for a value
/// whose magnitude is under 1e-20), `%.3f` under 1, else `%.2f`.
pub fn format_vcf_double(value: f64) -> String {
    if value < 1.0 {
        if value < 0.01 {
            if value.abs() >= 1e-20 {
                format_scientific3(value)
            } else {
                "0.00".to_owned()
            }
        } else {
            format_fixed(value, 3)
        }
    } else {
        format_fixed(value, 2)
    }
}

/// Java's `%.3e`: four significant digits of the shortest decimal form,
/// rounded half up, then `e`, the exponent's sign and at least two digits.
fn format_scientific3(value: f64) -> String {
    if let Some(text) = non_finite(value) {
        return text;
    }
    let (digits, mut exponent) = shortest_digits(value);
    let mut kept: Vec<u8> = digits.iter().take(4).copied().collect();
    kept.resize(4, 0);
    if digits.get(4).is_some_and(|&d| d >= 5) && round_up(&mut kept) {
        kept.truncate(4);
        exponent += 1;
    }
    let mut out = String::with_capacity(11);
    if value.is_sign_negative() {
        out.push('-');
    }
    out.push(char::from(b'0' + kept[0]));
    out.push('.');
    out.extend(kept[1..].iter().map(|d| char::from(b'0' + d)));
    out.push('e');
    out.push(if exponent < 0 { '-' } else { '+' });
    out.push_str(&format!("{:02}", exponent.abs()));
    out
}

/// Java's `%.Nf` for `decimals` N: the shortest decimal digits of the
/// double rounded half up at the last decimal kept.
pub fn format_fixed(value: f64, decimals: usize) -> String {
    if let Some(text) = non_finite(value) {
        return text;
    }
    let (digits, exponent) = shortest_digits(value);
    // The digits before the point of `value * 10^decimals`.
    let whole = exponent + 1 + decimals as i64;
    let mut kept: Vec<u8> = if whole <= 0 {
        Vec::new()
    } else {
        let whole = whole as usize;
        let mut kept: Vec<u8> = digits.iter().take(whole).copied().collect();
        kept.resize(whole, 0);
        kept
    };
    let next = if whole < 0 {
        None
    } else {
        digits.get(whole as usize).copied()
    };
    if next.is_some_and(|d| d >= 5) {
        round_up(&mut kept);
    }
    while kept.len() < decimals + 1 {
        kept.insert(0, 0);
    }
    while kept.len() > decimals + 1 && kept[0] == 0 {
        kept.remove(0);
    }
    let split = kept.len() - decimals;
    let mut out = String::with_capacity(kept.len() + 2);
    if value.is_sign_negative() {
        out.push('-');
    }
    out.extend(kept[..split].iter().map(|d| char::from(b'0' + d)));
    out.push('.');
    out.extend(kept[split..].iter().map(|d| char::from(b'0' + d)));
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vcf_doubles_print_as_the_encoder_prints_them() {
        let cases = [
            (0.0, "0.00"),
            (1.0, "1.00"),
            (0.5, "0.500"),
            (1.0 / 3.0, "0.333"),
            (2.0 / 3.0, "0.667"),
            (0.005, "5.000e-03"),
            (0.0049995, "5.000e-03"),
            (0.00012345, "1.235e-04"),
            (0.01, "0.010"),
            (1e-21, "0.00"),
            (1e-20, "1.000e-20"),
            (2.5, "2.50"),
            (0.9995, "1.000"),
        ];
        for (value, expected) in cases {
            assert_eq!(format_vcf_double(value), expected, "{value}");
        }
    }

    #[test]
    fn qualities_print_as_java_formats_them() {
        let cases = [
            (30.0, "30"),
            (12.345, "12.35"),
            (0.001, "0"),
            (100.0, "100"),
            (1_000_000.5, "1000000.50"),
            (45.678, "45.68"),
            (30.5, "30.50"),
            (1.005, "1.01"),
            (2.675, "2.68"),
            (0.005, "0.01"),
            (0.004, "0"),
            (9.995, "10"),
            (99.999, "100"),
            (-0.0, "-0"),
            (f64::INFINITY, "Infinity"),
            (f64::NAN, "NaN"),
            (1e20, "100000000000000000000"),
        ];
        for (value, expected) in cases {
            assert_eq!(format_quality(value), expected, "{value}");
        }
    }

    #[test]
    fn vcf_doubles_print_as_format_vcf_double_prints_them() {
        let cases = [
            (0.0, "0.00"),
            (0.5, "0.500"),
            (0.25, "0.250"),
            (1.0 / 3.0, "0.333"),
            (2.0 / 3.0, "0.667"),
            (1.0 / 6.0, "0.167"),
            (0.0625, "0.063"),
            (0.01, "0.010"),
            (0.005, "5.000e-03"),
            (0.0005, "5.000e-04"),
            (1.0 / 2000.0, "5.000e-04"),
            (0.009_999_96, "1.000e-02"),
            (1e-21, "0.00"),
            (1.0, "1.00"),
            (2.5, "2.50"),
            (0.999_9, "1.000"),
            (123.456, "123.46"),
        ];
        for (value, expected) in cases {
            assert_eq!(format_vcf_double(value), expected, "{value}");
        }
        assert_eq!(format_fixed(0.0625, 3), "0.063");
        assert_eq!(format_fixed(2.675, 2), format_fixed2(2.675));
    }

    fn header(meta: &str, samples: &str) -> VcfHeader {
        let text = format!(
            "##fileformat=VCFv4.2\n{meta}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO{samples}\n"
        );
        VcfHeader::read(&mut text.as_bytes()).expect("a header")
    }

    fn encode(header: &VcfHeader, line: &str) -> Result<String, String> {
        let mut out = String::new();
        Encoder::new(header).encode(header, line, &mut out)?;
        Ok(out)
    }

    /// Every record of calls3 (samples sorted: genotypes as read) and of
    /// the writer's corner file (samples out of order: genotypes decoded)
    /// encodes the same through `new_for(h, h)` as through `new(h)`.
    #[test]
    fn encoder_new_for_equals_new_on_one_header() {
        let data = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data");
        for name in ["vcf_writer/calls.vcf", "vcf_writer/corners.vcf"] {
            let mut lines = crate::vcf::VcfLines::open(&data.join(name)).expect("opens");
            let header = lines.header().clone();
            let one = Encoder::new(&header);
            // A copy, so the encoder holds the input header of its own.
            let output = header.clone();
            let two = Encoder::new_for(&header, &output);
            let mut line = String::new();
            let mut count = 0;
            while lines.next_line(&mut line).expect("reads") {
                let (mut a, mut b) = (String::new(), String::new());
                let first = one.encode(&header, &line, &mut a);
                let second = two.encode(&output, &line, &mut b);
                assert_eq!(first, second, "{name}: {line}");
                assert_eq!(a, b, "{name}: {line}");
                count += 1;
            }
            assert!(count > 10, "{name}: {count} records");
        }
    }

    /// Decode lookups come from the input header, write lookups from the
    /// output header (FixVcfHeader's probe: a key alone that the input
    /// does not declare stays a flag though the output declares a string).
    #[test]
    fn new_for_decodes_by_the_input_and_writes_by_the_output() {
        let input = header(
            "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n",
            "\tFORMAT\tS1",
        );
        let output = header(
            "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
             ##INFO=<ID=FLG,Number=.,Type=String,Description=\"f\">\n\
             ##INFO=<ID=NEWK,Number=.,Type=String,Description=\"n\">\n",
            "\tFORMAT\tS1",
        );
        let line = "c1\t5\t.\tA\tC\t.\t.\tDP=10;NEWK=3;FLG\tGT\t0/1";
        let mut out = String::new();
        Encoder::new_for(&input, &output)
            .encode(&output, line, &mut out)
            .expect("encodes");
        assert_eq!(out, "c1\t5\t.\tA\tC\t.\t.\tDP=10;FLG;NEWK=3\tGT\t0/1");
        // One header for both gives the key alone the value `.`.
        assert_eq!(
            encode(&output, line).as_deref(),
            Ok("c1\t5\t.\tA\tC\t.\t.\tDP=10;FLG=.;NEWK=3\tGT\t0/1")
        );
        // A key the output lacks fails, though the input decoded it.
        let mut out = String::new();
        let missing = Encoder::new_for(&output, &input).encode(&input, line, &mut out);
        assert!(missing.is_err_and(|e| e.starts_with("Key FLG found")));
    }

    #[test]
    fn info_is_parsed_as_the_codec_parses_it() {
        let h = header(
            "##INFO=<ID=FL,Number=0,Type=Flag,Description=\"f\">\n\
             ##INFO=<ID=FS,Number=1,Type=Float,Description=\"s\">\n",
            "",
        );
        let info = parse_info("FS=3.5;FL;QD;FS=4;FL=0;E=", &h, false);
        assert_eq!(info.get("FS"), Some(&InfoValue::Text("4".to_owned())));
        assert_eq!(info.get("QD"), Some(&InfoValue::Flag));
        assert_eq!(info.get("FL"), Some(&InfoValue::Flag));
        assert_eq!(info.get("E"), Some(&InfoValue::Text(".".to_owned())));
        assert!(parse_info(".", &h, false).is_empty());
        let mut out = String::new();
        let site = Site {
            contig: "c1".to_owned(),
            start: 1,
            end: 1,
            id: None,
            filtered: false,
        };
        write_filters(&["b", "a", "b"], &h, &site, true, &mut out).expect("writes");
        assert_eq!(out, "a;b");
        out.clear();
        assert!(write_filters(&["b"], &h, &site, false, &mut out).is_err());
        write_filters(&[], &h, &site, false, &mut out).expect("writes");
        assert_eq!(out, "PASS");
    }

    #[test]
    fn sites_print_as_the_encoder_prints_them() {
        let h = header(
            "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
             ##INFO=<ID=FL,Number=0,Type=Flag,Description=\"f\">\n\
             ##INFO=<ID=AF,Number=A,Type=Float,Description=\"a\">\n\
             ##FILTER=<ID=q10,Description=\"q\">\n##FILTER=<ID=LowQual,Description=\"l\">\n",
            "\tFORMAT\tS1",
        );
        let cases = [
            (
                "c1\t+010\t.\ta\tc\t30\tPASS\tFL;DP=10;AF=0.5\tGT:GQ\t0/1:3.5",
                "c1\t10\t.\tA\tC\t30\tPASS\tAF=0.5;DP=10;FL\tGT:GQ\t0/1:3.5",
            ),
            (
                "c1\t11\trs1;rs2\tAC\tA,act,.\t30.0\tq10;LowQual;q10\tDP=10;DP=11;FL=1;AF=\tGT\t0",
                "c1\t11\trs1;rs2\tAC\tA,ACT\t30\tLowQual;q10\tAF=.;DP=11;FL\tGT\t0",
            ),
            (
                "c1\t12\t.\tG\t.\t-1\t.\tDP;FL=0\tGT\t.",
                "c1\t12\t.\tG\t.\t.\t.\tDP=.\tGT\t.",
            ),
            (
                "c1\t13\t.\tG\t<del>\t12.345\t.\t.\tGT\t.",
                "c1\t13\t.\tG\t<del>\t12.35\t.\t.\tGT\t.",
            ),
            (
                "c1\t14\t.\tG\tC\t-0\t.\t.\tGT\t.",
                "c1\t14\t.\tG\tC\t0\t.\t.\tGT\t.",
            ),
            (
                "c1\t15\t.\tG\tC\t-0.0\t.\t.\tGT\t.",
                "c1\t15\t.\tG\tC\t0\t.\t.\tGT\t.",
            ),
        ];
        for (line, expected) in cases {
            assert_eq!(encode(&h, line).as_deref(), Ok(expected), "{line}");
        }
        for bad in [
            "c1\t1\t.\tA\tC\t.\tother\t.\tGT\t0",
            "c1\t1\t.\tA\tC\t.\t.\tXX=1\tGT\t0",
        ] {
            assert!(encode(&h, bad).is_err(), "{bad}");
        }
    }
}
