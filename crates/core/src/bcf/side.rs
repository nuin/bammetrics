//! What a BCF record holds that its printed line loses: the float of each
//! `Float` value (the line prints `formatVCFDouble` of it), each `GQ`
//! uncapped (the line prints at most 99) and the samples with no alleles
//! beside called ones (the line prints `.`, which reads back as a no-call;
//! htsjdk's `VCFEncoder` refuses such a record). For the BCF writer it
//! also keeps what the line orders otherwise: the `INFO` keys and `FILTER`
//! names in the order the file stores them, the `QUAL` float, and the
//! genotype block as read, which htsjdk's `BCF2Writer` copies when the
//! genotypes were never decoded.

use std::sync::Arc;

/// What `BCF2Utils.headerLinesAreOrderedConsistently` compares of the
/// header a genotype block was read under: its samples and, in the order
/// the header holds them, the key and `ID` of each line with an `ID`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GenotypeLayout {
    pub samples: Vec<String>,
    pub id_lines: Vec<(String, String)>,
}

/// A genotype block as the file holds it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RawGenotypes {
    /// The record's count of `FORMAT` fields.
    pub fields: usize,
    pub bytes: Vec<u8>,
    /// The header the block was read under, shared by every record of
    /// one file.
    pub layout: Arc<GenotypeLayout>,
    /// A hash of the genotype columns the line prints ([`text_hash`]):
    /// the block stands for the line's genotypes only while they print the
    /// same.
    pub text_hash: u64,
}

/// The hash [`RawGenotypes::text_hash`] holds of a line's `FORMAT` and
/// sample columns.
pub fn text_hash(text: &str) -> u64 {
    use std::hash::{Hash, Hasher};
    let mut hasher = std::hash::DefaultHasher::new();
    text.hash(&mut hasher);
    hasher.finish()
}

/// The typed side of one decoded record, for the tools that compute on a
/// value ([`crate::vcf::filter_record`], [`crate::vcf::lift`],
/// `genotype_concordance`).
#[derive(Clone, Debug, Default)]
pub struct SideRecord {
    /// Each `INFO` key with float values, the values as stored (missing
    /// ones dropped, as htsjdk drops them).
    pub info_floats: Vec<(String, Vec<f32>)>,
    /// Each `FORMAT` key, sample (column index) and its float values.
    pub format_floats: Vec<(String, usize, Vec<f32>)>,
    /// `GQ` per sample as stored, `None` for none; empty when no sample
    /// has one.
    pub gq_uncapped: Vec<Option<i32>>,
    /// The samples (column indexes) with no alleles whose `GT` the line
    /// prints as `.` beside a called sample.
    pub ploidy_zero: Vec<usize>,
    /// The bits of the `QUAL` float, `None` when it is missing.
    pub qual: Option<u32>,
    /// Each `INFO` key and value as decoded, in the order the record
    /// stores them: the line's text cannot hold every value (a `;` in a
    /// string).
    pub info: Vec<(String, super::Value)>,
    /// [`text_hash`] of the `INFO` column the line prints: [`Self::info`]
    /// stands for the line's `INFO` only while it prints the same.
    pub info_hash: u64,
    /// The `FILTER` names in the order the record stores them (empty for
    /// `.` and `PASS`).
    pub filter_order: Vec<String>,
    /// The genotype block when the reader would leave it undecoded (the
    /// header's samples are in sorted order), else `None`.
    pub raw_genotypes: Option<RawGenotypes>,
    /// Set by `RenameSampleInVcf` as a chain transform: the line as read
    /// and the header it was read under, for a BCF `write` step.
    pub renamed: Option<Arc<RenamedFrom>>,
    /// The record's `INFO` is a VCF text record's, which htsjdk's
    /// `fullyDecode` checks against the header's counts before a BCF
    /// writer writes it; a BCF record is fully decoded and goes unchecked.
    /// `CombineGenotypingArrayVcfs` sets it when its first input is text.
    pub checked_info: bool,
    /// The failure of decoding this record's genotypes, kept when the
    /// reader defers it ([`super::BcfReader::defer_genotype_errors`]):
    /// htsjdk decodes them lazily, so only a writer that needs the decoded
    /// genotypes fails. The line then prints no genotype.
    pub genotype_error: Option<String>,
}

/// A record line whose sample `RenameSampleInVcf` renamed. htsjdk's
/// decoded genotype keeps the BCF's sample name, so `BCF2Writer` finds no
/// genotype for the new name and writes a missing one under the decoded
/// genotype's keys. A BCF `write` step reads [`RenamedFrom::line`] under
/// [`RenamedFrom::header`] while the line it is handed hashes to
/// [`RenamedFrom::text_hash`], as the staged tool reads it.
#[derive(Clone, Debug)]
pub struct RenamedFrom {
    pub header: Arc<crate::vcf::VcfHeader>,
    pub line: String,
    /// [`text_hash`] of the line the rename handed on.
    pub text_hash: u64,
}

impl SideRecord {
    /// The `index`th float of `key`: an `INFO` value for `sample` `None`,
    /// else the `FORMAT` value of that sample.
    pub fn float(&self, key: &str, sample: Option<usize>, index: usize) -> Option<f32> {
        match sample {
            None => self
                .info_floats
                .iter()
                .find(|(k, _)| k == key)
                .and_then(|(_, values)| values.get(index).copied()),
            Some(sample) => self
                .format_floats
                .iter()
                .find(|(k, s, _)| k == key && *s == sample)
                .and_then(|(_, _, values)| values.get(index).copied()),
        }
    }

    /// True when the record stores `key` in `INFO` with no value: htsjdk
    /// decodes it as `null`, which its line prints as `.`.
    pub fn info_is_null(&self, key: &str) -> bool {
        self.info
            .iter()
            .any(|(k, value)| k == key && *value == super::Value::Null)
    }

    /// `GQ` of `sample` as stored.
    pub fn gq(&self, sample: usize) -> Option<i32> {
        self.gq_uncapped.get(sample).copied().flatten()
    }

    fn clear(&mut self) {
        self.info_floats.clear();
        self.format_floats.clear();
        self.gq_uncapped.clear();
        self.ploidy_zero.clear();
        self.qual = None;
        self.info.clear();
        self.info_hash = 0;
        self.filter_order.clear();
        self.raw_genotypes = None;
        self.renamed = None;
        self.checked_info = false;
        self.genotype_error = None;
    }

    /// A side record emptied for the next record, its buffers kept.
    pub(super) fn reset(slot: &mut Option<SideRecord>) -> &mut SideRecord {
        let side = slot.get_or_insert_with(SideRecord::default);
        side.clear();
        side
    }
}

/// Floats compare by their bits, so a NaN equals itself.
impl PartialEq for SideRecord {
    fn eq(&self, other: &Self) -> bool {
        let bits = |values: &[f32]| values.iter().map(|f| f.to_bits()).collect::<Vec<_>>();
        self.gq_uncapped == other.gq_uncapped
            && self.ploidy_zero == other.ploidy_zero
            && self.qual == other.qual
            && self.info == other.info
            && self.info_hash == other.info_hash
            && self.filter_order == other.filter_order
            && self.raw_genotypes == other.raw_genotypes
            && self.checked_info == other.checked_info
            && self.genotype_error == other.genotype_error
            && self.renamed.as_ref().map(|r| (&r.line, r.text_hash))
                == other.renamed.as_ref().map(|r| (&r.line, r.text_hash))
            && self.info_floats.len() == other.info_floats.len()
            && self.format_floats.len() == other.format_floats.len()
            && self
                .info_floats
                .iter()
                .zip(&other.info_floats)
                .all(|((a, x), (b, y))| a == b && bits(x) == bits(y))
            && self
                .format_floats
                .iter()
                .zip(&other.format_floats)
                .all(|((a, s, x), (b, t, y))| a == b && s == t && bits(x) == bits(y))
    }
}

impl Eq for SideRecord {}

/// The spill form of a [`SideRecord`] ([`SideRecord::encode`]), for a
/// sort that holds the records of a BCF past its memory: `SortVcf`,
/// `LiftoverVcf`. [`SideRecord::renamed`] is not kept.
impl SideRecord {
    /// Append the record's spill form to `out`.
    pub fn encode(&self, out: &mut Vec<u8>) {
        use crate::spill::{put_bytes, put_i64, put_u64};
        let floats = |out: &mut Vec<u8>, values: &[f32]| {
            put_u64(out, values.len() as u64);
            for f in values {
                put_u64(out, u64::from(f.to_bits()));
            }
        };
        put_u64(out, self.info_floats.len() as u64);
        for (key, values) in &self.info_floats {
            put_bytes(out, key.as_bytes());
            floats(out, values);
        }
        put_u64(out, self.format_floats.len() as u64);
        for (key, sample, values) in &self.format_floats {
            put_bytes(out, key.as_bytes());
            put_u64(out, *sample as u64);
            floats(out, values);
        }
        put_u64(out, self.gq_uncapped.len() as u64);
        for gq in &self.gq_uncapped {
            match gq {
                None => put_u64(out, 0),
                Some(v) => {
                    put_u64(out, 1);
                    put_i64(out, i64::from(*v));
                }
            }
        }
        put_u64(out, self.ploidy_zero.len() as u64);
        for &column in &self.ploidy_zero {
            put_u64(out, column as u64);
        }
        put_u64(out, self.qual.map_or(0, |bits| u64::from(bits) + 1));
        put_u64(out, self.info.len() as u64);
        for (key, value) in &self.info {
            put_bytes(out, key.as_bytes());
            encode_value(value, out);
        }
        put_u64(out, self.info_hash);
        put_u64(out, u64::from(self.checked_info));
        put_u64(out, self.filter_order.len() as u64);
        for name in &self.filter_order {
            put_bytes(out, name.as_bytes());
        }
        match &self.raw_genotypes {
            None => put_u64(out, 0),
            Some(raw) => {
                put_u64(out, 1);
                put_u64(out, raw.fields as u64);
                put_bytes(out, &raw.bytes);
                put_u64(out, raw.text_hash);
                put_u64(out, raw.layout.samples.len() as u64);
                for name in &raw.layout.samples {
                    put_bytes(out, name.as_bytes());
                }
                put_u64(out, raw.layout.id_lines.len() as u64);
                for (key, id) in &raw.layout.id_lines {
                    put_bytes(out, key.as_bytes());
                    put_bytes(out, id.as_bytes());
                }
            }
        }
    }

    /// The record [`SideRecord::encode`] wrote.
    pub fn decode(input: &mut impl std::io::BufRead) -> std::io::Result<Self> {
        use crate::spill::{need_i64, need_u64};
        let mut side = Self::default();
        for _ in 0..need_u64(input)? {
            let key = need_text(input)?;
            side.info_floats.push((key, need_floats(input)?));
        }
        for _ in 0..need_u64(input)? {
            let key = need_text(input)?;
            let sample = need_usize(input)?;
            side.format_floats.push((key, sample, need_floats(input)?));
        }
        for _ in 0..need_u64(input)? {
            side.gq_uncapped.push(match need_u64(input)? {
                0 => None,
                _ => Some(
                    i32::try_from(need_i64(input)?).map_err(|_| bad_spill("a GQ past 32 bits"))?,
                ),
            });
        }
        for _ in 0..need_u64(input)? {
            side.ploidy_zero.push(need_usize(input)?);
        }
        side.qual = match need_u64(input)? {
            0 => None,
            n => Some(bits32(n - 1)?),
        };
        for _ in 0..need_u64(input)? {
            let key = need_text(input)?;
            side.info.push((key, decode_value(input, 0)?));
        }
        side.info_hash = need_u64(input)?;
        side.checked_info = need_u64(input)? != 0;
        for _ in 0..need_u64(input)? {
            side.filter_order.push(need_text(input)?);
        }
        if need_u64(input)? != 0 {
            let fields = need_usize(input)?;
            let bytes = crate::spill::need_bytes(input)?;
            let text_hash = need_u64(input)?;
            let mut samples = Vec::new();
            for _ in 0..need_u64(input)? {
                samples.push(need_text(input)?);
            }
            let mut id_lines = Vec::new();
            for _ in 0..need_u64(input)? {
                let key = need_text(input)?;
                id_lines.push((key, need_text(input)?));
            }
            side.raw_genotypes = Some(RawGenotypes {
                fields,
                bytes,
                layout: Arc::new(GenotypeLayout { samples, id_lines }),
                text_hash,
            });
        }
        Ok(side)
    }

    /// Bytes the record holds in memory, roughly, for a sort's limit.
    pub fn memory(&self) -> usize {
        let floats: usize = self
            .info_floats
            .iter()
            .map(|(k, v)| k.len() + 4 * v.len() + 48)
            .chain(
                self.format_floats
                    .iter()
                    .map(|(k, _, v)| k.len() + 4 * v.len() + 56),
            )
            .sum();
        let info: usize = self.info.iter().map(|(k, _)| k.len() + 64).sum();
        let raw = self
            .raw_genotypes
            .as_ref()
            .map_or(0, |r| r.bytes.len() + 48);
        256 + floats
            + info
            + raw
            + 8 * (self.gq_uncapped.len() + self.ploidy_zero.len())
            + self
                .filter_order
                .iter()
                .map(|n| n.len() + 24)
                .sum::<usize>()
    }
}

fn bad_spill(what: &str) -> std::io::Error {
    std::io::Error::new(
        std::io::ErrorKind::InvalidData,
        format!("spill file: {what}"),
    )
}

fn bits32(n: u64) -> std::io::Result<u32> {
    u32::try_from(n).map_err(|_| bad_spill("a float past 32 bits"))
}

fn need_floats(input: &mut impl std::io::BufRead) -> std::io::Result<Vec<f32>> {
    let mut values = Vec::new();
    for _ in 0..crate::spill::need_u64(input)? {
        values.push(f32::from_bits(bits32(crate::spill::need_u64(input)?)?));
    }
    Ok(values)
}

fn need_usize(input: &mut impl std::io::BufRead) -> std::io::Result<usize> {
    usize::try_from(crate::spill::need_u64(input)?).map_err(|_| bad_spill("an index too large"))
}

fn need_text(input: &mut impl std::io::BufRead) -> std::io::Result<String> {
    String::from_utf8(crate::spill::need_bytes(input)?).map_err(|_| bad_spill("a key not UTF-8"))
}

/// Deepest list of lists a spilled value holds: htsjdk's values are a
/// value or a list of values.
const MAX_VALUE_DEPTH: usize = 4;

fn encode_value(value: &super::Value, out: &mut Vec<u8>) {
    use super::Value;
    use crate::spill::{put_bytes, put_i64, put_u64};
    match value {
        Value::Null => put_u64(out, 0),
        Value::Flag => put_u64(out, 1),
        Value::Int(v) => {
            put_u64(out, 2);
            put_i64(out, i64::from(*v));
        }
        Value::Float(v) => {
            put_u64(out, 3);
            put_u64(out, v.to_bits());
        }
        Value::Str(text) => {
            put_u64(out, 4);
            put_bytes(out, text.as_bytes());
        }
        Value::List(items) => {
            put_u64(out, 5);
            put_u64(out, items.len() as u64);
            for item in items {
                encode_value(item, out);
            }
        }
    }
}

fn decode_value(input: &mut impl std::io::BufRead, depth: usize) -> std::io::Result<super::Value> {
    use super::Value;
    use crate::spill::{need_i64, need_u64};
    Ok(match need_u64(input)? {
        0 => Value::Null,
        1 => Value::Flag,
        2 => Value::Int(
            i32::try_from(need_i64(input)?).map_err(|_| bad_spill("an int past 32 bits"))?,
        ),
        3 => Value::Float(f64::from_bits(need_u64(input)?)),
        4 => Value::Str(need_text(input)?),
        5 if depth < MAX_VALUE_DEPTH => {
            let mut items = Vec::new();
            for _ in 0..need_u64(input)? {
                items.push(decode_value(input, depth + 1)?);
            }
            Value::List(items)
        }
        _ => return Err(bad_spill("a value of no known kind")),
    })
}
