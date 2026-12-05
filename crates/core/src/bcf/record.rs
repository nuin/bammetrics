//! One BCF 2.1 record decoded as htsjdk 5.0.0's `BCF2Codec.decode` and
//! `BCF2LazyGenotypesDecoder` decode it into a `VariantContext`.
//!
//! Sites block: contig index, `POS - 1`, `rlen` (the end is
//! `POS + rlen - 1`, never from `REF` or `END`), `QUAL` as a float (missing
//! only for `0x7F800001`), the allele and info counts (`>> 16`, `& 0xFFFF`),
//! the format and sample counts (`>> 24`, `& 0x00FFFFF`, htsjdk's 20-bit
//! mask), `ID`, the alleles, `FILTER` and the `INFO` pairs, a key whose
//! `##INFO` line is a `Flag` forced to `true`.
//!
//! Genotype block, per field: the key, a type byte and count for the
//! column, then each sample. `GT` with two site alleles and two values per
//! sample takes the fast path (first value missing: no alleles; second
//! missing: haploid; the phase from the second value's low bit), any other
//! `GT` the general one (the values up to the first missing one; the phase
//! from the second, or the first when haploid). `DP` and `GQ` read one
//! value per sample (missing is -1, none), `AD` and `PL` the values up to
//! the first missing one, `FT` a string (`PASS` and `null` unfiltered), any
//! other key its typed value, a list of one unwrapped.
//!
//! Then `VariantContextBuilder.make()`: an `END` that differs from the end
//! fails, and without a symbolic allele so does an end that the reference
//! allele's length does not give.

use super::decode::{Block, NULL_KEY, Typed, cast_error};
use super::header::{Contigs, Dictionary, out_of_bounds};
use crate::vcf::VcfHeader;

/// `FILTER` as decoded.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) enum Filters {
    /// `null`: `.`.
    Unfiltered,
    /// The single offset of `PASS`.
    Pass,
    /// Each name, in the order stored.
    Names(Vec<String>),
}

/// One sample's genotype as `GenotypeBuilder` holds it.
#[derive(Clone, Debug, Default, PartialEq)]
pub(super) struct Genotype {
    /// Each allele: `Some(index)` into the record's alleles, `None` a
    /// no-call; empty for a genotype with no alleles (ploidy 0).
    pub alleles: Vec<Option<usize>>,
    pub phased: bool,
    /// -1 for none.
    pub gq: i32,
    /// -1 for none.
    pub dp: i32,
    pub ad: Option<Vec<i32>>,
    pub pl: Option<Vec<i32>>,
    /// `None` unfiltered.
    pub filters: Option<String>,
    /// The other keys, each once, its last value kept.
    pub attributes: Vec<(String, Typed)>,
}

impl Genotype {
    fn new() -> Self {
        Self {
            gq: -1,
            dp: -1,
            ..Self::default()
        }
    }

    fn set_attribute(&mut self, key: &str, value: Typed) {
        match self.attributes.iter_mut().find(|(k, _)| k == key) {
            Some(slot) => slot.1 = value,
            None => self.attributes.push((key.to_owned(), value)),
        }
    }
}

/// An `INFO` value: a flag (`Boolean.TRUE`) or a typed value.
#[derive(Clone, Debug, PartialEq)]
pub(super) enum Info {
    Flag,
    Value(Typed),
}

impl Info {
    /// The value the BCF writer encodes.
    pub(super) fn to_value(&self) -> super::Value {
        match self {
            Self::Flag => super::Value::Flag,
            Self::Value(typed) => typed.to_value(),
        }
    }
}

/// One decoded record.
#[derive(Clone, Debug, PartialEq)]
pub(super) struct Record {
    pub contig: String,
    pub pos: i32,
    pub stop: i32,
    /// `log10PError`, `None` when `QUAL` is missing.
    pub log10_p_error: Option<f64>,
    pub id: Option<String>,
    /// The alleles as `getDisplayString` prints them, the reference first.
    pub alleles: Vec<String>,
    pub filters: Filters,
    /// Each key once, its last value kept.
    pub info: Vec<(String, Info)>,
    /// One per header sample when the record has samples, else empty.
    pub genotypes: Vec<Genotype>,
}

/// What the decoder needs of the header.
pub(super) struct Context<'h> {
    pub header: &'h VcfHeader,
    pub contigs: &'h Contigs,
    pub dictionary: &'h Dictionary,
}

/// A failure while decoding: `framed` ones carry htsjdk's
/// `, at record N with position P:` (its `error()`), the others are an
/// exception's own message.
pub(super) enum Failure {
    Framed(String),
    Plain(String),
}

impl From<String> for Failure {
    fn from(message: String) -> Self {
        Self::Plain(message)
    }
}

fn dictionary_key(block: &mut Block<'_>, dictionary: &Dictionary) -> Result<String, String> {
    match block.typed()? {
        Typed::Int(offset) => dictionary.get(offset).map(str::to_owned),
        Typed::Null => Err(NULL_KEY.to_owned()),
        other => Err(cast_error(other.java_class(), "java.lang.Integer")),
    }
}

/// `Allele.isSymbolic` on the bases as given.
fn is_symbolic(bases: &str) -> bool {
    let b = bases.as_bytes();
    b.first() == Some(&b'<')
        || b.contains(&b'[')
        || b.contains(&b']')
        || (b.len() > 1 && (b.first() == Some(&b'.') || b.last() == Some(&b'.')))
}

/// `Allele.toString`: the bases, a reference marked `*`.
fn allele_list(alleles: &[String]) -> String {
    let shown: Vec<String> = alleles
        .iter()
        .enumerate()
        .map(|(i, a)| if i == 0 { format!("{a}*") } else { a.clone() })
        .collect();
    format!("[{}]", shown.join(", "))
}

/// The record's sites block. `pos` is set as soon as `POS` is read, for the
/// caller's error frame.
pub(super) fn decode_sites(
    sites: &[u8],
    context: &Context<'_>,
    pos: &mut i32,
) -> Result<(Record, i32, usize), Failure> {
    let mut block = Block::new(sites);
    let contig_index = block.read(super::decode::Type::Int32);
    let contig = context.contigs.get(contig_index)?.to_owned();
    *pos = block.read(super::decode::Type::Int32).wrapping_add(1);
    let rlen = block.read(super::decode::Type::Int32);
    let stop = pos.wrapping_add(rlen).wrapping_sub(1);
    let qual = block.read(super::decode::Type::Float);
    let log10_p_error = if qual == super::decode::FLOAT_MISSING {
        None
    } else {
        let log10 = f64::from(f32::from_bits(qual as u32)) / -10.0;
        // `CommonInfo.setLog10PError`.
        if log10 > 0.0 && log10 != 1.0 {
            return Err(Failure::Plain(format!(
                "BUG: log10PError cannot be > 0 : {}",
                crate::java::double_to_string(log10)
            )));
        }
        Some(log10)
    };
    let allele_info = block.read(super::decode::Type::Int32);
    let format_samples = block.read(super::decode::Type::Int32);
    let n_alleles = allele_info >> 16;
    let n_info = allele_info & 0xFFFF;
    let n_format = format_samples >> 24;
    let n_samples = format_samples & 0x000F_FFFF;
    let header_samples = context.header.samples().len();
    if header_samples as i64 != i64::from(n_samples) {
        return Err(Failure::Framed(format!(
            "Reading BCF2 files with different numbers of samples per record is not currently \
             supported.  Saw {header_samples} samples in header but have a record with \
             {n_samples} samples"
        )));
    }
    let id = match block.typed()? {
        Typed::Null => None,
        Typed::Str(id) => Some(id),
        other => {
            return Err(cast_error(other.java_class(), "java.lang.String").into());
        }
    };
    let mut alleles = Vec::new();
    for _ in 0..n_alleles.max(0) {
        let bases = match block.typed()? {
            Typed::Str(bases) => bases,
            Typed::Null => {
                return Err(Failure::Plain(
                    "Cannot invoke \"String.getBytes()\" because \"bases\" is null".to_owned(),
                ));
            }
            other => {
                return Err(cast_error(other.java_class(), "java.lang.String").into());
            }
        };
        alleles.push(if is_symbolic(&bases) {
            bases
        } else {
            bases.to_ascii_uppercase()
        });
    }
    let filters = match block.typed()? {
        Typed::Null => Filters::Unfiltered,
        Typed::Int(offset) => {
            let name = context.dictionary.get(offset)?;
            if name == "PASS" {
                Filters::Pass
            } else {
                Filters::Names(vec![name.to_owned()])
            }
        }
        Typed::Ints(offsets) => Filters::Names(
            offsets
                .iter()
                .map(|&o| context.dictionary.get(o).map(str::to_owned))
                .collect::<Result<_, _>>()?,
        ),
        other => {
            return Err(cast_error(other.java_class(), "java.util.List").into());
        }
    };
    let mut info: Vec<(String, Info)> = Vec::new();
    for _ in 0..n_info {
        let key = dictionary_key(&mut block, context.dictionary)?;
        let value = block.typed()?;
        let value = if context.header.info(&key).is_some_and(|d| d.flag) {
            Info::Flag
        } else {
            Info::Value(value)
        };
        match info.iter_mut().find(|(k, _)| *k == key) {
            Some(slot) => slot.1 = value,
            None => info.push((key, value)),
        }
    }
    if n_format < 0 || alleles.is_empty() {
        return Err(Failure::Framed(format!(
            "Sites info is malformed: nFormatFields = {n_format}, nSamples = {n_samples}, \
             alleles = {}",
            allele_list(&alleles)
        )));
    }
    Ok((
        Record {
            contig,
            pos: *pos,
            stop,
            log10_p_error,
            id,
            alleles,
            filters,
            info,
            genotypes: Vec::new(),
        },
        n_format,
        n_samples as usize,
    ))
}

/// `VariantContext.validate` as `make()` runs it on a decoded record.
pub(super) fn validate(record: &Record) -> Result<(), String> {
    if let Some((_, value)) = record.info.iter().find(|(k, _)| k == "END") {
        let end = match value {
            Info::Value(Typed::Int(end)) => *end,
            Info::Value(Typed::Str(text)) => text.trim().parse().unwrap_or(-1),
            _ => -1,
        };
        if end != record.stop {
            return Err(format!(
                "Badly formed variant context at location {}:{}; getEnd() was {} but this \
                 VariantContext contains an END key with value {end}",
                record.contig, record.pos, record.stop
            ));
        }
    }
    if record.alleles.iter().any(|a| is_symbolic(a)) {
        return Ok(());
    }
    let length = i64::from(record.stop) - i64::from(record.pos) + 1;
    let reference = record.alleles[0].len() as i64;
    if length != reference {
        return Err(format!(
            "BUG: GenomeLoc {}:{}-{} has a size == {length} but the variation reference allele \
             has length {reference}",
            record.contig, record.pos, record.stop
        ));
    }
    Ok(())
}

/// `getAlleleFromEncoded`: `None` a no-call, else the allele index.
fn allele_of(code: i32, alleles: usize) -> Result<Option<usize>, String> {
    let offset = code >> 1;
    if offset == 0 {
        return Ok(None);
    }
    let index = offset - 1;
    if index < 0 || index as usize >= alleles {
        return Err(out_of_bounds(index, alleles));
    }
    Ok(Some(index as usize))
}

/// The genotypes of the record's genotype block (`BCF2LazyGenotypesDecoder.parse`).
pub(super) fn decode_genotypes(
    block_bytes: &[u8],
    n_format: i32,
    samples: usize,
    alleles: usize,
    dictionary: &Dictionary,
) -> Result<Vec<Genotype>, String> {
    let mut block = Block::new(block_bytes);
    let mut genotypes = vec![Genotype::new(); samples];
    for _ in 0..n_format {
        let field = dictionary_key(&mut block, dictionary)?;
        let descriptor = block.descriptor();
        let count = block.count(descriptor)?;
        match field.as_str() {
            "GT" if alleles == 2 && count == 2 => {
                fast_gt(&mut block, descriptor, &mut genotypes, alleles)?;
            }
            "GT" => {
                for genotype in &mut genotypes {
                    block.check_slack()?;
                    match block.int_array(count, descriptor)? {
                        None => {
                            genotype.alleles.clear();
                        }
                        Some(codes) => {
                            genotype.alleles = codes
                                .iter()
                                .map(|&c| allele_of(c, alleles))
                                .collect::<Result<_, _>>()?;
                            let phase = if codes.len() > 1 { codes[1] } else { codes[0] };
                            genotype.phased = phase & 1 == 1;
                        }
                    }
                }
            }
            "DP" | "GQ" => {
                for genotype in &mut genotypes {
                    block.check_slack()?;
                    let value = block.int_or(descriptor, -1)?;
                    if field == "DP" {
                        genotype.dp = value;
                    } else {
                        genotype.gq = value;
                    }
                }
            }
            "AD" | "PL" => {
                for genotype in &mut genotypes {
                    block.check_slack()?;
                    let values = block.int_array(count, descriptor)?;
                    if field == "AD" {
                        genotype.ad = values;
                    } else {
                        genotype.pl = values;
                    }
                }
            }
            "FT" => {
                for genotype in &mut genotypes {
                    block.check_slack()?;
                    genotype.filters = match block.typed_of(descriptor, count)? {
                        Typed::Null => None,
                        Typed::Str(text) if text == "PASS" => None,
                        Typed::Str(text) => Some(text),
                        _ => {
                            return Err(format!(
                                "BUG: expected encoding of field {field} inconsistent with the \
                                 value observed in the decoded value"
                            ));
                        }
                    };
                }
            }
            _ => {
                for genotype in &mut genotypes {
                    block.check_slack()?;
                    let value = block.typed_of(descriptor, count)?;
                    if value != Typed::Null {
                        genotype.set_attribute(&field, value.unwrapped());
                    }
                }
            }
        }
    }
    block.check_slack()?;
    Ok(genotypes)
}

/// `fastBiallelicDiploidDecode`: two values per sample; the first missing
/// gives no alleles, the second missing a haploid genotype; the phase is
/// the second value's low bit. Each pair is looked up in a table of 9
/// (`(a1 >> 1) * 3 + (a2 >> 1)`) before its alleles are found.
fn fast_gt(
    block: &mut Block<'_>,
    descriptor: u8,
    genotypes: &mut [Genotype],
    alleles: usize,
) -> Result<(), String> {
    let ty = super::decode::Type::of(descriptor)?;
    let missing = ty.missing();
    for genotype in genotypes {
        block.check_slack()?;
        let a1 = block.read(ty);
        let a2 = block.read(ty);
        if a1 == missing {
            genotype.alleles.clear();
        } else if a2 == missing {
            genotype.alleles = vec![allele_of(a1, alleles)?];
        } else {
            let slot = (a1 >> 1).wrapping_mul(3).wrapping_add(a2 >> 1);
            if !(0..9).contains(&slot) {
                return Err(out_of_bounds(slot, 9));
            }
            genotype.alleles = vec![allele_of(a1, alleles)?, allele_of(a2, alleles)?];
        }
        genotype.phased = a2 & 1 == 1;
    }
    Ok(())
}
