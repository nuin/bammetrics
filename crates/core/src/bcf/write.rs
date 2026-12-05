//! BCF 2.1 written as htsjdk 5.0.0's `BCF2Writer` writes it for Picard
//! 3.5.0: uncompressed, magic `BCF\2\1`, the header length and the header
//! text `VCFWriter` writes ended by one NUL, then per record the two block
//! lengths and the two blocks. No end-of-file marker.
//!
//! - The writer's header is the header as written: its string dictionary
//!   (`PASS`, then each `FILTER`, `INFO` and `FORMAT` `ID` once) and its
//!   contig list follow the written (sorted) order. A header with no
//!   `##contig` line fails, and so does a `Flag` line whose `Number` is
//!   not 0 (`Flag encoder only supports atomic flags`), before any record.
//! - Sites block: contig index, `POS - 1`, `END - POS + 1`, `QUAL` as a
//!   float, `(alleles << 16) | info count`, `(format keys << 24) |
//!   samples` (htsjdk's 20-bit mask), `ID` (`.` when none, as a string),
//!   the alleles, `FILTER` (offsets in the record's set order, `PASS` as
//!   offset 0, `.` as a typed missing INT8), then each `INFO` key and value
//!   in the record's map order, each typed by its header line
//!   (`BCF2FieldEncoder`: a string list collapsed with a leading comma, a
//!   flag as one INT8 `1`, a float list with its missing values moved to
//!   the end).
//! - Genotype block: the block as read when the record came from a BCF
//!   whose header lines and samples line up with the writer's and whose
//!   genotypes were never decoded; else, per key of `calcVCFGenotypeKeys`,
//!   the key, one type and count for the column and every header sample's
//!   values (`GT` as `(allele + 1) << 1 | phased`, `GQ` at most 99, a
//!   shorter value padded with the missing value).
//!
//! Errors carry htsjdk's sentence; the `NullPointerException` of a contig
//! the header lacks too.

use std::collections::HashMap;
use std::sync::Arc;

use super::decode::cast_error;
use super::encode::{Encoder, Type};
use super::header::{Contigs, Dictionary};
use super::side::{GenotypeLayout, RawGenotypes};
use crate::vcf::{Count, Definition, ValueType, VcfHeader};

/// A value of the record as htsjdk holds it after `fullyDecode`.
#[derive(Clone, Debug, PartialEq)]
pub enum Value {
    Null,
    /// `Boolean.TRUE`.
    Flag,
    Int(i32),
    /// A `Double`; a float read from a BCF widened exactly.
    Float(f64),
    Str(String),
    List(Vec<Value>),
}

/// `QUAL`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Qual {
    Missing,
    /// `getPhredScaledQual`, written as `(float)` of it.
    Phred(f64),
    /// The float a BCF stored, its bits.
    Bits(u32),
}

/// `FILTER`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Filters {
    /// `.`: no filter applied.
    Unfiltered,
    /// `PASS`.
    Pass,
    /// Each name once, in the order of the record's filter set.
    Names(Vec<String>),
}

/// One sample's genotype as `Genotype` holds it.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Genotype {
    /// Each allele: an index into the record's alleles, `None` a no-call;
    /// empty for no alleles (ploidy 0).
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
    /// The other keys, each once.
    pub attributes: Vec<(String, Value)>,
}

impl Genotype {
    /// `GenotypeBuilder.createMissing(name, ploidy)`.
    fn missing(ploidy: usize) -> Self {
        Self {
            alleles: vec![None; ploidy],
            gq: -1,
            dp: -1,
            ..Self::default()
        }
    }

    fn attribute(&self, key: &str) -> Option<&Value> {
        self.attributes
            .iter()
            .find(|(k, _)| k == key)
            .map(|(_, v)| v)
    }
}

/// One record as `BCF2Writer.add` takes it.
#[derive(Clone, Debug)]
pub struct Vc<'r> {
    pub contig: String,
    pub start: i32,
    pub end: i32,
    pub qual: Qual,
    /// `getID`: `.` for none.
    pub id: String,
    /// The display bases, the reference first.
    pub alleles: Vec<String>,
    pub filters: Filters,
    /// The attributes in the order of the record's map.
    pub info: Vec<(String, Value)>,
    /// The sample of each genotype, in genotype order.
    pub samples: Vec<String>,
    pub genotypes: Vec<Genotype>,
    /// The genotype block of a BCF record whose genotypes were not decoded.
    pub raw: Option<&'r RawGenotypes>,
    /// The decoding failure of the genotypes (`SideRecord::genotype_error`):
    /// only a record written from its raw block escapes it.
    pub genotype_error: Option<&'r str>,
}

impl Vc<'_> {
    /// `getMaxPloidy(2)`.
    fn max_ploidy(&self) -> usize {
        match self.genotypes.iter().map(|g| g.alleles.len()).max() {
            None | Some(0) => 2,
            Some(max) => max,
        }
    }

    /// `VCFCompoundHeaderLine.getCount(vc)` for an `A`, `R` or `G` count.
    fn count(&self, count: Count) -> usize {
        count.values(self.alleles.len(), self.max_ploidy()).max(0) as usize
    }
}

/// The bytes before the first record: magic, version 2.1, the header
/// length and the header text as UTF-8 ended by a NUL.
pub fn header_bytes(header: &VcfHeader) -> Vec<u8> {
    let mut text = header.text().into_bytes();
    text.push(0);
    let mut out = b"BCF\x02\x01".to_vec();
    out.extend_from_slice(&(text.len() as i32).to_le_bytes());
    out.extend_from_slice(&text);
    out
}

/// How a field is written (`BCF2FieldEncoder` and its writer).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    Str,
    Flag,
    Float,
    AtomicInt,
    GenericInts,
    /// `GQ`, `DP`, `AD`, `PL` (`IGFGenotypesWriter`).
    IntArray,
    Gt,
    Ft,
}

/// The encoder `BCF2FieldWriterManager.createFieldEncoder` picks for a
/// line of `definition` (`genotypes` for a `FORMAT` key).
fn kind_of(key: &str, definition: &Definition, genotypes: bool) -> Kind {
    if genotypes {
        match key {
            "GQ" | "DP" | "AD" | "PL" => return Kind::IntArray,
            "GT" => return Kind::Gt,
            "FT" => return Kind::Ft,
            _ => {}
        }
    }
    match definition.ty {
        ValueType::Character | ValueType::String => Kind::Str,
        ValueType::Flag => Kind::Flag,
        ValueType::Float => Kind::Float,
        ValueType::Integer if definition.count == Count::Fixed(1) => Kind::AtomicInt,
        ValueType::Integer => Kind::GenericInts,
    }
}

/// `BCF2Writer` once its header is set.
pub struct BcfWriter {
    header: VcfHeader,
    contigs: HashMap<String, i32>,
    strings: HashMap<String, i32>,
    layout: GenotypeLayout,
    /// The last layout a raw block came under and whether it lines up.
    raw_layout: Option<(Arc<GenotypeLayout>, bool)>,
    sites: Encoder,
    genotypes: Encoder,
}

/// The `NullPointerException` of a contig the header lacks.
const NO_CONTIG: &str = "Cannot invoke \"java.lang.Integer.intValue()\" because the return value \
                         of \"java.util.Map.get(Object)\" is null";

/// The `NullPointerException` of a `null` in an integer list.
const NULL_INT: &str = "Cannot invoke \"java.lang.Integer.intValue()\" because the return value \
                        of \"java.util.Iterator.next()\" is null";

impl BcfWriter {
    /// `BCF2Writer.setHeader` for `header` as written: the contig list,
    /// the string dictionary and the field encoders.
    pub fn new(header: &VcfHeader) -> Result<Self, String> {
        let text = header.text();
        let header = VcfHeader::read(&mut text.as_bytes())?;
        let contigs = Contigs::of(&header)
            .map_err(|_| "Cannot write BCF2 file with missing contig lines".to_owned())?;
        let dictionary = Dictionary::of(&header);
        let layout = GenotypeLayout {
            samples: header.samples().to_vec(),
            id_lines: header.id_line_layout(),
        };
        for (key, id) in layout
            .id_lines
            .iter()
            .filter(|(key, _)| key == "INFO")
            .chain(layout.id_lines.iter().filter(|(key, _)| key == "FORMAT"))
        {
            let definition = if key == "INFO" {
                header.info(id)
            } else {
                header.format(id)
            };
            if let Some(definition) = definition
                && kind_of(id, definition, key == "FORMAT") == Kind::Flag
                && definition.count != Count::Fixed(0)
            {
                return Err(format!(
                    "Flag encoder only supports atomic flags for field {id}"
                ));
            }
        }
        Ok(Self {
            contigs: contigs
                .names()
                .iter()
                .enumerate()
                .map(|(i, name)| (name.clone(), i as i32))
                .collect(),
            strings: dictionary
                .names()
                .iter()
                .enumerate()
                .map(|(i, name)| (name.clone(), i as i32))
                .collect(),
            header,
            layout,
            raw_layout: None,
            sites: Encoder::default(),
            genotypes: Encoder::default(),
        })
    }

    /// The header the records are written under.
    pub fn header(&self) -> &VcfHeader {
        &self.header
    }

    /// Append `vc` to `out`: the two block lengths, then the blocks.
    pub fn record(&mut self, vc: &Vc<'_>, out: &mut Vec<u8>) -> Result<(), String> {
        let raw = self.usable_raw(vc);
        if let (None, Some(message)) = (raw, vc.genotype_error) {
            return Err(message.to_owned());
        }
        self.sites(vc, raw)?;
        let genotypes = match raw {
            Some(raw) => raw.bytes.clone(),
            None => {
                self.genotypes_block(vc)?;
                self.genotypes.take()
            }
        };
        let sites = self.sites.take();
        out.extend_from_slice(&(sites.len() as i32).to_le_bytes());
        out.extend_from_slice(&(genotypes.len() as i32).to_le_bytes());
        out.extend_from_slice(&sites);
        out.extend_from_slice(&genotypes);
        Ok(())
    }

    /// The raw block of `vc` when `canSafelyWriteRawGenotypesBytes`.
    fn usable_raw<'r>(&mut self, vc: &Vc<'r>) -> Option<&'r RawGenotypes> {
        let raw = vc.raw?;
        let fits = match &self.raw_layout {
            Some((layout, fits)) if Arc::ptr_eq(layout, &raw.layout) => *fits,
            _ => {
                let fits = consistent(&self.layout, &raw.layout);
                self.raw_layout = Some((Arc::clone(&raw.layout), fits));
                fits
            }
        };
        fits.then_some(raw)
    }

    fn string_offset(&self, name: &str) -> Result<i32, String> {
        self.strings.get(name).copied().ok_or_else(|| {
            format!("Format error: could not find string {name} in header as required by BCF")
        })
    }

    /// `buildSitesData`.
    fn sites(&mut self, vc: &Vc<'_>, raw: Option<&RawGenotypes>) -> Result<(), String> {
        let contig = *self.contigs.get(&vc.contig).ok_or(NO_CONTIG)?;
        let keys = match raw {
            Some(raw) => raw.fields,
            None => genotype_keys(vc, !self.header.samples().is_empty()).len(),
        };
        let e = &mut self.sites;
        e.raw_int(contig, Type::Int32);
        e.raw_int(vc.start.wrapping_sub(1), Type::Int32);
        e.raw_int(vc.end.wrapping_sub(vc.start).wrapping_add(1), Type::Int32);
        match vc.qual {
            Qual::Missing => e.missing(Type::Float),
            Qual::Phred(phred) => e.float(phred),
            Qual::Bits(bits) => e.float_bits(bits),
        }
        let samples = self.header.samples().len() as i32;
        e.raw_int(
            ((vc.alleles.len() as i32) << 16) | (vc.info.len() as i32 & 0xFFFF),
            Type::Int32,
        );
        e.raw_int(((keys as i32) << 24) | (samples & 0x000F_FFFF), Type::Int32);
        e.typed_string(vc.id.as_bytes());
        for allele in &vc.alleles {
            e.typed_string(allele.as_bytes());
        }
        match &vc.filters {
            Filters::Unfiltered => self.sites.typ(0, Type::Int8),
            Filters::Pass => self.sites.typed_int(0, Type::Int8),
            Filters::Names(names) => {
                let offsets = names
                    .iter()
                    .map(|name| self.string_offset(name))
                    .collect::<Result<Vec<_>, _>>()?;
                let ty = Type::of_ints(offsets.iter().copied())?;
                self.sites.typ(offsets.len(), ty);
                for offset in offsets {
                    self.sites.raw_int(offset, ty);
                }
            }
        }
        for (key, value) in &vc.info {
            let Some(definition) = self.header.info(key).copied() else {
                return Err(unexpected(vc, key, "INFO"));
            };
            let offset = self.string_offset(key)?;
            self.sites.typed_int(offset, Type::of_int(offset)?);
            site_value(
                &mut self.sites,
                kind_of(key, &definition, false),
                &definition,
                value,
                vc,
            )?;
        }
        Ok(())
    }

    /// `buildSamplesData` without a raw block.
    fn genotypes_block(&mut self, vc: &Vc<'_>) -> Result<(), String> {
        let samples = self.header.samples().to_vec();
        let by_name: HashMap<&str, usize> = vc
            .samples
            .iter()
            .enumerate()
            .map(|(i, name)| (name.as_str(), i))
            .collect();
        for key in genotype_keys(vc, !samples.is_empty()) {
            let Some(definition) = self.header.format(&key).copied() else {
                return Err(unexpected(vc, &key, "FORMAT"));
            };
            let kind = kind_of(&key, &definition, true);
            let offset = self.string_offset(&key)?;
            let e = &mut self.genotypes;
            e.typed_int(offset, Type::of_int(offset)?);
            let column = Column::start(kind, &key, &definition, vc)?;
            e.typ(column.size, column.ty);
            for name in &samples {
                let missing;
                let genotype = match by_name.get(name.as_str()) {
                    Some(&i) => &vc.genotypes[i],
                    None => {
                        missing = Genotype::missing(column.size);
                        &missing
                    }
                };
                column.add(e, &key, genotype)?;
            }
        }
        Ok(())
    }
}

/// `headerLinesAreOrderedConsistently(output, input)`: the same samples,
/// and each `ID` line of the input matched in turn by the output's.
fn consistent(output: &GenotypeLayout, input: &GenotypeLayout) -> bool {
    output.samples == input.samples
        && input.id_lines.len() <= output.id_lines.len()
        && input
            .id_lines
            .iter()
            .zip(&output.id_lines)
            .all(|(a, b)| a == b)
}

/// `errorUnexpectedFieldToWrite`.
fn unexpected(vc: &Vc<'_>, field: &str, kind: &str) -> String {
    format!(
        "Found field {field} in the {kind} fields of VariantContext at {}:{} from Unknown but \
         this hasn't been defined in the VCFHeader",
        vc.contig, vc.start
    )
}

/// `calcVCFGenotypeKeys`: `GT` first when a genotype has alleles, then
/// every key a genotype holds in sorted order; `GT` alone when none and
/// the header names samples.
fn genotype_keys(vc: &Vc<'_>, has_samples: bool) -> Vec<String> {
    let mut keys: Vec<String> = Vec::new();
    let add = |name: &str, keys: &mut Vec<String>| {
        if !keys.iter().any(|k| k == name) {
            keys.push(name.to_owned());
        }
    };
    for genotype in &vc.genotypes {
        for (key, _) in &genotype.attributes {
            add(key, &mut keys);
        }
    }
    let any = |test: fn(&Genotype) -> bool| vc.genotypes.iter().any(test);
    for (name, present) in [
        ("GQ", any(|g| g.gq != -1)),
        ("DP", any(|g| g.dp != -1)),
        ("AD", any(|g| g.ad.is_some())),
        ("PL", any(|g| g.pl.is_some())),
        ("FT", any(|g| g.filters.is_some())),
    ] {
        if present {
            add(name, &mut keys);
        }
    }
    keys.sort_by(|a, b| crate::vcf::java_compare(a, b));
    if any(|g| !g.alleles.is_empty()) {
        keys.insert(0, "GT".to_owned());
    }
    if keys.is_empty() && has_samples {
        keys.push("GT".to_owned());
    }
    keys
}

/// `numElementsFromValue`: 0 for `null`, a list's size, else 1.
fn value_count(value: &Value) -> usize {
    match value {
        Value::Null => 0,
        Value::List(items) => items.len(),
        _ => 1,
    }
}

/// `javaStringToBCF2String`: a list collapsed with a leading comma.
fn bcf_string(value: &Value) -> Result<String, String> {
    match value {
        Value::Null => Ok(String::new()),
        Value::Str(s) => Ok(s.clone()),
        Value::List(items) => match items.as_slice() {
            [] => Ok(String::new()),
            [one] => match one {
                Value::Null => {
                    Err("Cannot invoke \"String.length()\" because \"s\" is null".to_owned())
                }
                other => bcf_string(other),
            },
            items => {
                let mut out = String::new();
                for item in items {
                    if *item != Value::Null {
                        out.push(',');
                        out.push_str(&bcf_string(item)?);
                    }
                }
                Ok(out)
            }
        },
        Value::Int(_) => Err(cast_error("java.lang.Integer", "java.lang.String")),
        Value::Float(_) => Err(cast_error("java.lang.Double", "java.lang.String")),
        Value::Flag => Err(cast_error("java.lang.Boolean", "java.lang.String")),
    }
}

/// The length Java gives a string: its UTF-16 units.
fn java_length(s: &str) -> usize {
    s.encode_utf16().count()
}

/// `BCF2Utils.toList`: `null` none, a list its items, else the one value.
fn as_list(value: &Value) -> Vec<&Value> {
    match value {
        Value::Null => Vec::new(),
        Value::List(items) => items.iter().collect(),
        other => vec![other],
    }
}

fn as_int(value: &Value) -> Result<Option<i32>, String> {
    match value {
        Value::Null => Ok(None),
        Value::Int(v) => Ok(Some(*v)),
        Value::List(_) => Err(cast_error("java.util.ArrayList", "java.lang.Integer")),
        Value::Float(_) => Err(cast_error("java.lang.Double", "java.lang.Integer")),
        Value::Str(_) => Err(cast_error("java.lang.String", "java.lang.Integer")),
        Value::Flag => Err(cast_error("java.lang.Boolean", "java.lang.Integer")),
    }
}

fn as_float(value: &Value) -> Result<Option<f64>, String> {
    match value {
        Value::Null => Ok(None),
        Value::Float(v) => Ok(Some(*v)),
        Value::List(_) => Err(cast_error("java.util.ArrayList", "java.lang.Double")),
        Value::Int(_) => Err(cast_error("java.lang.Integer", "java.lang.Double")),
        Value::Str(_) => Err(cast_error("java.lang.String", "java.lang.Double")),
        Value::Flag => Err(cast_error("java.lang.Boolean", "java.lang.Double")),
    }
}

/// `encodeValue` of a non-`IntArray` encoder: `value` then the missing
/// value up to `size`.
fn encode_value(
    e: &mut Encoder,
    kind: Kind,
    atomic: bool,
    value: &Value,
    ty: Type,
    size: usize,
) -> Result<(), String> {
    let mut count = 0usize;
    match kind {
        Kind::Str | Kind::Ft => {
            let s = bcf_string(value)?;
            e.raw_string(&s, java_length(&s).max(size));
            return Ok(());
        }
        Kind::Flag => {
            e.raw_int(1, ty);
            return Ok(());
        }
        Kind::Float if atomic => {
            if let Some(v) = as_float(value)? {
                e.float(v);
                count += 1;
            }
        }
        Kind::Float => {
            for item in as_list(value) {
                if let Some(v) = as_float(item)? {
                    e.float(v);
                    count += 1;
                }
            }
        }
        Kind::AtomicInt => {
            if let Some(v) = as_int(value)? {
                e.raw_int(v, ty);
                count += 1;
            }
        }
        Kind::GenericInts | Kind::Gt | Kind::IntArray => {
            for item in as_list(value) {
                if let Some(v) = as_int(item)? {
                    e.raw_int(v, ty);
                    count += 1;
                }
            }
        }
    }
    while count < size {
        e.missing(ty);
        count += 1;
    }
    Ok(())
}

/// `GenericSiteWriter.site`.
fn site_value(
    e: &mut Encoder,
    kind: Kind,
    definition: &Definition,
    value: &Value,
    vc: &Vc<'_>,
) -> Result<(), String> {
    let ty = match kind {
        Kind::Str | Kind::Ft => Type::Char,
        Kind::Flag => Type::Int8,
        Kind::Float => Type::Float,
        Kind::AtomicInt => match as_int(value)? {
            None => Type::Int8,
            Some(v) => Type::of_int(v)?,
        },
        _ => {
            let mut values = Vec::new();
            for item in as_list(value) {
                values.push(as_int(item)?.ok_or(NULL_INT)?);
            }
            Type::of_ints(values)?
        }
    };
    if *value == Value::Null {
        e.typ(0, ty);
        return Ok(());
    }
    let size = match kind {
        Kind::Str => java_length(&bcf_string(value)?),
        Kind::Flag => 1,
        _ => match definition.count {
            Count::Fixed(n) => n.max(0) as usize,
            Count::Unbounded => value_count(value),
            other => vc.count(other),
        },
    };
    e.typ(size, ty);
    let atomic = definition.count == Count::Fixed(1);
    encode_value(e, kind, atomic, value, ty, size)
}

/// One `FORMAT` column once its writer started: its type and the values
/// per sample.
struct Column {
    kind: Kind,
    ty: Type,
    size: usize,
    atomic: bool,
    phased_bits: bool,
}

/// `IntGenotypeFieldAccessors`: `GQ` at most 99, -1 none.
fn int_values(key: &str, g: &Genotype) -> Option<Vec<i32>> {
    match key {
        "GQ" => {
            let gq = g.gq.min(99);
            (gq != -1).then(|| vec![gq])
        }
        "DP" => (g.dp != -1).then(|| vec![g.dp]),
        "AD" => g.ad.clone(),
        "PL" => g.pl.clone(),
        _ => None,
    }
}

impl Column {
    /// `GenotypesWriter.start` of `key`.
    fn start(kind: Kind, key: &str, definition: &Definition, vc: &Vc<'_>) -> Result<Self, String> {
        let atomic = definition.count == Count::Fixed(1);
        let from_values = |count: &dyn Fn(&Genotype) -> Result<usize, String>| {
            let mut size: i64 = -1;
            for g in &vc.genotypes {
                size = size.max(count(g)? as i64);
            }
            Ok::<usize, String>(size.max(0) as usize)
        };
        let constant_or =
            |count: &dyn Fn(&Genotype) -> Result<usize, String>| match definition.count {
                Count::Fixed(n) => Ok(n.max(0) as usize),
                Count::Unbounded => from_values(count),
                other => Ok(vc.count(other)),
            };
        let column = match kind {
            Kind::Gt => {
                if vc.alleles.len() > 127 {
                    return Err(format!(
                        "Current BCF2 encoder cannot handle sites with > 127 alleles, but you \
                         have {} at {}:{}",
                        vc.alleles.len(),
                        vc.contig,
                        vc.start
                    ));
                }
                Self {
                    kind,
                    ty: Type::Int8,
                    size: vc.max_ploidy(),
                    atomic,
                    phased_bits: true,
                }
            }
            Kind::Ft => Self {
                kind,
                ty: Type::Char,
                size: from_values(&|g| Ok(g.filters.as_deref().map_or(0, java_length)))?,
                atomic,
                phased_bits: false,
            },
            Kind::IntArray => {
                let mut ty = Type::Int8;
                for g in &vc.genotypes {
                    if let Some(values) = int_values(key, g) {
                        ty = ty.max(Type::of_array(&values)?);
                    }
                    if ty == Type::Int32 {
                        break;
                    }
                }
                Self {
                    kind,
                    ty,
                    size: constant_or(&|g| Ok(int_values(key, g).map_or(0, |v| v.len())))?,
                    atomic,
                    phased_bits: false,
                }
            }
            Kind::AtomicInt | Kind::GenericInts => {
                let mut values = Vec::new();
                for g in &vc.genotypes {
                    if let Some(value) = g.attribute(key) {
                        for item in as_list(value) {
                            if let Some(v) = as_int(item)? {
                                values.push(v);
                            }
                        }
                    }
                }
                Self {
                    kind,
                    ty: Type::of_ints(values)?,
                    size: constant_or(&|g| Ok(g.attribute(key).map_or(0, value_count)))?,
                    atomic,
                    phased_bits: false,
                }
            }
            Kind::Float => Self {
                kind,
                ty: Type::Float,
                size: constant_or(&|g| Ok(g.attribute(key).map_or(0, value_count)))?,
                atomic,
                phased_bits: false,
            },
            Kind::Str => Self {
                kind,
                ty: Type::Char,
                size: from_values(&|g| {
                    Ok(match g.attribute(key) {
                        Some(value) => java_length(&bcf_string(value)?),
                        None => 0,
                    })
                })?,
                atomic,
                phased_bits: false,
            },
            Kind::Flag => Self {
                kind,
                ty: Type::Int8,
                size: 1,
                atomic,
                phased_bits: false,
            },
        };
        Ok(column)
    }

    /// `addGenotype` of one sample.
    fn add(&self, e: &mut Encoder, key: &str, g: &Genotype) -> Result<(), String> {
        match self.kind {
            Kind::Gt => {
                for i in 0..self.size {
                    match g.alleles.get(i) {
                        Some(allele) => {
                            let offset = allele.map_or(-1, |a| a as i32);
                            let phase = i32::from(self.phased_bits && g.phased && i != 0);
                            e.raw_int(((offset + 1) << 1) | phase, Type::Int8);
                        }
                        None => e.missing(Type::Int8),
                    }
                }
                Ok(())
            }
            Kind::Ft => {
                let s = g.filters.clone().unwrap_or_default();
                e.raw_string(&s, java_length(&s).max(self.size));
                Ok(())
            }
            Kind::IntArray => {
                let mut count = 0;
                for v in int_values(key, g).unwrap_or_default() {
                    e.raw_int(v, self.ty);
                    count += 1;
                }
                while count < self.size {
                    e.missing(self.ty);
                    count += 1;
                }
                Ok(())
            }
            kind => {
                let value = g.attribute(key).unwrap_or(&Value::Null);
                encode_value(e, kind, self.atomic, value, self.ty, self.size)
            }
        }
    }
}
