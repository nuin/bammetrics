//! The whole header of a VCF as htsjdk 5.0.0's `VCFCodec` reads it and its
//! `VCFWriter` writes it again, for the tools that write a VCF
//! ([`crate::vcf_writer`]).
//!
//! Reading (`AbstractVCFCodec.parseHeaderFromLines`, checked by
//! [`super::site_header::parse_without_contigs`]):
//!
//! - `##INFO` and `##FORMAT` lines keep `ID`, `Number`, `Type`,
//!   `Description`, and from VCF 4.2 `Source` and `Version`; any other key
//!   of the line is dropped. A missing `Description` reads `Not provided in original VCF
//!   header`. A `Flag` with a fixed `Number` gets `Number=0`.
//! - A line of the standard set (`VCFStandardHeaderLines`: `FORMAT` `GT`,
//!   `GQ`, `DP`, `PL`, `AD`, `FT`, `PS`, `PQ`; `INFO` `END`, `DB`, `DP`,
//!   `SB`, `AF`, `AC`, `AN`, `MQ0`, `MQ`, `SOMATIC`) whose count kind,
//!   fixed count or type differs from the standard one is replaced by it
//!   (`repairStandardHeaderLines`). `FT` with `Number=1` becomes
//!   `Number=.,...,Description="Genotype-level filter"`.
//! - `##FILTER`, `##ALT`, `##contig`, `##META`, `##SAMPLE` and from VCF
//!   4.3 `##PEDIGREE` keep every key in order (`VCF4Parser.parseLine`: a
//!   repeated key replaces the earlier value in its place). A `##contig`
//!   whose `ID` an earlier one gave stays a line; the dictionary takes the
//!   first.
//! - Any other `##` line with a `=` is a key and a value; one without is
//!   dropped. The `##fileformat` line is not kept.
//!
//! Writing (`VCFWriter.writeHeader`): `##fileformat=VCFv4.2` first, then
//! the lines in sorted order, each once: contig lines by their place among
//! the contig lines, every other pair of lines by their text
//! (`VCFHeaderLine.compareTo`, `String.compareTo`). A value is quoted when
//! it holds a comma or a space or its key is `Description`, `Source` or
//! `Version`; a quote inside not after a backslash gets one
//! (`escapeQuotes`). Then the column line, with `FORMAT` and the samples
//! when the header names samples, each once.

use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};
use std::io::BufRead;

use super::site_header::{self, RawHeader, SiteHeader, after, column_samples, parse_fields};
use super::{Contig, Dictionary, SequenceRecord};

/// The `Number` of an `##INFO` or `##FORMAT` line (`VCFHeaderLineCount`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Count {
    Fixed(i32),
    /// One per alternate allele.
    A,
    /// One per allele.
    R,
    /// One per genotype.
    G,
    /// `.`: any number.
    Unbounded,
}

impl Count {
    fn parse(text: &str) -> Option<Self> {
        match text {
            "A" => Some(Self::A),
            "R" => Some(Self::R),
            "G" => Some(Self::G),
            "." => Some(Self::Unbounded),
            _ => crate::java::parse_integer(text, 32)
                .ok()
                .map(|n| Self::Fixed(n as i32)),
        }
    }

    fn text(self) -> String {
        match self {
            Self::Fixed(n) => n.to_string(),
            Self::A => "A".to_owned(),
            Self::R => "R".to_owned(),
            Self::G => "G".to_owned(),
            Self::Unbounded => ".".to_owned(),
        }
    }

    /// `VCFCompoundHeaderLine.getCount(VariantContext)` for a record with
    /// `alleles` alleles (the reference included) and a largest ploidy of
    /// `ploidy`: -1 for `.`.
    pub fn values(self, alleles: usize, ploidy: usize) -> i64 {
        match self {
            Self::Fixed(n) => i64::from(n),
            Self::A => alleles as i64 - 1,
            Self::R => alleles as i64,
            Self::G => likelihoods(alleles, ploidy),
            Self::Unbounded => -1,
        }
    }
}

/// `GenotypeLikelihoods.numLikelihoods`: the genotypes of `ploidy` alleles
/// drawn from `alleles`, `C(alleles + ploidy - 1, ploidy)`.
fn likelihoods(alleles: usize, ploidy: usize) -> i64 {
    let n = (alleles + ploidy).saturating_sub(1) as i64;
    let k = ploidy as i64;
    let mut result: i64 = 1;
    for i in 0..k {
        result = result.saturating_mul(n - i) / (i + 1);
    }
    result
}

/// The `Type` of an `##INFO` or `##FORMAT` line (`VCFHeaderLineType`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ValueType {
    Integer,
    Float,
    Flag,
    Character,
    String,
}

impl ValueType {
    /// The type named `text`; any other name reads as `String`.
    fn of(text: &str) -> Self {
        match text {
            "Integer" => Self::Integer,
            "Float" => Self::Float,
            "Flag" => Self::Flag,
            "Character" => Self::Character,
            _ => Self::String,
        }
    }
}

/// What an `##INFO` or `##FORMAT` line declares.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Definition {
    pub count: Count,
    pub flag: bool,
    pub ty: ValueType,
}

/// One kept header line.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) enum Line {
    /// `##INFO` or `##FORMAT`.
    Compound {
        key: &'static str,
        id: String,
        count: Count,
        ty: String,
        description: String,
        source: Option<String>,
        version: Option<String>,
    },
    /// A line of `<key=value,...>` pairs; `contig` is its place among the
    /// contig lines.
    Structured {
        key: String,
        fields: Vec<(String, String)>,
        contig: Option<usize>,
    },
    /// `##key=value`.
    Other { key: String, value: String },
}

/// `VCFHeaderLine.escapeQuotes`: `replaceAll("([^\\\\])\"", "$1\\\\\"")`,
/// a quote after any character but a backslash gets a backslash; matches
/// do not overlap, so of two quotes in a row only the first gets one.
fn escape_quotes(value: &str) -> String {
    let chars: Vec<char> = value.chars().collect();
    let mut out = String::with_capacity(value.len());
    let mut i = 0;
    while i < chars.len() {
        if i + 1 < chars.len() && chars[i] != '\\' && chars[i + 1] == '"' {
            out.push(chars[i]);
            out.push('\\');
            out.push('"');
            i += 2;
        } else {
            out.push(chars[i]);
            i += 1;
        }
    }
    out
}

/// `VCFHeaderLine.toStringEncoding(Map)`.
fn encode_fields(fields: &[(&str, &str)]) -> String {
    let mut out = String::from("<");
    for (i, (key, value)) in fields.iter().enumerate() {
        if i > 0 {
            out.push(',');
        }
        out.push_str(key);
        out.push('=');
        let quoted = value.contains(',')
            || value.contains(' ')
            || matches!(*key, "Description" | "Source" | "Version");
        if quoted {
            out.push('"');
            out.push_str(&escape_quotes(value));
            out.push('"');
        } else {
            out.push_str(value);
        }
    }
    out.push('>');
    out
}

impl Line {
    /// `toString`: the line without its `##`.
    pub(super) fn text(&self) -> String {
        match self {
            Self::Compound {
                key,
                id,
                count,
                ty,
                description,
                source,
                version,
            } => {
                let count = count.text();
                let mut fields = vec![
                    ("ID", id.as_str()),
                    ("Number", count.as_str()),
                    ("Type", ty.as_str()),
                    ("Description", description.as_str()),
                ];
                if let Some(source) = source {
                    fields.push(("Source", source));
                }
                if let Some(version) = version {
                    fields.push(("Version", version));
                }
                format!("{key}={}", encode_fields(&fields))
            }
            Self::Structured { key, fields, .. } => {
                let pairs: Vec<(&str, &str)> = fields
                    .iter()
                    .map(|(k, v)| (k.as_str(), v.as_str()))
                    .collect();
                format!("{key}={}", encode_fields(&pairs))
            }
            Self::Other { key, value } => format!("{key}={value}"),
        }
    }
}

/// A `##FILTER`, `##INFO` or `##FORMAT` line a tool adds to a header it
/// read ([`VcfHeader::add_if_absent`], [`VcfHeader::with_added`]). The
/// text is written as htsjdk writes a line it made: no `Source`, no
/// `Version`, no repair to the standard line.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum StructuredLine {
    Filter {
        id: String,
        description: String,
    },
    Info {
        id: String,
        number: Count,
        ty: String,
        description: String,
    },
    Format {
        id: String,
        number: Count,
        ty: String,
        description: String,
    },
}

impl StructuredLine {
    /// The standard `##FORMAT` line of `id` (`VCFStandardHeaderLines`),
    /// as `addStandardFormatLines` adds it; `None` for an `id` with none.
    pub fn standard_format(id: &str) -> Option<Self> {
        STANDARD
            .iter()
            .find(|(key, standard, ..)| *key == "FORMAT" && *standard == id)
            .map(|(_, id, number, ty, description)| Self::Format {
                id: (*id).to_owned(),
                number: *number,
                ty: (*ty).to_owned(),
                description: (*description).to_owned(),
            })
    }

    fn line(&self) -> Line {
        let compound =
            |key, id: &String, number: &Count, ty: &String, description: &String| Line::Compound {
                key,
                id: id.clone(),
                count: *number,
                ty: ty.clone(),
                description: description.clone(),
                source: None,
                version: None,
            };
        match self {
            Self::Filter { id, description } => Line::Structured {
                key: "FILTER".to_owned(),
                fields: vec![
                    ("ID".to_owned(), id.clone()),
                    ("Description".to_owned(), description.clone()),
                ],
                contig: None,
            },
            Self::Info {
                id,
                number,
                ty,
                description,
            } => compound("INFO", id, number, ty, description),
            Self::Format {
                id,
                number,
                ty,
                description,
            } => compound("FORMAT", id, number, ty, description),
        }
    }
}

/// The standard lines of `VCFStandardHeaderLines`: key, ID, count, type,
/// description.
const STANDARD: [(&str, &str, Count, &str, &str); 18] = [
    ("FORMAT", "GT", Count::Fixed(1), "String", "Genotype"),
    (
        "FORMAT",
        "GQ",
        Count::Fixed(1),
        "Integer",
        "Genotype Quality",
    ),
    (
        "FORMAT",
        "DP",
        Count::Fixed(1),
        "Integer",
        "Approximate read depth (reads with MQ=255 or with bad mates are filtered)",
    ),
    (
        "FORMAT",
        "PL",
        Count::G,
        "Integer",
        "Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification",
    ),
    (
        "FORMAT",
        "AD",
        Count::R,
        "Integer",
        "Allelic depths for the ref and alt alleles in the order listed",
    ),
    (
        "FORMAT",
        "FT",
        Count::Unbounded,
        "String",
        "Genotype-level filter",
    ),
    (
        "FORMAT",
        "PS",
        Count::Fixed(1),
        "Integer",
        "Phasing set (typically the position of the first variant in the set)",
    ),
    (
        "FORMAT",
        "PQ",
        Count::Fixed(1),
        "Float",
        "Read-backed phasing quality",
    ),
    (
        "INFO",
        "END",
        Count::Fixed(1),
        "Integer",
        "Stop position of the interval",
    ),
    ("INFO", "DB", Count::Fixed(0), "Flag", "dbSNP Membership"),
    (
        "INFO",
        "DP",
        Count::Fixed(1),
        "Integer",
        "Approximate read depth; some reads may have been filtered",
    ),
    ("INFO", "SB", Count::Fixed(1), "Float", "Strand Bias"),
    (
        "INFO",
        "AF",
        Count::A,
        "Float",
        "Allele Frequency, for each ALT allele, in the same order as listed",
    ),
    (
        "INFO",
        "AC",
        Count::A,
        "Integer",
        "Allele count in genotypes, for each ALT allele, in the same order as listed",
    ),
    (
        "INFO",
        "AN",
        Count::Fixed(1),
        "Integer",
        "Total number of alleles in called genotypes",
    ),
    (
        "INFO",
        "MQ0",
        Count::Fixed(1),
        "Integer",
        "Total Mapping Quality Zero Reads",
    ),
    (
        "INFO",
        "MQ",
        Count::Fixed(1),
        "Float",
        "RMS Mapping Quality",
    ),
    ("INFO", "SOMATIC", Count::Fixed(0), "Flag", "Somatic event"),
];

/// `Standards.repair`: the standard line in place of `line` when their
/// count kind, fixed count or type differ.
fn repair(line: Line) -> Line {
    let Line::Compound {
        key, id, count, ty, ..
    } = &line
    else {
        return line;
    };
    let Some((_, _, standard_count, standard_ty, description)) = STANDARD
        .iter()
        .find(|(k, i, ..)| k == key && i == id)
        .copied()
    else {
        return line;
    };
    let same_kind = std::mem::discriminant(count) == std::mem::discriminant(&standard_count);
    let bad_count = same_kind && *count != standard_count;
    if same_kind && !bad_count && ty == standard_ty {
        return line;
    }
    Line::Compound {
        key,
        id: id.clone(),
        count: standard_count,
        ty: standard_ty.to_owned(),
        description: description.to_owned(),
        source: None,
        version: None,
    }
}

/// The text htsjdk puts in place of a missing `Description`.
const NO_DESCRIPTION: &str = "Not provided in original VCF header";

/// `##INFO` or `##FORMAT` (`VCFCompoundHeaderLine`): the checks are
/// [`site_header::parse_without_contigs`]'s, made before.
fn compound(key: &'static str, text: &str, minor: u8) -> Result<Line, String> {
    compound_as_given(key, text, minor).map(repair)
}

/// [`compound`] without the repair to the standard line: a line read back
/// from the text it is written as.
fn compound_as_given(key: &'static str, text: &str, minor: u8) -> Result<Line, String> {
    let recommended: &[&str] = if minor >= 2 {
        &["Source", "Version"]
    } else {
        &[]
    };
    let fields = parse_fields(
        text,
        Some(&["ID", "Number", "Type", "Description"]),
        recommended,
    )?;
    let get = |name: &str| {
        fields
            .iter()
            .find(|(k, _)| k == name)
            .map(|(_, v)| v.clone())
    };
    let ty = get("Type").unwrap_or_default();
    let mut count = get("Number")
        .as_deref()
        .and_then(Count::parse)
        .unwrap_or(Count::Unbounded);
    if ty == "Flag" && matches!(count, Count::Fixed(_)) {
        count = Count::Fixed(0);
    }
    Ok(Line::Compound {
        key,
        id: get("ID").unwrap_or_default(),
        count,
        ty,
        description: get("Description").unwrap_or_else(|| NO_DESCRIPTION.to_owned()),
        // htsjdk keeps `Source` and `Version` from VCF 4.2 on.
        source: get("Source").filter(|_| minor >= 2),
        version: get("Version").filter(|_| minor >= 2),
    })
}

/// A kept line read back from the text it is written as (`text`, without
/// its `##`): `contig` is its place among the contig lines from 1, 0 for
/// any other line. No standard line is put in its place.
fn parse_written(text: &str, contig: u32, minor: u8) -> Result<Line, String> {
    let line = format!("##{text}");
    if contig > 0 {
        return Ok(Line::Structured {
            key: "contig".to_owned(),
            fields: parse_fields(after(&line, 9)?, None, &[])?,
            contig: Some(contig as usize),
        });
    }
    if line.starts_with("##INFO") {
        return compound_as_given("INFO", after(&line, 7)?, 2);
    }
    if line.starts_with("##FORMAT") {
        return compound_as_given("FORMAT", after(&line, 9)?, 2);
    }
    if let Some((key, skip)) = structured_key(&line, minor) {
        return Ok(Line::Structured {
            key: key.to_owned(),
            fields: parse_fields(after(&line, skip)?, None, &[])?,
            contig: None,
        });
    }
    let (key, value) = text.split_once('=').unwrap_or((text, ""));
    Ok(Line::Other {
        key: key.to_owned(),
        value: value.to_owned(),
    })
}

/// One line of a header as `VCFUtils.smartMergeHeaders` takes it
/// ([`VcfHeader::sorted_lines`]): the line and its place among the contig
/// lines of its header (0 for another line), which it keeps in the
/// merged header.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct HeaderLine {
    pub(super) line: Line,
    pub(super) contig: u32,
}

impl HeaderLine {
    /// `toString`: the line without its `##`.
    pub fn text(&self) -> String {
        self.line.text()
    }

    /// `VCFHeaderLine.getKey`: `INFO`, `FORMAT`, `contig`, `FILTER`, the
    /// key of another line.
    pub fn key(&self) -> &str {
        match &self.line {
            Line::Compound { key, .. } => key,
            Line::Structured { key, .. } | Line::Other { key, .. } => key,
        }
    }

    /// The `ID` of a line of `<...>` pairs (`VCFIDHeaderLine`), `None` for
    /// a `##key=value` line.
    pub fn id(&self) -> Option<String> {
        match &self.line {
            Line::Compound { id, .. } => Some(id.clone()),
            Line::Structured { fields, .. } => Some(value(fields, "ID").unwrap_or_default()),
            Line::Other { .. } => None,
        }
    }
}

/// One kept line as written, without its `##`: its bytes in
/// [`VcfHeader::text`], and `contig`, its place among the `##contig` lines
/// from 1, 0 for any other line.
#[derive(Clone, Copy, Debug)]
struct Written {
    contig: u32,
    start: u32,
    end: u32,
}

/// The header a VCF writer writes, with what its encoder looks up. Each
/// kept line is held once, as the text it is written as, in one buffer
/// with 12 bytes of offsets per line; the site rules hold no contig line
/// (the dictionary does). The raw lines are freed as they are read, so a
/// header of `n` lines of `b` bytes costs about `2b + 100n` bytes at its
/// peak (docs/chaining.md section 33).
#[derive(Clone, Debug)]
pub struct VcfHeader {
    text: String,
    lines: Vec<Written>,
    samples: Vec<String>,
    minor: u8,
    site: SiteHeader,
    infos: HashMap<String, Definition>,
    formats: HashMap<String, Definition>,
    filters: HashSet<String>,
    dictionary: Dictionary,
}

/// Keep the first contig of each name, in order: the dictionary takes the
/// first `##contig` line of each `ID`. A sort of 4-byte indexes finds the
/// repeats, so no second copy of the names is held.
fn first_of_each_name(dictionary: &mut Dictionary) {
    let mut order: Vec<u32> = (0..dictionary.len() as u32).collect();
    order.sort_by(|&a, &b| {
        dictionary[a as usize]
            .name
            .cmp(&dictionary[b as usize].name)
            .then(a.cmp(&b))
    });
    let mut keep = vec![true; dictionary.len()];
    for pair in order.windows(2) {
        if dictionary[pair[0] as usize].name == dictionary[pair[1] as usize].name {
            keep[pair[1] as usize] = false;
        }
    }
    let mut at = 0;
    dictionary.retain(|_| {
        at += 1;
        keep[at - 1]
    });
}

/// Java's `String.compareTo`: UTF-16 code units in order.
pub fn java_compare(a: &str, b: &str) -> Ordering {
    a.encode_utf16().cmp(b.encode_utf16())
}

impl VcfHeader {
    /// Read the header of `reader` as `VCFCodec` reads it, leaving the
    /// reader at the first record.
    pub fn read(reader: &mut impl BufRead) -> Result<Self, String> {
        Self::from_raw(site_header::read_raw(reader)?)
    }

    /// The header of `raw`, checked line by line; each raw line is freed
    /// once it is kept as written.
    pub fn from_raw(raw: RawHeader) -> Result<Self, String> {
        let site = site_header::parse_without_contigs(&raw)?;
        let RawHeader {
            lines: raw_lines,
            columns,
            minor,
        } = raw;
        // Sized from the lines read, so no buffer doubles past its need.
        let mut lines = Vec::with_capacity(raw_lines.len());
        let mut text = String::with_capacity(raw_lines.iter().map(String::len).sum());
        let mut dictionary = Vec::with_capacity(
            raw_lines
                .iter()
                .filter(|line| line.starts_with("##contig"))
                .count(),
        );
        let mut contig_lines = 0usize;
        let mut header = Self {
            text: String::new(),
            lines: Vec::new(),
            samples: column_samples(&columns)?,
            minor,
            site,
            infos: HashMap::new(),
            formats: HashMap::new(),
            filters: HashSet::new(),
            dictionary: Vec::new(),
        };
        for line in raw_lines {
            let line = line.as_str();
            let kept = if line.starts_with("##INFO") {
                Some(compound("INFO", after(line, 7)?, minor)?)
            } else if line.starts_with("##FORMAT") {
                Some(compound("FORMAT", after(line, 9)?, minor)?)
            } else if line.starts_with("##contig") {
                let fields = parse_fields(after(line, 9)?, None, &[])?;
                dictionary.push(Contig {
                    name: value(&fields, "ID").unwrap_or_default(),
                    length: value(&fields, "length").and_then(|l| l.parse().ok()),
                });
                contig_lines += 1;
                Some(Line::Structured {
                    key: "contig".to_owned(),
                    fields,
                    contig: Some(contig_lines),
                })
            } else if let Some((key, skip)) = structured_key(line, minor) {
                Some(Line::Structured {
                    key: key.to_owned(),
                    fields: parse_fields(after(line, skip)?, None, &[])?,
                    contig: None,
                })
            } else {
                line.find('=').and_then(|equals| {
                    let key = &line[2..equals];
                    (!matches!(key, "fileformat" | "format")).then(|| Line::Other {
                        key: key.to_owned(),
                        value: line[equals + 1..].to_owned(),
                    })
                })
            };
            if let Some(line) = kept {
                header.index(&line);
                let contig = match &line {
                    Line::Structured {
                        contig: Some(rank), ..
                    } => u32::try_from(*rank).unwrap_or(u32::MAX),
                    _ => 0,
                };
                let start = text.len();
                text.push_str(&line.text());
                let offset = |at: usize| {
                    u32::try_from(at).map_err(|_| "the VCF header is over 4 GiB".to_owned())
                };
                lines.push(Written {
                    contig,
                    start: offset(start)?,
                    end: offset(text.len())?,
                });
            }
        }
        first_of_each_name(&mut dictionary);
        lines.shrink_to_fit();
        text.shrink_to_fit();
        dictionary.shrink_to_fit();
        header.text = text;
        header.lines = lines;
        header.dictionary = dictionary;
        Ok(header)
    }

    /// The text of a kept line, without its `##`.
    fn line(&self, line: Written) -> &str {
        &self.text[line.start as usize..line.end as usize]
    }

    /// Keep `text` as one more line, `contig` its place among the contig
    /// lines from 1 (0 for any other line).
    fn push_text(&mut self, contig: u32, text: &str) -> Result<(), String> {
        let offset =
            |at: usize| u32::try_from(at).map_err(|_| "the VCF header is over 4 GiB".to_owned());
        let start = offset(self.text.len())?;
        self.text.push_str(text);
        let end = offset(self.text.len())?;
        self.lines.push(Written { contig, start, end });
        Ok(())
    }

    /// Keep `line`: its lookups when its `ID` is new, its text as one more
    /// line.
    fn push_line(&mut self, line: &Line) -> Result<(), String> {
        self.index(line);
        self.push_text(0, &line.text())
    }

    /// `VCFHeader.setSequenceDictionary`: every `##contig` line dropped,
    /// then one per record in order (`ID`, `length`, and `assembly` when
    /// the record has one, quoted as `toStringEncoding` quotes), ranked by
    /// their place, so they are written in the dictionary's order. The
    /// dictionary and the site reader's contigs become the records'.
    pub fn set_sequence_dictionary(&mut self, contigs: &[SequenceRecord]) -> Result<(), String> {
        let old_text = std::mem::take(&mut self.text);
        let old_lines = std::mem::take(&mut self.lines);
        self.text.reserve(old_text.len());
        for written in old_lines.into_iter().filter(|w| w.contig == 0) {
            self.push_text(0, &old_text[written.start as usize..written.end as usize])?;
        }
        drop(old_text);
        self.dictionary.clear();
        self.site.contigs.clear();
        for (rank, record) in contigs.iter().enumerate() {
            let length = record.length.to_string();
            let mut fields = vec![
                ("ID".to_owned(), record.name.clone()),
                ("length".to_owned(), length.clone()),
            ];
            if let Some(assembly) = &record.assembly {
                fields.push(("assembly".to_owned(), assembly.clone()));
            }
            let line = Line::Structured {
                key: "contig".to_owned(),
                fields,
                contig: Some(rank + 1),
            };
            let rank = u32::try_from(rank + 1).unwrap_or(u32::MAX);
            self.push_text(rank, &line.text())?;
            self.dictionary.push(Contig {
                name: record.name.clone(),
                length: Some(i64::from(record.length)),
            });
            self.site.contigs.push(site_header::ContigLine {
                id: record.name.clone(),
                length: Some(length),
                assembly: record.assembly.clone(),
            });
        }
        Ok(())
    }

    /// `VCFHeader.addMetaDataLine` for a line made by a tool: added only
    /// when no line of its kind holds its `ID` (the first line of an `ID`
    /// wins). True when it was added.
    pub fn add_if_absent(&mut self, line: StructuredLine) -> bool {
        let present = match &line {
            StructuredLine::Filter { id, .. } => self.filters.contains(id),
            StructuredLine::Info { id, .. } => self.infos.contains_key(id),
            StructuredLine::Format { id, .. } => self.formats.contains_key(id),
        };
        !present && self.push_line(&line.line()).is_ok()
    }

    /// `new VCFHeader(lines, samples)` over a `HashSet` of this header's
    /// lines and `lines`: a line whose text this header holds is held
    /// once; one of a held `ID` with other text is one more line, the
    /// lookups keeping the first.
    pub fn with_added(&self, lines: &[StructuredLine]) -> Self {
        let mut header = self.clone();
        for line in lines {
            let line = line.line();
            let text = line.text();
            let held = header
                .lines
                .iter()
                .any(|w| w.contig == 0 && header.line(*w) == text);
            if !held {
                // The text of a header is far under 4 GiB.
                let _ = header.push_line(&line);
            }
        }
        header
    }

    /// `VCFHeader.addMetaDataLine(new VCFHeaderLine(key, value))`: a
    /// `##key=value` line, added only when no kept line has `key`. True
    /// when it was added.
    pub fn add_other_if_absent(&mut self, key: &str, value: &str) -> bool {
        let prefix = format!("{key}=");
        let held = self
            .lines
            .iter()
            .any(|w| w.contig == 0 && self.line(*w).starts_with(&prefix));
        !held
            && self
                .push_line(&Line::Other {
                    key: key.to_owned(),
                    value: value.to_owned(),
                })
                .is_ok()
    }

    /// The lookups of the encoder: the first line of each `ID`.
    fn index(&mut self, line: &Line) {
        match line {
            Line::Compound {
                key, id, count, ty, ..
            } => {
                let map = if *key == "INFO" {
                    &mut self.infos
                } else {
                    &mut self.formats
                };
                if !map.contains_key(id) {
                    map.insert(
                        id.clone(),
                        Definition {
                            count: *count,
                            flag: ty == "Flag",
                            ty: ValueType::of(ty),
                        },
                    );
                }
            }
            Line::Structured { key, fields, .. } if key == "FILTER" => {
                if let Some(id) = value(fields, "ID") {
                    self.filters.insert(id);
                }
            }
            _ => {}
        }
    }

    /// The sample names, each once, in column order.
    pub fn samples(&self) -> &[String] {
        &self.samples
    }

    /// The same lines with `samples` as the sample columns:
    /// `new VCFHeader(getMetaDataInInputOrder(), samples)`.
    pub fn with_samples(&self, samples: Vec<String>) -> Self {
        let mut header = self.clone();
        header.set_samples(samples);
        header
    }

    /// [`VcfHeader::with_samples`] in place.
    pub fn set_samples(&mut self, samples: Vec<String>) {
        self.site.samples.clone_from(&samples);
        self.samples = samples;
    }

    /// The minor version of `VCFv4.N` the input named.
    pub fn minor(&self) -> u8 {
        self.minor
    }

    /// What the site reader of [`super::site`] needs.
    pub fn site(&self) -> &SiteHeader {
        &self.site
    }

    /// The `##contig` lines as a dictionary, `None` without any.
    pub fn dictionary(&self) -> Option<&Dictionary> {
        (!self.dictionary.is_empty()).then_some(&self.dictionary)
    }

    /// The header a reader of the file [`crate::vcf_writer::VcfWriter`]
    /// writes under `self` gets: the text as ISO-8859-1 bytes read back as
    /// UTF-8, `VCFv4.2`, the lines in written order. A chain hands this on
    /// after a transform, so the steps behind it read what they would read
    /// from the transform's file.
    ///
    /// The lines go straight to [`VcfHeader::from_raw`], each split where
    /// the reader splits it (`\n`, `\r`, `\r\n`), so no copy of the whole
    /// text is held beside them.
    pub fn reread(&self) -> Result<Self, String> {
        // The lines this header writes: its own, the version and the columns.
        let mut lines: Vec<String> = Vec::with_capacity(self.lines.len() + 2);
        let mut current = String::new();
        let mut after_cr = false;
        self.each_line(&mut |piece| {
            let piece = crate::java::iso_8859_1(piece);
            let piece = crate::java::decode_utf8(&piece);
            for c in piece.chars() {
                match c {
                    '\n' if after_cr => {}
                    '\n' | '\r' => {
                        // Each line at its own length: the buffer is reused.
                        lines.push(current.as_str().to_owned());
                        current.clear();
                    }
                    _ => current.push(c),
                }
                after_cr = c == '\r';
            }
            Ok(())
        })
        .map_err(|e| e.to_string())?;
        let Some(at) = lines.iter().position(|line| !line.starts_with("##")) else {
            return Err("the written header has no column line".to_owned());
        };
        lines.truncate(at + 1);
        let columns = lines.pop().unwrap_or_default();
        Self::from_raw(RawHeader {
            lines,
            columns,
            minor: 2,
        })
    }

    /// What a reader of the file [`crate::vcf_writer::VcfWriter`] writes
    /// under `self` reads: [`VcfHeader::reread`], with no second copy of
    /// the lines for a header of ASCII text. Writing such a header changes
    /// no character, so its kept lines read back as written; only the
    /// version (4.2) and what the reader takes from the first line of each
    /// `ID` in written order change: the `INFO`, `FORMAT` and `FILTER`
    /// lookups and the `END` flag of the site reader. Those are read again
    /// from the written lines.
    ///
    /// `None` when that is `self` (a `VCFv4.2` header whose lookups read
    /// back the same), so the caller keeps its copy.
    pub fn read_back(&self) -> Result<Option<Self>, String> {
        if !self.is_ascii() {
            return self.reread().map(Some);
        }
        let mut lookups = Self {
            text: String::new(),
            lines: Vec::new(),
            samples: Vec::new(),
            minor: 2,
            site: SiteHeader::default(),
            infos: HashMap::new(),
            formats: HashMap::new(),
            filters: HashSet::new(),
            dictionary: Vec::new(),
        };
        for written in self.written_lines() {
            let text = self.line(written);
            let parsed = if text.starts_with("INFO") || text.starts_with("FORMAT") {
                let line = format!("##{text}");
                if text.starts_with("INFO") {
                    compound("INFO", after(&line, 7)?, 2)?
                } else {
                    compound("FORMAT", after(&line, 9)?, 2)?
                }
            } else if text.starts_with("FILTER") {
                let line = format!("##{text}");
                let Some((key, skip)) = structured_key(&line, 2) else {
                    continue;
                };
                Line::Structured {
                    key: key.to_owned(),
                    fields: parse_fields(after(&line, skip)?, None, &[])?,
                    contig: None,
                }
            } else {
                continue;
            };
            lookups.index(&parsed);
        }
        let end_is_flag = lookups.info("END").is_some_and(|d| d.flag);
        if self.minor == 2
            && end_is_flag == self.site.end_is_flag
            && lookups.infos == self.infos
            && lookups.formats == self.formats
            && lookups.filters == self.filters
        {
            return Ok(None);
        }
        let mut header = self.clone();
        header.minor = 2;
        header.site.minor = 2;
        header.site.end_is_flag = end_is_flag;
        header.infos = lookups.infos;
        header.formats = lookups.formats;
        header.filters = lookups.filters;
        Ok(Some(header))
    }

    /// True when the header's text is ASCII, so writing it as ISO-8859-1
    /// and reading it back as UTF-8 changes no character.
    pub fn is_ascii(&self) -> bool {
        self.text.is_ascii() && self.samples.iter().all(|s| s.is_ascii())
    }

    /// `VCFHeader.getSequenceDictionary` builds a `SAMSequenceRecord` per
    /// `##contig` line, which checks its name: the first `ID` outside the
    /// SAM name pattern fails with htsjdk's message. `MakeSitesOnlyVcf`
    /// always asks for the dictionary, `SplitVcfs` without
    /// `SEQUENCE_DICTIONARY`.
    pub fn check_contig_names(&self) -> Result<(), String> {
        match self
            .dictionary
            .iter()
            .find(|contig| !crate::create_sequence_dictionary::legal_name(&contig.name))
        {
            Some(contig) => Err(format!(
                "Sequence name '{}' doesn't match regex: '{}'",
                contig.name,
                crate::create_sequence_dictionary::NAME_PATTERN
            )),
            None => Ok(()),
        }
    }

    /// The lines a `java.util.HashSet` of this header's lines holds: each
    /// kept line once (two lines of one text are one), the
    /// `##fileformat` line among them, as `getMetaDataInInputOrder` gives
    /// them.
    pub fn java_line_count(&self) -> usize {
        self.written_lines().len() + 1
    }

    /// Each `##contig` line in file order: its name (the `ID`) and
    /// `VCFContigHeaderLine.hashCode` of the line as the codec read it, the
    /// `n`th line numbered `n - 1`: `VCFHeaderLine` of key `contig` and an
    /// empty value, the name, the hash of the `LinkedHashMap` of its
    /// fields (the sum of `key.hashCode() ^ value.hashCode()`, a repeated
    /// key holding its last value), the number.
    pub fn contig_hashes(&self) -> Vec<(String, i32)> {
        let hash = crate::java::string_hash_code;
        let mut lines: Vec<Written> = self
            .lines
            .iter()
            .copied()
            .filter(|w| w.contig > 0)
            .collect();
        lines.sort_by_key(|w| w.contig);
        lines
            .iter()
            .enumerate()
            .filter_map(|(index, written)| {
                let line = format!("##{}", self.line(*written));
                let fields = parse_fields(after(&line, 9).ok()?, None, &[]).ok()?;
                let mut map: Vec<(&str, &str)> = Vec::with_capacity(fields.len());
                for (key, value) in &fields {
                    match map.iter_mut().find(|(k, _)| *k == key.as_str()) {
                        Some(held) => held.1 = value.as_str(),
                        None => map.push((key.as_str(), value.as_str())),
                    }
                }
                let name = value(&fields, "ID").unwrap_or_default();
                let fields_hash = map
                    .iter()
                    .fold(0i32, |sum, (k, v)| sum.wrapping_add(hash(k) ^ hash(v)));
                let line_hash = hash("contig").wrapping_mul(31);
                let simple = line_hash
                    .wrapping_mul(31)
                    .wrapping_add(hash(&name))
                    .wrapping_mul(31)
                    .wrapping_add(fields_hash);
                let index = i32::try_from(index).unwrap_or(i32::MAX);
                Some((name, simple.wrapping_mul(31).wrapping_add(index)))
            })
            .collect()
    }

    pub fn info(&self, id: &str) -> Option<&Definition> {
        self.infos.get(id)
    }

    /// The `contigIndex` htsjdk's codec gives each `##contig` line, its
    /// place among them from 0, for the first line of each `ID`, in that
    /// order: what `VariantContextComparator` is built from.
    pub fn contig_ranks(&self) -> Vec<(String, u32)> {
        let mut lines: Vec<Written> = self
            .lines
            .iter()
            .copied()
            .filter(|w| w.contig > 0)
            .collect();
        lines.sort_by_key(|w| w.contig);
        let mut seen = HashSet::with_capacity(lines.len());
        lines
            .iter()
            .filter_map(|written| {
                let line = format!("##{}", self.line(*written));
                let fields = parse_fields(after(&line, 9).ok()?, None, &[]).ok()?;
                let name = value(&fields, "ID").unwrap_or_default();
                seen.insert(name.clone())
                    .then(|| (name, written.contig - 1))
            })
            .collect()
    }

    /// The `##contig` lines as [`VcfHeader::contig_ranks`] orders them,
    /// each with its `length` text and `assembly`: what
    /// `getSequenceDictionary` builds its records from.
    pub fn contig_lines(&self) -> Vec<site_header::ContigLine> {
        let mut lines: Vec<Written> = self
            .lines
            .iter()
            .copied()
            .filter(|w| w.contig > 0)
            .collect();
        lines.sort_by_key(|w| w.contig);
        let mut seen = HashSet::with_capacity(lines.len());
        lines
            .iter()
            .filter_map(|written| {
                let line = format!("##{}", self.line(*written));
                let fields = parse_fields(after(&line, 9).ok()?, None, &[]).ok()?;
                let id = value(&fields, "ID").unwrap_or_default();
                seen.insert(id.clone()).then(|| site_header::ContigLine {
                    id,
                    length: value(&fields, "length"),
                    assembly: value(&fields, "assembly"),
                })
            })
            .collect()
    }

    /// `getMetaDataInSortedOrder` without its version line: each kept line
    /// once, in the order [`VcfHeader::each_line`] writes them, as
    /// `smartMergeHeaders` reads them.
    pub fn sorted_lines(&self) -> Result<Vec<HeaderLine>, String> {
        self.written_lines()
            .into_iter()
            .map(|written| {
                Ok(HeaderLine {
                    line: parse_written(self.line(written), written.contig, self.minor)?,
                    contig: written.contig,
                })
            })
            .collect()
    }

    /// `new VCFHeader(lines, samples)`: a header of no version (written as
    /// `VCFv4.2`, read by its rules) holding `lines` in order, each line
    /// as given (no standard line put in its place), a contig line at the
    /// place it held in its own header. The lookups take the first line
    /// of each `ID`, the dictionary the first contig line of each name.
    pub fn from_lines(lines: Vec<HeaderLine>, samples: Vec<String>) -> Result<Self, String> {
        let mut header = Self {
            text: String::new(),
            lines: Vec::with_capacity(lines.len()),
            samples: Vec::new(),
            minor: 2,
            site: SiteHeader {
                minor: 2,
                ..SiteHeader::default()
            },
            infos: HashMap::new(),
            formats: HashMap::new(),
            filters: HashSet::new(),
            dictionary: Vec::new(),
        };
        let mut dictionary = Vec::new();
        for HeaderLine { line, contig } in &lines {
            header.index(line);
            header.push_text(*contig, &line.text())?;
            if let Line::Structured {
                fields,
                contig: Some(_),
                ..
            } = line
            {
                let id = value(fields, "ID").unwrap_or_default();
                let length = value(fields, "length");
                dictionary.push(Contig {
                    name: id.clone(),
                    length: length.as_deref().and_then(|l| l.parse().ok()),
                });
                if !header.site.contigs.iter().any(|c| c.id == id) {
                    header.site.contigs.push(site_header::ContigLine {
                        id,
                        length,
                        assembly: value(fields, "assembly"),
                    });
                }
            }
        }
        first_of_each_name(&mut dictionary);
        header.dictionary = dictionary;
        header.site.end_is_flag = header.infos.get("END").is_some_and(|d| d.flag);
        header.set_samples(samples);
        // `checkForDeprecatedGenotypeLikelihoodsKey`: a `GL` format line with
        // no `PL` one gets the standard `PL` line.
        if header.formats.contains_key("GL")
            && let Some(pl) = StructuredLine::standard_format("PL")
        {
            header.add_if_absent(pl);
        }
        Ok(header)
    }

    pub fn format(&self, id: &str) -> Option<&Definition> {
        self.formats.get(id)
    }

    /// The `ID` of each `##FILTER`, `##INFO` and `##FORMAT` line in the
    /// order the header was read (`getMetaDataInInputOrder`), a line added
    /// later last, a repeated `ID` included: what
    /// `BCF2Utils.makeDictionary` walks.
    pub fn id_lines_in_input_order(&self) -> Vec<String> {
        self.lines
            .iter()
            .filter(|w| w.contig == 0)
            .filter_map(|w| {
                let text = self.line(*w);
                let kept = ["FILTER=<", "INFO=<", "FORMAT=<"]
                    .iter()
                    .any(|start| text.starts_with(start));
                kept.then(|| parse_written(text, 0, self.minor).ok())
                    .flatten()
                    .and_then(|line| HeaderLine { line, contig: 0 }.id())
            })
            .collect()
    }

    /// The `toString` of the first `##INFO` (`key` `INFO`) or `##FORMAT`
    /// line of `id`, without its `##`: what htsjdk's messages print of a
    /// header record.
    pub fn compound_line_text(&self, key: &str, id: &str) -> Option<String> {
        let start = format!("{key}=<");
        self.lines
            .iter()
            .filter(|w| w.contig == 0 && self.line(**w).starts_with(&start))
            .filter_map(|w| parse_written(self.line(*w), 0, self.minor).ok())
            .find(|line| matches!(line, Line::Compound { id: held, .. } if held == id))
            .map(|line| line.text())
    }

    /// Each line with an `ID` (`getIDHeaderLines`: `##INFO`, `##FORMAT`,
    /// `##FILTER`, `##contig` and the other `<...>` lines) as its key and
    /// `ID`, in the order the header holds them: what
    /// `BCF2Utils.headerLinesAreOrderedConsistently` compares.
    pub fn id_line_layout(&self) -> Vec<(String, String)> {
        self.lines
            .iter()
            .filter_map(|w| {
                let line = parse_written(self.line(*w), w.contig, self.minor).ok()?;
                let key = match &line {
                    Line::Compound { key, .. } => (*key).to_owned(),
                    Line::Structured { key, .. } => key.clone(),
                    Line::Other { .. } => return None,
                };
                let id = HeaderLine { line, contig: 0 }.id()?;
                Some((key, id))
            })
            .collect()
    }

    pub fn has_filter(&self, id: &str) -> bool {
        self.filters.contains(id)
    }

    /// The header text as `VCFWriter.writeHeader` writes it, each line
    /// ended by `\n`.
    pub fn text(&self) -> String {
        let mut out = String::new();
        self.each_line(&mut |line| {
            out.push_str(line);
            Ok(())
        })
        .unwrap_or_default();
        out
    }

    /// The kept lines in the order `VCFWriter.writeHeader` writes them,
    /// each once: contig lines by their place among the contig lines,
    /// every other pair by its text, two equal lines that are no contig
    /// written once (`TreeSet`). An index of 4 bytes per line is sorted.
    fn written_lines(&self) -> Vec<Written> {
        let mut order: Vec<u32> = (0..self.lines.len() as u32).collect();
        order.sort_by(|&a, &b| {
            let (a, b) = (self.lines[a as usize], self.lines[b as usize]);
            if a.contig > 0 && b.contig > 0 {
                a.contig.cmp(&b.contig)
            } else {
                java_compare(self.line(a), self.line(b))
            }
        });
        let mut written: Vec<Written> = Vec::with_capacity(order.len());
        // Two contig lines of one place are one in the `TreeSet`: only a
        // header merged from several ([`VcfHeader::from_lines`]) has them.
        let mut places = HashSet::new();
        for at in order {
            let line = self.lines[at as usize];
            if let Some(before) = written.last()
                && before.contig == 0
                && line.contig == 0
                && self.line(*before) == self.line(line)
            {
                continue;
            }
            if line.contig > 0 && !places.insert(line.contig) {
                continue;
            }
            written.push(line);
        }
        written
    }

    /// Hand `put` each piece of [`VcfHeader::text`] in order, so a writer
    /// never holds the whole text: the lines are sorted by an index of
    /// 4 bytes per line.
    pub fn each_line(
        &self,
        put: &mut dyn FnMut(&str) -> std::io::Result<()>,
    ) -> std::io::Result<()> {
        put("##fileformat=VCFv4.2\n")?;
        for line in self.written_lines() {
            put("##")?;
            put(self.line(line))?;
            put("\n")?;
        }
        put("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")?;
        if !self.samples.is_empty() {
            put("\tFORMAT")?;
            for sample in &self.samples {
                put("\t")?;
                put(sample)?;
            }
        }
        put("\n")
    }
}

/// The key and text start of a line of `<...>` pairs other than `INFO`,
/// `FORMAT` and `contig`, in the codec's order of tests.
fn structured_key(line: &str, minor: u8) -> Option<(&'static str, usize)> {
    if line.starts_with("##FILTER") {
        Some(("FILTER", 9))
    } else if line.starts_with("##ALT") {
        Some(("ALT", 6))
    } else if line.starts_with("##PEDIGREE") && minor >= 3 {
        Some(("PEDIGREE", 11))
    } else if line.starts_with("##META") {
        Some(("META", 7))
    } else if line.starts_with("##SAMPLE") {
        Some(("SAMPLE", 9))
    } else {
        None
    }
}

fn value(fields: &[(String, String)], key: &str) -> Option<String> {
    fields
        .iter()
        .find(|(k, _)| k == key)
        .map(|(_, v)| v.clone())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn header(text: &str) -> VcfHeader {
        VcfHeader::read(&mut text.as_bytes()).expect("a header")
    }

    const COLUMNS: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n";

    #[test]
    fn lines_are_sorted_repaired_and_kept_once() {
        let text = format!(
            "##fileformat=VCFv4.1\n##source=x y\n##contig=<ID=c2,length=3000>\n\
             ##contig=<ID=c1,length=5000>\n##contig=<ID=c2,length=1>\n\
             ##INFO=<ID=XT,Number=1,Type=String,Description=\"a\",Foo=bar>\n\
             ##INFO=<ID=NODESC,Number=1,Type=Integer>\n\
             ##FORMAT=<ID=FT,Number=1,Type=String,Description=\"Genotype filter\">\n\
             ##INFO=<ID=MQ,Number=1,Type=Integer,Description=\"mq\">\n\
             ##META=<ID=Assay,Values=[A, B]>\n##noequals\n##k=v\n##k=v\n{COLUMNS}"
        );
        let written = header(&text).text();
        assert_eq!(
            written,
            "##fileformat=VCFv4.2\n\
             ##FORMAT=<ID=FT,Number=.,Type=String,Description=\"Genotype-level filter\">\n\
             ##INFO=<ID=MQ,Number=1,Type=Float,Description=\"RMS Mapping Quality\">\n\
             ##INFO=<ID=NODESC,Number=1,Type=Integer,Description=\"Not provided in original VCF header\">\n\
             ##INFO=<ID=XT,Number=1,Type=String,Description=\"a\">\n\
             ##META=<ID=Assay,Values=B]>\n\
             ##contig=<ID=c2,length=3000>\n##contig=<ID=c1,length=5000>\n\
             ##contig=<ID=c2,length=1>\n##k=v\n##source=x y\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        );
    }

    /// The input and output headers of the inventory's
    /// `UpdateVcfSequenceDictionary` run `changed_dictionary`
    /// (`tests/concordance/vcf_headers.json`, Picard 3.5.0).
    const CALLS3_META: &str = "##fileformat=VCFv4.2\n\
        ##contig=<ID=c1,length=5000>\n##contig=<ID=c2,length=3000>\n##contig=<ID=c3,length=1000>\n\
        ##FILTER=<ID=LowQual,Description=\"Low quality\">\n\
        ##FILTER=<ID=q10,Description=\"Quality below 10\">\n\
        ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n\
        ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
        ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
        ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n\
        ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
        ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allele depths\">\n\
        ##FORMAT=<ID=FT,Number=1,Type=String,Description=\"Genotype filter\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n";

    fn record(name: &str, length: i32, assembly: Option<&str>) -> SequenceRecord {
        SequenceRecord {
            name: name.to_owned(),
            length,
            assembly: assembly.map(str::to_owned),
        }
    }

    #[test]
    fn set_sequence_dictionary_rewrites_contig_lines() {
        let mut read = header(CALLS3_META);
        read.set_sequence_dictionary(&[
            record("c1", 6000, None),
            record("c2", 3000, None),
            record("c3", 1000, None),
            record("c4", 500, None),
        ])
        .expect("set");
        assert_eq!(
            read.text(),
            "##fileformat=VCFv4.2\n\
             ##FILTER=<ID=LowQual,Description=\"Low quality\">\n\
             ##FILTER=<ID=q10,Description=\"Quality below 10\">\n\
             ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allele depths\">\n\
             ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
             ##FORMAT=<ID=FT,Number=.,Type=String,Description=\"Genotype-level filter\">\n\
             ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
             ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
             ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n\
             ##contig=<ID=c1,length=6000>\n##contig=<ID=c2,length=3000>\n\
             ##contig=<ID=c3,length=1000>\n##contig=<ID=c4,length=500>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n"
        );
        let names: Vec<(&str, Option<i64>)> = read
            .dictionary()
            .expect("a dictionary")
            .iter()
            .map(|c| (c.name.as_str(), c.length))
            .collect();
        assert_eq!(
            names,
            [
                ("c1", Some(6000)),
                ("c2", Some(3000)),
                ("c3", Some(1000)),
                ("c4", Some(500))
            ]
        );
        assert_eq!(read.site().contigs.len(), 4);
        assert_eq!(read.site().contigs[3].length.as_deref(), Some("500"));
        // Dictionary order, an assembly quoted when it holds a space, and
        // contig lines sorted among the others by text.
        read.set_sequence_dictionary(&[
            record("c3", 0, Some("GRC h 37")),
            record("ALT", 7, Some("b37")),
        ])
        .expect("set");
        let text = read.text();
        assert!(
            text.contains(
                "##contig=<ID=c3,length=0,assembly=\"GRC h 37\">\n\
                 ##contig=<ID=ALT,length=7,assembly=b37>\n#CHROM"
            ),
            "{text}"
        );
        assert_eq!(text.matches("##contig").count(), 2);
        // An empty dictionary leaves no contig line.
        read.set_sequence_dictionary(&[]).expect("set");
        assert!(read.dictionary().is_none());
        assert!(!read.text().contains("##contig"));
        // The written header reads back as written.
        let reread = read.reread().expect("reads back");
        assert_eq!(reread.text(), read.text());
    }

    #[test]
    fn add_if_absent_keeps_the_first() {
        let mut read = header(&format!(
            "##fileformat=VCFv4.2\n##FILTER=<ID=AlleleBalance,Description=\"mine\">\n{COLUMNS}"
        ));
        assert!(!read.add_if_absent(StructuredLine::Filter {
            id: "AlleleBalance".to_owned(),
            description: "Heterozygote allele balance below required threshold.".to_owned(),
        }));
        assert!(read.add_if_absent(StructuredLine::Filter {
            id: "LowQD".to_owned(),
            description: "Site exhibits QD value below a hard limit.".to_owned(),
        }));
        assert!(read.add_if_absent(StructuredLine::Format {
            id: "FT".to_owned(),
            number: Count::Unbounded,
            ty: "String".to_owned(),
            description: "Genotype filters.".to_owned(),
        }));
        assert!(!read.add_if_absent(StructuredLine::Format {
            id: "FT".to_owned(),
            number: Count::Fixed(1),
            ty: "String".to_owned(),
            description: "again".to_owned(),
        }));
        assert!(read.add_if_absent(StructuredLine::Info {
            id: "FL".to_owned(),
            number: Count::Fixed(0),
            ty: "Flag".to_owned(),
            description: "a flag".to_owned(),
        }));
        assert!(read.has_filter("LowQD"));
        assert_eq!(read.format("FT").map(|d| d.count), Some(Count::Unbounded));
        assert_eq!(read.info("FL").map(|d| d.flag), Some(true));
        assert_eq!(
            read.text(),
            format!(
                "##fileformat=VCFv4.2\n\
                 ##FILTER=<ID=AlleleBalance,Description=\"mine\">\n\
                 ##FILTER=<ID=LowQD,Description=\"Site exhibits QD value below a hard limit.\">\n\
                 ##FORMAT=<ID=FT,Number=.,Type=String,Description=\"Genotype filters.\">\n\
                 ##INFO=<ID=FL,Number=0,Type=Flag,Description=\"a flag\">\n{COLUMNS}"
            )
        );
        assert!(read.add_other_if_absent("GatherVcfs.comment", "b"));
        assert!(!read.add_other_if_absent("GatherVcfs.comment", "a"));
        assert!(read.text().contains("##GatherVcfs.comment=b\n"));
        assert!(!read.text().contains("comment=a"));
        let mut kept = header(&format!(
            "##fileformat=VCFv4.2\n##GatherVcfs.comment=old\n{COLUMNS}"
        ));
        assert!(!kept.add_other_if_absent("GatherVcfs.comment", "new"));
        assert!(kept.text().contains("##GatherVcfs.comment=old\n"));
    }

    /// `new VCFHeader(HashSet of lines, samples)` as FixVcfHeader builds it:
    /// a line whose text is already held is held once; one of the same
    /// `ID` with other text is a second line, the lookups keeping the first.
    #[test]
    fn with_added_keeps_each_text_once() {
        let read = header(CALLS3_META);
        let standard_gq = StructuredLine::Format {
            id: "GQ".to_owned(),
            number: Count::Fixed(1),
            ty: "Integer".to_owned(),
            description: "Genotype Quality".to_owned(),
        };
        let same_gt = StructuredLine::Format {
            id: "GT".to_owned(),
            number: Count::Fixed(1),
            ty: "String".to_owned(),
            description: "Genotype".to_owned(),
        };
        let new_info = StructuredLine::Info {
            id: "FLG".to_owned(),
            number: Count::Unbounded,
            ty: "String".to_owned(),
            description: "Missing description: this INFO field was added by Picard's FixVCFHeader"
                .to_owned(),
        };
        let added = read.with_added(&[standard_gq, same_gt, new_info]);
        let text = added.text();
        assert!(text.contains(
            "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">\n\
             ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n"
        ));
        assert_eq!(text.matches("##FORMAT=<ID=GT,").count(), 1);
        assert!(text.contains(
            "##INFO=<ID=FLG,Number=.,Type=String,Description=\"Missing description: this INFO \
             field was added by Picard's FixVCFHeader\">\n"
        ));
        assert_eq!(added.info("FLG").map(|d| d.flag), Some(false));
        // The header it was made from is unchanged.
        assert_eq!(read.text(), header(CALLS3_META).text());
    }

    #[test]
    fn quotes_are_escaped_as_htsjdk_escapes_them() {
        assert_eq!(escape_quotes("a\"b"), "a\\\"b");
        assert_eq!(escape_quotes("a\\\"b"), "a\\\"b");
        assert_eq!(escape_quotes("\"a"), "\"a");
        assert_eq!(escape_quotes("a\"\"b"), "a\\\"\"b");
    }

    #[test]
    fn genotype_counts_follow_the_alleles() {
        assert_eq!(Count::G.values(2, 2), 3);
        assert_eq!(Count::G.values(3, 2), 6);
        assert_eq!(Count::G.values(2, 1), 2);
        assert_eq!(Count::A.values(3, 2), 2);
        assert_eq!(Count::R.values(3, 2), 3);
    }

    #[test]
    fn read_back_equals_a_reread() {
        let body = "##source=x y\n##contig=<ID=c2,length=3000>\n##contig=<ID=c1,length=5000>\n\
             ##contig=<ID=c2,length=1>\n\
             ##INFO=<ID=XT,Number=1,Type=String,Description=\"a\",Foo=bar,Source=s,Version=3>\n\
             ##INFO=<ID=NODESC,Number=1,Type=Integer>\n\
             ##INFO=<ID=END,Number=1,Type=Flag,Description=\"e\">\n\
             ##FORMAT=<ID=FT,Number=1,Type=String,Description=\"Genotype filter\">\n\
             ##FORMAT=<ID=ZZ,Number=1,Type=String,Description=\"z\">\n\
             ##FORMAT=<ID=ZZ,Number=A,Type=Integer,Description=\"a\">\n\
             ##FILTER=<ID=q10,Description=\"low, \\\"q\\\"\">\n\
             ##INFO=<ID=MQ,Number=1,Type=Integer,Description=\"mq\">\n\
             ##META=<ID=Assay,Values=[A, B]>\n##PEDIGREE=<ID=c,Father=f,Mother=m>\n\
             ##SAMPLE=<ID=S1,Assay=WholeGenome>\n##ALT=<ID=DEL,Description=\"d\">\n\
             ##INFO=<ID=AA,Number=A,Type=Flag,Description=\"a\">\n\
             ##INFO=<ID=AA,Number=2,Type=Integer,Description=\"z\">\n\
             ##FILTER=<ID=q10,Description=\"again\">\n\
             ##noequals\n##k=v\n##k=v\n";
        for version in 0..=3 {
            for body in [body, ""] {
                let read = header(&format!("##fileformat=VCFv4.{version}\n{body}{COLUMNS}"));
                let fast = read
                    .read_back()
                    .expect("reads back")
                    .unwrap_or_else(|| read.clone());
                let reread = read.reread().expect("reads back");
                assert_eq!(fast.text(), reread.text(), "4.{version}");
                assert_eq!(fast.site(), reread.site(), "4.{version}");
                assert_eq!(fast.minor(), reread.minor());
                assert_eq!(fast.samples(), reread.samples());
                assert_eq!(fast.dictionary(), reread.dictionary());
                assert_eq!(fast.filters, reread.filters, "4.{version}");
                let keys: Vec<&String> = fast
                    .infos
                    .keys()
                    .chain(fast.formats.keys())
                    .chain(reread.infos.keys())
                    .chain(reread.formats.keys())
                    .collect();
                for key in keys {
                    assert_eq!(fast.info(key), reread.info(key), "4.{version} {key}");
                    assert_eq!(fast.format(key), reread.format(key), "4.{version} {key}");
                }
            }
        }
    }

    #[test]
    fn a_header_read_back_is_at_version_4_2_with_its_text_as_written() {
        let text = format!(
            "##fileformat=VCFv4.0\n##INFO=<ID=END,Number=1,Type=Flag,Description=\"e\">\n\
             ##INFO=<ID=AA,Number=A,Type=Flag,Description=\"a\">\n\
             ##INFO=<ID=AA,Number=2,Type=Integer,Description=\"z\">\n{COLUMNS}"
        );
        let read = header(&text);
        let reread = read.reread().expect("reads back");
        assert_eq!(reread.minor(), 2);
        assert_eq!(reread.text(), read.text());
        // The first AA line of the written order is the one a reader keeps.
        assert_eq!(read.info("AA").map(|d| d.flag), Some(true));
        assert_eq!(reread.info("AA").map(|d| d.flag), Some(false));
        assert!(!reread.site().end_is_flag);
        // Text a VCF cannot hold as ISO-8859-1 changes on the way back.
        let text = format!("##fileformat=VCFv4.2\n##source=caller \u{e9} \u{65e5}\n{COLUMNS}");
        let read = header(&text);
        assert!(!read.is_ascii());
        assert!(
            read.reread()
                .expect("reads back")
                .text()
                .contains("##source=caller \u{fffd} ?\n")
        );
    }
}
