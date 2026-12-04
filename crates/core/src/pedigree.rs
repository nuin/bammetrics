//! The pedigree and genotyping-array text inputs of wave W18, read as
//! Picard 3.5.0 reads them:
//!
//! - [`PedFile`] is `picard.pedigree.PedFile.fromFile`, the PED of
//!   `FindMendelianViolations`: `IOUtil.readLines` (gzip for a name ending
//!   `.gz`, `.gzip` or `.bfq`), each line split by `\\s+` or, in tab mode,
//!   by `\t`; a line without six fields skipped and handed back for Picard's
//!   ERROR line; sex through `Integer.parseInt`, phenotype through
//!   `Double.parseDouble` when it holds a `.`; rows in the `TreeMap` order of
//!   the individual id (`String.compareTo`), a later line of an id
//!   replacing the earlier.
//! - [`ZCallPed`] is `picard.arrays.ZCallPedFile.fromFile`, the one-sample
//!   PED and its MAP of `MergePedIntoVcf`: lines as `IOUtil.slurpLines`
//!   tokenizes them (`Scanner`), the PED text split by `\\s`, two
//!   one-character alleles per MAP line keyed by the MAP line's second field.
//! - [`read_thresholds`] is `MergePedIntoVcf.parseZCallThresholds`:
//!   `Files.lines` (strict UTF-8), each line split by `\t`.
//!
//! A Java exception is an error whose text is the exception's class and
//! message, as Picard prints it.

use std::collections::HashMap;
use std::path::Path;

use crate::error::{Error, Result};
use crate::text_input::{
    read_bytes, read_lines, split_java_space, split_java_spaces, split_java_tab,
};
use crate::vcf::java_compare;

/// The largest PED read, in bytes after inflation.
pub const MAX_PED_BYTES: u64 = 64 << 20;
/// The largest zCall PED read, in bytes: its one line holds two alleles per
/// marker (a 2 M-marker array is about 8 MB).
pub const MAX_ZCALL_PED_BYTES: u64 = 64 << 20;
/// The largest MAP or thresholds file read, in bytes.
pub const MAX_MAP_BYTES: u64 = 256 << 20;
/// The most lines of a MAP or thresholds file.
pub const MAX_MAP_LINES: usize = 4_000_000;

/// `picard.pedigree.Sex`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Sex {
    Male,
    Female,
    Unknown,
    NotReported,
}

impl Sex {
    /// `Sex.fromCode`: 1 male, 2 female, any other code unknown.
    pub fn from_code(code: i32) -> Self {
        match code {
            1 => Self::Male,
            2 => Self::Female,
            _ => Self::Unknown,
        }
    }

    /// The code PLINK writes: 1, 2, 0 for unknown, -9 not reported.
    pub fn code(self) -> i32 {
        match self {
            Self::Male => 1,
            Self::Female => 2,
            Self::Unknown => 0,
            Self::NotReported => -9,
        }
    }

    /// `Enum.name()`, which the metrics print.
    pub fn name(self) -> &'static str {
        match self {
            Self::Male => "Male",
            Self::Female => "Female",
            Self::Unknown => "Unknown",
            Self::NotReported => "NotReported",
        }
    }
}

/// A PED phenotype: `Integer.parseInt` of the text, or
/// `Double.parseDouble` when the text holds a `.`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Phenotype {
    Int(i32),
    Double(f64),
}

/// One PED line (`PedFile.PedTrio`).
#[derive(Clone, Debug, PartialEq)]
pub struct PedTrio {
    pub family: String,
    pub individual: String,
    pub paternal: String,
    pub maternal: String,
    pub sex: Sex,
    pub phenotype: Phenotype,
}

/// The rows of a PED in `TreeMap<String, PedTrio>` order.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct PedFile {
    trios: Vec<PedTrio>,
}

/// A Java exception as Picard prints its first line.
fn java_error(class: &str, message: impl std::fmt::Display) -> Error {
    Error::Metric(format!("{class}: {message}"))
}

fn number_error(message: String) -> Error {
    java_error("java.lang.NumberFormatException", message)
}

/// `IOUtil.openFileForReading`: gzip by the name.
fn gzip_by_name(path: &Path) -> bool {
    let name = path.to_string_lossy();
    [".gz", ".gzip", ".bfq"]
        .iter()
        .any(|end| name.ends_with(end))
}

impl PedFile {
    /// `PedFile.fromFile(path, tab_mode)`, and the lines skipped for not
    /// holding six fields, in file order.
    pub fn read(path: &Path, tab_mode: bool) -> Result<(PedFile, Vec<String>)> {
        let bytes = read_bytes(path, MAX_PED_BYTES, gzip_by_name(path))?;
        let text = crate::text_input::java_utf8(&bytes);
        drop(bytes);
        let lines = read_lines(path, &text, MAX_PED_BYTES as usize, usize::MAX)?;
        let mut trios: Vec<PedTrio> = Vec::new();
        let mut at: HashMap<String, usize> = HashMap::new();
        let mut skipped = Vec::new();
        for line in lines {
            let fields = if tab_mode {
                split_java_tab(line)
            } else {
                split_java_spaces(line)
            };
            let [family, individual, paternal, maternal, sex, phenotype] = fields[..] else {
                skipped.push(line.to_string());
                continue;
            };
            let sex = crate::java::parse_integer(sex, 32).map_err(number_error)?;
            let phenotype = if phenotype.contains('.') {
                Phenotype::Double(crate::java::parse_double(phenotype).map_err(number_error)?)
            } else {
                Phenotype::Int(
                    crate::java::parse_integer(phenotype, 32).map_err(number_error)? as i32,
                )
            };
            let trio = PedTrio {
                family: family.to_string(),
                individual: individual.to_string(),
                paternal: paternal.to_string(),
                maternal: maternal.to_string(),
                sex: Sex::from_code(sex as i32),
                phenotype,
            };
            match at.get(individual) {
                Some(&i) => trios[i] = trio,
                None => {
                    at.insert(individual.to_string(), trios.len());
                    trios.push(trio);
                }
            }
        }
        trios.sort_by(|a, b| java_compare(&a.individual, &b.individual));
        Ok((PedFile { trios }, skipped))
    }

    /// The rows in `String.compareTo` order of the individual id.
    pub fn values(&self) -> &[PedTrio] {
        &self.trios
    }
}

/// The tokens `IOUtil.slurpLines` gives: a `Scanner` whose delimiter is
/// `\r\n|[\n\r  \u0085]`. At each token one delimiter is skipped;
/// a second one right after it ends an empty token, and nothing follows
/// the last delimiter.
fn scanner_lines(text: &str) -> Vec<&str> {
    fn delimiter(rest: &str) -> Option<usize> {
        if rest.starts_with("\r\n") {
            return Some(2);
        }
        rest.chars()
            .next()
            .filter(|c| matches!(c, '\n' | '\r' | '\u{2028}' | '\u{2029}' | '\u{0085}'))
            .map(char::len_utf8)
    }
    let mut tokens = Vec::new();
    let mut at = 0;
    while at < text.len() {
        if let Some(skip) = delimiter(&text[at..]) {
            at += skip;
            if at == text.len() {
                break;
            }
        }
        let end = text[at..]
            .char_indices()
            .find(|&(i, _)| delimiter(&text[at + i..]).is_some())
            .map_or(text.len(), |(i, _)| at + i);
        tokens.push(&text[at..end]);
        at = end;
    }
    tokens
}

fn index_error(index: usize, length: usize) -> Error {
    java_error(
        "java.lang.ArrayIndexOutOfBoundsException",
        format!("Index {index} out of bounds for length {length}"),
    )
}

fn picard_error(message: &str) -> Error {
    java_error("picard.PicardException", message)
}

/// `fields[index]` as Java indexes an array.
fn field<'a>(fields: &[&'a str], index: usize) -> Result<&'a str> {
    fields
        .get(index)
        .copied()
        .ok_or_else(|| index_error(index, fields.len()))
}

/// The zCall alleles of one sample by marker name (`ZCallPedFile`).
#[derive(Clone, Debug, Default)]
pub struct ZCallPed {
    alleles: HashMap<String, [char; 2]>,
}

impl ZCallPed {
    /// `ZCallPedFile.fromFile(ped, map)`.
    pub fn read(ped: &Path, map: &Path) -> Result<ZCallPed> {
        let ped_text = crate::text_input::java_utf8(&read_bytes(ped, MAX_ZCALL_PED_BYTES, false)?);
        if scanner_lines(&ped_text).len() > 1 {
            return Err(picard_error("Only single-sample .ped files are supported."));
        }
        let map_text = crate::text_input::java_utf8(&read_bytes(map, MAX_MAP_BYTES, false)?);
        let map_lines = scanner_lines(&map_text);
        if map_lines.len() > MAX_MAP_LINES {
            return Err(crate::text_input::content_error(
                map,
                format!("over {MAX_MAP_LINES} lines, the most a text input may hold"),
            ));
        }
        let fields = split_java_space(&ped_text);
        let mut alleles = HashMap::with_capacity(map_lines.len());
        for (i, line) in map_lines.iter().enumerate() {
            let index = 2 * i + 6;
            let one = |text: &str| {
                let mut units = text.encode_utf16();
                match (units.next(), units.next()) {
                    (Some(_), None) => text.chars().next(),
                    _ => None,
                }
            };
            let malformed =
                || picard_error("Malformed file: each allele should be a single character.");
            // `a.length() != 1 || b.length() != 1`: a wide first allele
            // fails before the second is looked up.
            let a = one(field(&fields, index)?).ok_or_else(malformed)?;
            let b = one(field(&fields, index + 1)?).ok_or_else(malformed)?;
            let name = field(&split_java_space(line), 1)?;
            alleles.insert(name.to_string(), [a, b]);
        }
        Ok(ZCallPed { alleles })
    }

    /// The two alleles of marker `snp`, as the PED has them (`A`, `B` or
    /// `0`, unchecked).
    pub fn alleles(&self, snp: &str) -> Option<[char; 2]> {
        self.alleles.get(snp).copied()
    }
}

/// `parseZCallThresholds`: the X and Y thresholds by marker name, as text;
/// `NA` in both columns is `.`, `.`. The header line is a row like any
/// other (key `SNP`), a repeated name keeps the last.
pub fn read_thresholds(path: &Path) -> Result<HashMap<String, (String, String)>> {
    let bytes = read_bytes(path, MAX_MAP_BYTES, false)?;
    let text = std::str::from_utf8(&bytes).map_err(|error| {
        let length = error
            .error_len()
            .unwrap_or(bytes.len() - error.valid_up_to());
        java_error(
            "java.io.UncheckedIOException",
            format!("java.nio.charset.MalformedInputException: Input length = {length}"),
        )
    })?;
    let lines = read_lines(path, text, MAX_MAP_BYTES as usize, MAX_MAP_LINES)?;
    let mut thresholds = HashMap::with_capacity(lines.len());
    for line in lines {
        let tokens = split_java_tab(line);
        let x = field(&tokens, 1)?;
        let y = field(&tokens, 2)?;
        let pair = match (x == "NA", y == "NA") {
            (true, true) => (".".to_string(), ".".to_string()),
            (false, false) => (x.to_string(), y.to_string()),
            _ => {
                return Err(picard_error(
                    "Thresholds should either both exist or both not exist.",
                ));
            }
        };
        thresholds.insert(tokens[0].to_string(), pair);
    }
    Ok(thresholds)
}

#[cfg(test)]
mod tests;
