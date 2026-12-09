//! The text haplotype map as `HaplotypeMap.fromHaplotypeDatabase` reads it.
//!
//! - A name ending in `.gz`, `.gzip` or `.bfq` is gunzipped
//!   (`IOUtil.openFileForReading`). Text is decoded as UTF-8, a malformed
//!   byte becoming U+FFFD, and split into lines at `\n`, `\r` or `\r\n`
//!   (`BufferedReader.readLine`).
//! - The header is every line from the start that begins with `@`,
//!   decoded by `SAMTextHeaderCodec` at `SILENT`. No such line fails.
//! - Each later line is skipped when blank (Java `trim`) or when it starts
//!   with `#`. Its fields are `split("\\t")`, trailing empty fields
//!   dropped; fewer than 6 or more than 8 fails. The position is
//!   `Integer.parseInt`, the alleles the low byte of each field's first
//!   UTF-16 unit, the MAF `FormatUtil.parseDouble` (`?` and `-?` are NaN).
//! - A row with no anchor, a blank anchor or itself as anchor starts a
//!   block, keyed by its name (a later block of the same name replaces it
//!   in place). The other rows are attached after the whole file is read,
//!   in file order.
//! - The blocks go into the map in the `HashMap` order of their names.

use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

use super::{HaplotypeBlock, HaplotypeMap, Header, Snp, absolute_text, first_byte};
use crate::error::{Error, Result};
use crate::java;

/// The most bytes of one line: 64 MiB.
pub const MAX_LINE_BYTES: usize = 64 << 20;

/// A row waiting for its anchor's block (`HaplotypeMapFileEntry`).
struct Entry {
    chrom: String,
    pos: i32,
    name: String,
    major: u8,
    minor: u8,
    maf: f64,
    anchor: String,
    panels: Vec<String>,
}

/// `IOUtil.hasGzipFileExtension`.
fn gzip_name(path: &Path) -> bool {
    let name = path
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    [".gz", ".gzip", ".bfq"].iter().any(|e| name.ends_with(e))
}

/// Lines as `BufferedReader.readLine` hands them out.
pub(crate) struct JavaLines {
    reader: Box<dyn BufRead>,
    raw: Vec<u8>,
    path: std::path::PathBuf,
}

impl JavaLines {
    pub(crate) fn new(reader: Box<dyn BufRead>, path: &Path) -> Self {
        Self {
            reader,
            raw: Vec::new(),
            path: path.to_path_buf(),
        }
    }

    /// The next line without its end, decoded; `None` at the end.
    pub(crate) fn next_line(&mut self) -> Result<Option<String>> {
        self.raw.clear();
        let input = |source| Error::Input {
            path: self.path.clone(),
            source,
        };
        let mut any = false;
        loop {
            let buffer = self.reader.fill_buf().map_err(input)?;
            if buffer.is_empty() {
                break;
            }
            any = true;
            match buffer.iter().position(|&b| b == b'\n' || b == b'\r') {
                Some(at) => {
                    let cr = buffer[at] == b'\r';
                    self.raw.extend_from_slice(&buffer[..at]);
                    self.reader.consume(at + 1);
                    if cr {
                        let next = self.reader.fill_buf().map_err(input)?;
                        if next.first() == Some(&b'\n') {
                            self.reader.consume(1);
                        }
                    }
                    break;
                }
                None => {
                    let length = buffer.len();
                    self.raw.extend_from_slice(buffer);
                    self.reader.consume(length);
                }
            }
            if self.raw.len() > MAX_LINE_BYTES {
                return Err(Error::Metric(format!(
                    "{}: a line is longer than {MAX_LINE_BYTES} bytes",
                    self.path.display()
                )));
            }
        }
        if !any {
            return Ok(None);
        }
        Ok(Some(java::decode_utf8(&self.raw).into_owned()))
    }
}

/// Open `path` as `IOUtil.openFileForReading` does.
pub(crate) fn open_lines(path: &Path) -> Result<JavaLines> {
    let file = File::open(path).map_err(|source| Error::Input {
        path: path.to_path_buf(),
        source,
    })?;
    let reader: Box<dyn Read> = if gzip_name(path) {
        Box::new(crate::gzip::GzipReader::new(BufReader::new(file)))
    } else {
        Box::new(file)
    };
    Ok(JavaLines::new(
        Box::new(BufReader::with_capacity(1 << 16, reader)),
        path,
    ))
}

/// `String.split(regex)` on one character: every piece, the trailing empty
/// ones dropped (a text without the separator is one piece).
pub fn java_split(text: &str, separator: char) -> Vec<&str> {
    let mut pieces: Vec<&str> = text.split(separator).collect();
    if pieces.len() > 1 {
        while pieces.last().is_some_and(|p| p.is_empty()) {
            pieces.pop();
        }
    }
    pieces
}

/// The map of the text file at `path`.
pub fn read(path: &Path) -> Result<HaplotypeMap> {
    let mut lines = open_lines(path)?;
    let mut header_lines = Vec::new();
    let mut line = None;
    while let Some(next) = lines.next_line()? {
        if next.starts_with('@') {
            header_lines.push(next);
        } else {
            line = Some(next);
            break;
        }
    }
    if header_lines.is_empty() {
        return Err(Error::Metric(format!(
            "Haplotype map file must contain header: {}",
            absolute_text(path)
        )));
    }
    let header = Header::decode(header_lines.iter().map(String::as_str)).map_err(Error::Metric)?;
    let mut map = HaplotypeMap::new(header);
    let mut names: Vec<String> = Vec::new();
    let mut blocks: Vec<HaplotypeBlock> = Vec::new();
    let mut slot_of: std::collections::HashMap<String, usize> = Default::default();
    let mut entries: Vec<Entry> = Vec::new();
    while let Some(text) = line {
        if !java::trim(&text).is_empty() && !text.starts_with('#') {
            let row = parse_row(&text)?;
            match row.anchor {
                Some(anchor) if !java::trim(&anchor).is_empty() && anchor != row.name => {
                    entries.push(Entry {
                        chrom: row.chrom,
                        pos: row.pos,
                        name: row.name,
                        major: row.major,
                        minor: row.minor,
                        maf: row.maf,
                        anchor,
                        panels: row.panels,
                    });
                }
                _ => {
                    let mut block = HaplotypeBlock::new(row.maf);
                    let name = row.name.clone();
                    block.add_snp(Snp::new(
                        row.name, row.chrom, row.pos, row.major, row.minor, row.maf, row.panels,
                    )?)?;
                    match slot_of.get(&name) {
                        Some(&slot) => blocks[slot] = block,
                        None => {
                            slot_of.insert(name.clone(), blocks.len());
                            names.push(name);
                            blocks.push(block);
                        }
                    }
                }
            }
        }
        line = lines.next_line()?;
    }
    for entry in entries {
        let Some(&slot) = slot_of.get(&entry.anchor) else {
            return Err(Error::Metric(format!(
                "No haplotype found for anchor snp {}",
                entry.anchor
            )));
        };
        blocks[slot].add_snp(Snp::new(
            entry.name,
            entry.chrom,
            entry.pos,
            entry.major,
            entry.minor,
            entry.maf,
            entry.panels,
        )?)?;
    }
    add_in_name_order(&mut map, names, blocks, "haplotype block anchor names")?;
    Ok(map)
}

/// `fromHaplotypes(anchorToHaplotype.values())`: each block in the
/// `HashMap` order of its key; `what` names the keys in the refusal of a
/// tree bin.
pub(crate) fn add_in_name_order(
    map: &mut HaplotypeMap,
    names: Vec<String>,
    blocks: Vec<HaplotypeBlock>,
    what: &str,
) -> Result<()> {
    let keys: Vec<&str> = names.iter().map(String::as_str).collect();
    let order = super::java_name_order(&keys, what)?;
    let mut blocks: Vec<Option<HaplotypeBlock>> = blocks.into_iter().map(Some).collect();
    for slot in order {
        if let Some(block) = blocks[slot].take() {
            map.add_haplotype(block)?;
        }
    }
    Ok(())
}

/// One record line's fields.
struct Row {
    chrom: String,
    pos: i32,
    name: String,
    major: u8,
    minor: u8,
    maf: f64,
    anchor: Option<String>,
    panels: Vec<String>,
}

/// The fields of one record line, parsed in Picard's order.
fn parse_row(line: &str) -> Result<Row> {
    let fields = java_split(line, '\t');
    if fields.len() < 6 || fields.len() > 8 {
        return Err(Error::Metric(format!(
            "Invalid haplotype map record contains {} fields: {line}",
            fields.len()
        )));
    }
    let pos = java::parse_integer(fields[1], 32).map_err(Error::Metric)? as i32;
    let allele = |field: &str| {
        first_byte(field).ok_or_else(|| {
            Error::Metric(format!(
                "Haplotype map record has an empty allele field: {line}"
            ))
        })
    };
    let major = allele(fields[3])?;
    let minor = allele(fields[4])?;
    let maf = parse_maf(fields[5])?;
    Ok(Row {
        chrom: fields[0].to_owned(),
        pos,
        name: fields[2].to_owned(),
        major,
        minor,
        maf,
        anchor: fields.get(6).map(|a| (*a).to_owned()),
        panels: fields
            .get(7)
            .map(|p| java_split(p, ',').into_iter().map(str::to_owned).collect())
            .unwrap_or_default(),
    })
}

/// `FormatUtil.parseDouble`: `?` and `-?` are NaN, anything else
/// `Double.parseDouble`.
pub fn parse_maf(text: &str) -> Result<f64> {
    if text == "?" || text == "-?" {
        return Ok(f64::NAN);
    }
    java::parse_double(text).map_err(Error::Metric)
}
