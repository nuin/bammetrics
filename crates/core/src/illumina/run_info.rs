//! `RunInfo.xml` as `CollectIlluminaLaneMetrics.doWork` reads it, through a
//! small XML reader of its own: every element named exactly `Read`, in
//! document order, gives one descriptor from its `Number`, `NumCycles` and
//! `IsIndexedRead` attributes.
//!
//! The reader takes UTF-8 (a byte order mark skipped), normalizes line
//! ends, reads the prolog, elements with `"` or `'` attributes, `/>`,
//! character data, comments, CDATA sections and processing instructions,
//! decodes the five predefined entities and character references, and
//! normalizes attribute whitespace. A `<!DOCTYPE` is refused: Picard's
//! parser would fetch an external DTD, and bammetrics opens no network.
//! Malformed XML fails with one sentence naming the line, not Xerces' text.

use std::path::Path;

use super::read_structure::{Kind, ReadStructure};
use super::{MAX_READS, MAX_RUN_INFO_BYTES, absolute, assert_readable, bytes, named, picard};
use crate::error::Result;

/// The JDK's message for `getNamedItem(...).getNodeValue()` on a missing
/// attribute (Picard 3.5.0 probe, wave W35).
const MISSING_ATTRIBUTE: &str = "Cannot invoke \"org.w3c.dom.Node.getNodeValue()\" because the return value of \"org.w3c.dom.NamedNodeMap.getNamedItem(String)\" is null";

/// The attributes of one element, in document order.
type Attributes = Vec<(String, String)>;

/// The read structure `RunInfo.xml` at `path` describes.
pub fn read_structure_from_run_info(path: &Path) -> Result<ReadStructure> {
    assert_readable(path)?;
    let raw = bytes::read_capped(path, MAX_RUN_INFO_BYTES)?;
    let reads = read_elements(&raw)
        .map_err(|(line, problem)| named(format!("{} line {line}: {problem}", absolute(path))))?;
    let mut descriptors = Vec::with_capacity(reads.len());
    for (i, attributes) in reads.iter().enumerate() {
        let get = |name: &str| {
            attributes
                .iter()
                .find(|(key, _)| key == name)
                .map(|(_, value)| value.as_str())
                .ok_or_else(|| picard(MISSING_ATTRIBUTE))
        };
        let number = crate::java::parse_integer(get("Number")?, 32).map_err(picard)?;
        let cycles = crate::java::parse_integer(get("NumCycles")?, 32).map_err(picard)?;
        let indexed = get("IsIndexedRead")?.to_uppercase() == "Y";
        if number != i as i64 + 1 {
            return Err(picard(format!(
                "Read number in RunInfo.xml was out of order: {} != {number}",
                i + 1
            )));
        }
        let kind = if indexed {
            Kind::Barcode
        } else {
            Kind::Template
        };
        descriptors.push((cycles, kind));
    }
    ReadStructure::from_descriptors(descriptors)
}

/// The attributes of every `Read` element, or the line and problem of the
/// first fault.
fn read_elements(raw: &[u8]) -> std::result::Result<Vec<Attributes>, (usize, String)> {
    let raw = raw.strip_prefix(b"\xEF\xBB\xBF").unwrap_or(raw);
    let text =
        std::str::from_utf8(raw).map_err(|_| (1, "the file is not UTF-8 text".to_owned()))?;
    let text = text.replace("\r\n", "\n").replace('\r', "\n");
    let mut parser = Parser {
        chars: text.chars().collect(),
        at: 0,
        reads: Vec::new(),
    };
    parser
        .document()
        .map_err(|problem| (parser.line(), problem))?;
    Ok(parser.reads)
}

struct Parser {
    chars: Vec<char>,
    at: usize,
    reads: Vec<Attributes>,
}

type Step<T = ()> = std::result::Result<T, String>;

impl Parser {
    fn line(&self) -> usize {
        1 + self.chars[..self.at.min(self.chars.len())]
            .iter()
            .filter(|&&c| c == '\n')
            .count()
    }

    fn peek(&self) -> Option<char> {
        self.chars.get(self.at).copied()
    }

    fn starts(&self, text: &str) -> bool {
        text.chars()
            .enumerate()
            .all(|(i, c)| self.chars.get(self.at + i) == Some(&c))
    }

    fn eat(&mut self, text: &str) -> Step {
        if !self.starts(text) {
            return Err(format!("expected {text}"));
        }
        self.at += text.chars().count();
        Ok(())
    }

    fn skip_space(&mut self) -> bool {
        let start = self.at;
        while matches!(self.peek(), Some(' ' | '\t' | '\n')) {
            self.at += 1;
        }
        self.at > start
    }

    /// Everything up to `end`, which is consumed.
    fn until(&mut self, end: &str, what: &str) -> Step<String> {
        let start = self.at;
        while self.at < self.chars.len() {
            if self.starts(end) {
                let body: String = self.chars[start..self.at].iter().collect();
                self.at += end.chars().count();
                return Ok(body);
            }
            self.at += 1;
        }
        Err(format!("{what} is not closed"))
    }

    fn document(&mut self) -> Step {
        if self.starts("<?xml") {
            self.until("?>", "the XML declaration")?;
        }
        self.misc()?;
        if self.starts("<!DOCTYPE") {
            return Err("a DOCTYPE declaration is not supported".to_owned());
        }
        if self.peek() != Some('<') {
            return Err("no root element".to_owned());
        }
        self.element()?;
        self.misc()?;
        if self.at < self.chars.len() {
            return Err("content after the root element".to_owned());
        }
        Ok(())
    }

    /// Comments, processing instructions and white space.
    fn misc(&mut self) -> Step {
        loop {
            self.skip_space();
            if self.starts("<!--") {
                self.until("-->", "a comment")?;
            } else if self.starts("<?") {
                self.until("?>", "a processing instruction")?;
            } else {
                return Ok(());
            }
        }
    }

    fn name(&mut self) -> Step<String> {
        let start = self.at;
        while let Some(c) = self.peek() {
            let first = self.at == start;
            let ok = c.is_alphabetic()
                || c == '_'
                || c == ':'
                || (!first && (c.is_numeric() || c == '-' || c == '.'));
            if !ok {
                break;
            }
            self.at += 1;
        }
        if self.at == start {
            return Err("a name was expected".to_owned());
        }
        Ok(self.chars[start..self.at].iter().collect())
    }

    fn element(&mut self) -> Step {
        let mut open: Vec<String> = Vec::new();
        loop {
            self.eat("<")?;
            let name = self.name()?;
            let (attributes, empty) = self.attributes()?;
            if name == "Read" {
                if self.reads.len() == MAX_READS {
                    return Err(format!("more than {MAX_READS} Read elements"));
                }
                self.reads.push(attributes);
            }
            if !empty {
                open.push(name);
            }
            while let Some(current) = open.last().cloned() {
                if self.content()? {
                    break;
                }
                self.eat("</")?;
                let closing = self.name()?;
                if closing != current {
                    return Err(format!("</{closing}> closes <{current}>"));
                }
                self.skip_space();
                self.eat(">")?;
                open.pop();
            }
            if open.is_empty() {
                return Ok(());
            }
        }
    }

    /// Character data, comments, CDATA and processing instructions up to
    /// the next tag; true when that tag opens a child element.
    fn content(&mut self) -> Step<bool> {
        loop {
            match self.peek() {
                None => return Err("the document ends inside an element".to_owned()),
                Some('&') => {
                    self.reference()?;
                }
                Some('<') if self.starts("</") => return Ok(false),
                Some('<') if self.starts("<!--") => {
                    self.until("-->", "a comment")?;
                }
                Some('<') if self.starts("<![CDATA[") => {
                    self.until("]]>", "a CDATA section")?;
                }
                Some('<') if self.starts("<?") => {
                    self.until("?>", "a processing instruction")?;
                }
                Some('<') if self.starts("<!") => {
                    return Err("a markup declaration inside an element".to_owned());
                }
                Some('<') => return Ok(true),
                Some(_) => self.at += 1,
            }
        }
    }

    /// The attributes of a start tag and whether it ends in `/>`.
    fn attributes(&mut self) -> Step<(Attributes, bool)> {
        let mut out: Attributes = Vec::new();
        loop {
            let spaced = self.skip_space();
            if self.starts("/>") {
                self.at += 2;
                return Ok((out, true));
            }
            if self.starts(">") {
                self.at += 1;
                return Ok((out, false));
            }
            if !spaced {
                return Err("white space was expected between attributes".to_owned());
            }
            let name = self.name()?;
            self.skip_space();
            self.eat("=")?;
            self.skip_space();
            let value = self.attribute_value()?;
            if out.iter().any(|(key, _)| *key == name) {
                return Err(format!("attribute {name} is given twice"));
            }
            out.push((name, value));
        }
    }

    fn attribute_value(&mut self) -> Step<String> {
        let quote = match self.peek() {
            Some(q @ ('"' | '\'')) => q,
            _ => return Err("a quoted attribute value was expected".to_owned()),
        };
        self.at += 1;
        let mut value = String::new();
        loop {
            match self.peek() {
                None => return Err("an attribute value is not closed".to_owned()),
                Some(c) if c == quote => {
                    self.at += 1;
                    return Ok(value);
                }
                Some('<') => return Err("< inside an attribute value".to_owned()),
                Some('&') => value.push(self.reference()?),
                Some('\t' | '\n') => {
                    value.push(' ');
                    self.at += 1;
                }
                Some(c) => {
                    value.push(c);
                    self.at += 1;
                }
            }
        }
    }

    /// An entity or character reference, decoded.
    fn reference(&mut self) -> Step<char> {
        self.eat("&")?;
        let body = self.until(";", "a reference")?;
        let code = match body.as_str() {
            "lt" => return Ok('<'),
            "gt" => return Ok('>'),
            "amp" => return Ok('&'),
            "apos" => return Ok('\''),
            "quot" => return Ok('"'),
            other => match other.strip_prefix("#x") {
                Some(hex) => u32::from_str_radix(hex, 16).ok(),
                None => other.strip_prefix('#').and_then(|d| d.parse::<u32>().ok()),
            },
        };
        code.and_then(char::from_u32)
            .ok_or_else(|| format!("the reference &{body}; is not known"))
    }
}
