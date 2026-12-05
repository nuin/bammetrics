//! The gff-io of wave W19 (docs/07): htsjdk 5.0.0's GFF3 codec in its
//! SHALLOW depth (`Gff3Codec`), its writer (`Gff3Writer`) and the JDK URL
//! coding they call, for `SortGff`.
//!
//! - [`Codec::decode_line`] reads one line as `Gff3Codec.decode` does:
//!   comments kept in file order, the four directives matched as whole
//!   lines (`##gff-version 3...`, `##sequence-region`, `###`, `##FASTA`),
//!   any other `##` line dropped with htsjdk's warning, nothing read after
//!   `##FASTA` or a line starting `>`, every other line a feature. The
//!   feature's fields are decoded in htsjdk's order, so the first error on
//!   a line is htsjdk's: the column count, the URL decoding of contig,
//!   source and type, the numbers, the attributes, `ID` and `Name`, then
//!   the `##sequence-region` check.
//! - Attributes are `LinkedHashMap` entries: a repeated key keeps its first
//!   place and takes its last value; keys and values are trimmed as Java
//!   trims, then URL-decoded; a trailing `;` fails as htsjdk fails.
//! - [`Gff3Writer`] writes `##gff-version 3.1.25` first, then comments,
//!   directives and features as `Gff3Writer` writes them: contig, source,
//!   type and each value URL-encoded with a space kept, keys raw, a score
//!   below 0 as `.`, else `Double.toString`.
//! - [`round_trip`] is a feature through the writer and a fresh codec: what
//!   `SortGff` does to every feature once a run is spilled. A key that
//!   decoded to `=`, `;` or `%`, and a value with a space at its edge, come
//!   back changed or fail as they do in Picard.
//! - [`GffError`] keeps the three ways htsjdk fails apart, so a reader can
//!   name its source as `TribbleIndexedFeatureReader` does
//!   ([`GffError::into_message`]).
//!
//! The DEEP depth (parents, children and co-features linked) is not
//! ported: no W19 tool reads it. `gene_model.rs` keeps its own GFF3 rules.

mod codec;
pub mod url;
mod writer;

use std::fmt;
use std::path::Path;

pub use codec::{Codec, can_decode};
pub use writer::{Gff3Writer, feature_line};

/// `FileExtensions.GFF3`, matched by `endsWith` on the path text.
pub const GFF3_EXTENSIONS: [&str; 4] = [".gff3", ".gff", ".gff3.gz", ".gff.gz"];

/// The longest line a GFF3 file may hold.
pub const MAX_LINE_BYTES: usize = 64 << 20;

/// `htsjdk.tribble.annotation.Strand` as the codec decodes it: `+`, `-`,
/// and anything else (`.`, `?`, `++`, an empty field) none.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Strand {
    Positive,
    Negative,
    None,
}

impl Strand {
    /// `Strand.decode(String)` as Picard 3.5.0 runs it.
    pub fn decode(text: &str) -> Self {
        match text {
            "+" => Strand::Positive,
            "-" => Strand::Negative,
            _ => Strand::None,
        }
    }

    /// `Strand.toString`.
    pub fn as_str(self) -> &'static str {
        match self {
            Strand::Positive => "+",
            Strand::Negative => "-",
            Strand::None => ".",
        }
    }
}

/// One feature line, decoded (`Gff3BaseData`).
#[derive(Clone, Debug, PartialEq)]
pub struct Feature {
    pub contig: String,
    pub source: String,
    pub kind: String,
    pub start: i32,
    pub end: i32,
    /// `-1` for `.`.
    pub score: f64,
    pub strand: Strand,
    /// `-1` for `.`.
    pub phase: i32,
    /// In `LinkedHashMap` order; each key once.
    pub attributes: Vec<(String, Vec<String>)>,
}

impl Feature {
    /// The values of `key`, empty when it is absent.
    pub fn attribute(&self, key: &str) -> &[String] {
        self.attributes
            .iter()
            .find(|(k, _)| k == key)
            .map_or(&[], |(_, v)| v.as_slice())
    }

    /// `getID`: the one value of `ID` (the decoder refuses two).
    pub fn id(&self) -> Option<&str> {
        self.attribute("ID").first().map(String::as_str)
    }
}

/// A `##sequence-region` directive (its circular flag is the codec's).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SequenceRegion {
    pub contig: String,
    pub start: i32,
    pub end: i32,
}

/// How htsjdk's GFF3 code fails.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum GffError {
    /// A `TribbleException`: the feature reader adds its source.
    Tribble(String),
    /// Any other exception, printed as it is (`URLDecoder`'s
    /// `IllegalArgumentException`, a `NullPointerException`).
    Raw(String),
    /// A `NumberFormatException` out of a `##sequence-region` line, which
    /// the feature reader reports as `Error parsing ...`.
    Number(String),
}

impl fmt::Display for GffError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            GffError::Tribble(m) | GffError::Raw(m) | GffError::Number(m) => f.write_str(m),
        }
    }
}

impl GffError {
    /// The message as `TribbleIndexedFeatureReader` reports the error of a
    /// file at `source` (Picard passes `INPUT.getAbsolutePath()`), after
    /// the feature `previous` it returned last, if any.
    pub fn into_message(self, source: &Path, previous: Option<(&str, i32, i32)>) -> String {
        let source = source.display();
        match self {
            GffError::Tribble(m) => format!("{m}, for input source: {source}"),
            GffError::Raw(m) => m,
            GffError::Number(_) => {
                let at = match previous {
                    None => "at the first record".to_owned(),
                    Some((contig, start, end)) => {
                        format!("just after record at: {contig}:{start}-{end}")
                    }
                };
                format!(
                    "Error parsing LineIteratorImpl(SynchronousLineReader) {at}, for input source: {source}"
                )
            }
        }
    }
}

/// `Gff3Writer(Path)`'s check: the name must end in a
/// [`GFF3_EXTENSIONS`] entry.
pub fn check_extension(path: &Path) -> Result<(), GffError> {
    let text = path.to_string_lossy();
    if GFF3_EXTENSIONS.iter().any(|e| text.ends_with(e)) {
        Ok(())
    } else {
        Err(GffError::Tribble(format!(
            "File {text} does not have extension consistent with gff3"
        )))
    }
}

/// The feature written by [`Gff3Writer`] and read back by a fresh
/// [`Codec`]: `SortingCollection`'s run file in `SortGff`.
pub fn round_trip(feature: &Feature) -> Result<Feature, GffError> {
    read_back(&feature_line(feature))
}

/// The feature a fresh [`Codec`] reads from `line`, a line [`feature_line`]
/// wrote, after the writer's version line. A key written raw may hold a
/// line end: the codec reads the text up to it first, as htsjdk's line
/// reader hands it on.
pub fn read_back(line: &str) -> Result<Feature, GffError> {
    let mut codec = Codec::new(|_| {});
    codec.decode_line(writer::VERSION_LINE)?;
    let first = line.split(['\n', '\r']).next().unwrap_or_default();
    codec
        .decode_line(first)?
        .ok_or_else(|| GffError::Raw("no feature read back".to_owned()))
}

#[cfg(test)]
mod tests;
