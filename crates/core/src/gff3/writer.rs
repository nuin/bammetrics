//! `Gff3Writer`: the bytes htsjdk 5.0.0 writes for a GFF3 file.

use std::io::{self, Write};

use super::url::url_encode;
use super::{Feature, SequenceRegion};
use crate::java;

/// The writer's first line, without its line end.
pub(super) const VERSION_LINE: &str = "##gff-version 3.1.25";

/// A GFF3 file being written: the version line is out when it is made.
pub struct Gff3Writer<W: Write> {
    out: W,
}

impl<W: Write> Gff3Writer<W> {
    /// The writer over `out`, its version line written.
    pub fn new(mut out: W) -> io::Result<Self> {
        out.write_all(VERSION_LINE.as_bytes())?;
        out.write_all(b"\n")?;
        Ok(Self { out })
    }

    /// `addComment`: `#` and the text, unescaped.
    pub fn comment(&mut self, text: &str) -> io::Result<()> {
        writeln!(self.out, "#{text}")
    }

    /// `addDirective(SEQUENCE_REGION_DIRECTIVE, region)`.
    pub fn sequence_region(&mut self, region: &SequenceRegion) -> io::Result<()> {
        writeln!(
            self.out,
            "##sequence-region {} {} {}",
            url_encode(&region.contig),
            region.start,
            region.end
        )
    }

    /// `addDirective(FLUSH_DIRECTIVE)`.
    pub fn flush_directive(&mut self) -> io::Result<()> {
        self.out.write_all(b"###\n")
    }

    /// `addFeature`.
    pub fn feature(&mut self, feature: &Feature) -> io::Result<()> {
        self.out.write_all(feature_line(feature).as_bytes())?;
        self.out.write_all(b"\n")
    }

    pub fn into_inner(self) -> W {
        self.out
    }
}

/// The line `addFeature` writes for `feature`, without its line end.
pub fn feature_line(feature: &Feature) -> String {
    let score = if feature.score < 0.0 {
        ".".to_owned()
    } else {
        java::double_to_string(feature.score)
    };
    let phase = if feature.phase < 0 {
        ".".to_owned()
    } else {
        feature.phase.to_string()
    };
    let mut line = format!(
        "{}\t{}\t{}\t{}\t{}\t{score}\t{}\t{phase}\t",
        url_encode(&feature.contig),
        url_encode(&feature.source),
        url_encode(&feature.kind),
        feature.start,
        feature.end,
        feature.strand.as_str(),
    );
    if feature.attributes.is_empty() {
        line.push('.');
    }
    for (i, (key, values)) in feature.attributes.iter().enumerate() {
        if i > 0 {
            line.push(';');
        }
        line.push_str(key);
        line.push('=');
        for (j, value) in values.iter().enumerate() {
            if j > 0 {
                line.push(',');
            }
            line.push_str(&url_encode(value));
        }
    }
    line
}
