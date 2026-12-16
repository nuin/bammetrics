//! `SamToFastqWithTags`, mirroring Picard 3.5.0: `SamToFastq` plus one
//! FASTQ per `SEQUENCE_TAG_GROUP`. Group `i` is a comma list of tags; a
//! read's record there has the read's header, the `Z` values of the tags
//! joined by `TAG_GROUP_SEPERATOR` `i` (default nothing) as bases, and as
//! qualities the values of the `QUALITY_TAG_GROUP` `i` tags joined by as
//! many `~` as the separator has characters, or without one a `~` per
//! character of the bases. The tags are written as stored: no clip, trim,
//! cut or reverse applies.
//!
//! The file of group `i` is `STG[i]` with each comma made `_`, made safe
//! as htsjdk's `IOUtil.makeFileNameSafe` makes it, `.fastq` (`.fastq.gz`
//! with `COMPRESS_OUTPUTS_PER_TAG_GROUP`), beside `FASTQ`; with
//! `OUTPUT_PER_RG`, one per read group in `OUTPUT_DIR`, the name started
//! by the group's `PU` (or `ID`) and `_`. Records go to the tag files of
//! the read group of the record that completed their pair, as their reads
//! do. A tag the read lacks fails the run with Picard's sentence; a tag
//! that is not text fails with a sentence of bammetrics where Picard throws
//! `SAMException`.

use std::path::{Path, PathBuf};

use super::{Names, Options, shared_options};
use crate::bam_raw::{RawRecord, TagValue};
use crate::error::{Error, Result};
use crate::fastq::FastqRecord;
use crate::metric::ToolOutput;
use crate::registry::{Invocation, Opt, Tool};

pub const WITH_TAGS_TOOL: Tool = Tool {
    name: "SamToFastqWithTags",
    summary: "no rows; the FASTQ files of SamToFastq, and one FASTQ per SEQUENCE_TAG_GROUP whose \
              bases are the values of its tags and whose qualities those of QUALITY_TAG_GROUP.",
    options: shared_options!(
        Opt::text(
            &["SEQUENCE_TAG_GROUP", "STG"],
            "A comma list of tags whose values, joined, are the bases of one more FASTQ. \
             Required, repeatable.",
        )
        .repeated(),
        Opt::text(
            &["QUALITY_TAG_GROUP", "QTG"],
            "A comma list of tags whose values, joined, are the qualities of that FASTQ \
             (default ~ per base). None, or one per SEQUENCE_TAG_GROUP.",
        )
        .repeated(),
        Opt::text(
            &["TAG_GROUP_SEPERATOR", "SEP"],
            "The text between the tag values of a SEQUENCE_TAG_GROUP (default none). None, or \
             one per SEQUENCE_TAG_GROUP.",
        )
        .repeated(),
        Opt::bool(
            &["COMPRESS_OUTPUTS_PER_TAG_GROUP", "GZOPTG"],
            "Name the tag files .fastq.gz, so they are gzip (default false).",
        ),
    ),
    run: run_tool,
    collector: None,
    status: None,
};

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let tags = WithTagsOptions::from_invocation(inv)?;
    let opts = Options::from_invocation(inv, Some(tags))?;
    super::run(inv, &opts)?;
    Ok(ToolOutput::NONE)
}

/// One `SEQUENCE_TAG_GROUP` with its qualities and separator.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TagGroup {
    /// `STG[i]` as given: the file name is made from it.
    pub given: String,
    pub sequence: Vec<String>,
    /// `None` without `QUALITY_TAG_GROUP`.
    pub quality: Option<Vec<String>>,
    pub separator: String,
}

/// The options `SamToFastqWithTags` adds.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct WithTagsOptions {
    pub groups: Vec<TagGroup>,
    pub compress: bool,
    /// The counts given, for `customCommandLineValidation`.
    qualities: usize,
    separators: usize,
}

/// `text.trim().split(",")` in Java: trimmed of characters up to the
/// space, split at each comma, trailing empty parts dropped.
fn java_split(text: &str) -> Vec<String> {
    let mut parts: Vec<String> = crate::java::trim(text)
        .split(',')
        .map(str::to_owned)
        .collect();
    while parts.len() > 1 && parts.last().is_some_and(String::is_empty) {
        parts.pop();
    }
    if parts.len() == 1 && parts[0].is_empty() && !crate::java::trim(text).is_empty() {
        // ",,," splits to nothing in Java.
        parts.clear();
    }
    parts
}

impl WithTagsOptions {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let sequence = inv.all("SEQUENCE_TAG_GROUP");
        if sequence.is_empty() {
            return Err(Error::Usage(
                "Option 'SEQUENCE_TAG_GROUP' must be specified at least 1 times.".to_owned(),
            ));
        }
        let quality = inv.all("QUALITY_TAG_GROUP");
        let separator = inv.all("TAG_GROUP_SEPERATOR");
        let groups = sequence
            .iter()
            .enumerate()
            .map(|(i, given)| TagGroup {
                given: given.clone(),
                sequence: java_split(given),
                quality: quality.get(i).map(|q| java_split(q)),
                separator: separator.get(i).cloned().unwrap_or_default(),
            })
            .collect();
        Ok(Self {
            groups,
            compress: inv.flag("COMPRESS_OUTPUTS_PER_TAG_GROUP", false)?,
            qualities: quality.len(),
            separators: separator.len(),
        })
    }

    /// `customCommandLineValidation` of `SamToFastqWithTags`: its errors
    /// replace those of `SamToFastq`, which run only when these pass.
    pub(super) fn check(&self) -> Result<()> {
        let mut errors = Vec::new();
        if self.qualities != 0 && self.qualities != self.groups.len() {
            errors.push(
                "QUALITY_TAG_GROUP size must be equal to SEQUENCE_TAG_GROUP or not be specified at \
                 all.",
            );
        }
        if self.separators != 0 && self.separators != self.groups.len() {
            errors.push(
                "TAG_GROUP_SEPERATOR size must be equal to SEQUENCE_TAG_GROUP or not be specified \
                 at all.",
            );
        }
        if errors.is_empty() {
            Ok(())
        } else {
            Err(Error::Usage(errors.join("\n")))
        }
    }
}

/// The tag files of one read group (`read_group` its `PU` or `ID` as
/// UTF-8) or of every record (`None`), planned in group order.
pub(super) fn plan(
    opts: &Options,
    files: &mut super::Files,
    read_group: Option<&[u8]>,
    shown: &str,
) -> Result<Vec<usize>> {
    let Some(tags) = &opts.tags else {
        return Ok(Vec::new());
    };
    let base = read_group.map(String::from_utf8_lossy);
    let paths = tag_paths(opts, base.as_deref());
    let mut planned = Vec::with_capacity(paths.len());
    for (group, path) in tags.groups.iter().zip(paths) {
        let role = if read_group.is_some() {
            format!(
                "the SEQUENCE_TAG_GROUP {} FASTQ of read group {shown}",
                group.given
            )
        } else {
            format!("the SEQUENCE_TAG_GROUP {} FASTQ", group.given)
        };
        planned.push(files.plan(path, role)?);
    }
    Ok(planned)
}

/// The path of each `SEQUENCE_TAG_GROUP` file in group order: beside
/// `FASTQ`, or in `OUTPUT_DIR` started by `read_group` and `_` under
/// `OUTPUT_PER_RG`. Empty for `SamToFastq`. A chain plans these names
/// before the read, with `<RG>` for the read group.
pub fn tag_paths(opts: &Options, read_group: Option<&str>) -> Vec<PathBuf> {
    let Some(tags) = &opts.tags else {
        return Vec::new();
    };
    let dir: PathBuf = match (&opts.output_dir, opts.per_rg) {
        (Some(dir), true) => dir.clone(),
        _ => opts
            .fastq
            .as_deref()
            .and_then(Path::parent)
            .unwrap_or(Path::new(""))
            .to_path_buf(),
    };
    tags.groups
        .iter()
        .map(|group| {
            let mut name = String::new();
            if let Some(base) = read_group {
                name.push_str(base);
                name.push('_');
            }
            name.push_str(&group.given.replace(',', "_"));
            let mut name = crate::split_sam::file_name_safe_text(&name);
            name.push_str(if tags.compress { ".fastq.gz" } else { ".fastq" });
            dir.join(name)
        })
        .collect()
}

/// `SAMTag.makeBinaryTag`: the two bytes of a tag name of two characters,
/// `None` for two characters that are not ASCII (no record holds such a
/// tag), an error otherwise.
pub(super) fn tag_name(tag: &str) -> Result<Option<[u8; 2]>> {
    if tag.encode_utf16().count() != 2 {
        return Err(Error::Metric(format!(
            "String tag does not have length() == 2: {tag}"
        )));
    }
    Ok(match tag.as_bytes() {
        &[a, b] => Some([a, b]),
        _ => None,
    })
}

/// The Java class htsjdk decodes a tag value to, for the messages of a
/// value of the wrong type.
pub(super) fn java_class(value: &TagValue) -> &'static str {
    match value {
        TagValue::Char(_) => "java.lang.Character",
        TagValue::Int(v) if i32::try_from(*v).is_ok() => "java.lang.Integer",
        TagValue::Int(_) => "java.lang.Long",
        TagValue::Float(_) => "java.lang.Float",
        TagValue::String(_) => "java.lang.String",
        TagValue::Hex(_) => "[B",
        TagValue::Array(subtype, _, _) => match subtype {
            b'c' | b'C' => "[B",
            b's' | b'S' => "[S",
            b'i' | b'I' => "[I",
            _ => "[F",
        },
    }
}

impl TagGroup {
    /// `getStringAttribute` through `assertTagExists`: the text of `tag`.
    fn value(&self, read: &RawRecord, names: Names, tag: &str) -> Result<Vec<u8>> {
        let shown = || String::from_utf8_lossy(&names.text(read.name())).into_owned();
        let found = match tag_name(tag)? {
            Some(name) => read.tag(name)?,
            None => None,
        };
        match found {
            None => Err(Error::Metric(format!(
                "Record: {} does have a value for tag: {tag}",
                shown()
            ))),
            Some(TagValue::String(text)) => Ok(names.text(&text)),
            Some(other) => Err(Error::Metric(format!(
                "record {}: tag {tag} holds a {}, and SamToFastqWithTags takes text (Z) tags \
                 (Picard: Value for tag {tag} is not a String)",
                shown(),
                java_class(&other)
            ))),
        }
    }

    /// The tag read of `read` under `header` (`writeTagRecords`).
    pub(super) fn record(
        &self,
        read: &RawRecord,
        names: Names,
        header: &[u8],
    ) -> Result<FastqRecord> {
        let mut bases = Vec::new();
        for (at, tag) in self.sequence.iter().enumerate() {
            if at > 0 {
                bases.extend_from_slice(self.separator.as_bytes());
            }
            bases.extend(self.value(read, names, tag)?);
        }
        let qualities = match &self.quality {
            None => {
                let length = String::from_utf8_lossy(&bases).encode_utf16().count();
                vec![b'~'; length]
            }
            Some(tags) => {
                let gap = vec![b'~'; self.separator.encode_utf16().count()];
                let mut out = Vec::new();
                for (at, tag) in tags.iter().enumerate() {
                    if at > 0 {
                        out.extend_from_slice(&gap);
                    }
                    out.extend(self.value(read, names, tag)?);
                }
                out
            }
        };
        Ok(FastqRecord {
            name: header.to_vec(),
            bases,
            quality_header: Vec::new(),
            qualities,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn split_as_java() {
        assert_eq!(java_split("CR,UR,"), ["CR", "UR"]);
        assert_eq!(java_split(" CR,,UR "), ["CR", "", "UR"]);
        assert_eq!(java_split("CR"), ["CR"]);
        assert_eq!(java_split(""), [""]);
        assert!(java_split(",,").is_empty());
    }
}
