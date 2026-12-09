//! The two-column map files of CrosscheckFingerprints (`INPUT_SAMPLE_MAP`,
//! `SECOND_INPUT_SAMPLE_MAP`, `INPUT_SAMPLE_FILE_MAP`,
//! `SAMPLE_INDIVIDUAL_MAP`, the two index maps), read as
//! `getStringStringMap` reads them through Picard's `TabbedInputParser(false,
//! file)`, and the sentences of the sample remaps.
//!
//! The parser skips empty lines and lines that start with `#`, splits at
//! each tab (two tabs in a row give an empty column), and takes the column
//! count of the first line it parses for every line: a shorter line is
//! padded with `null`s, a longer one fails, and fails before the entry
//! ahead of it is checked. `getCurrentLine()` lags one
//! line behind the reader: when a line's entry is checked, the reader has
//! already read up to the next entry's line, and the current line is the
//! last line before it that is no comment (an empty line counts). Picard
//! 3.5.0 probes on 18 map files hold each rule (`fingerprint/tests/`
//! `crosscheck.rs`, `tsv_sentences` and `tsv_parser_against_picard_probes`).

use std::path::Path;

use crate::compare_metrics::JavaFile;
use crate::error::{Error, Result};
use crate::java::StringHashSet;

/// The largest map file read, in bytes.
pub const MAX_MAP_BYTES: u64 = 64 << 20;
/// The longest line of a map file, in bytes.
pub const MAX_MAP_LINE_BYTES: usize = 1 << 20;

/// `calculateWordCount` with grouped delimiters kept apart: one column per
/// tab-separated piece, an empty piece included.
fn word_count(line: &str) -> usize {
    let mut words = 0;
    let mut delimiter = true;
    for b in line.bytes() {
        if b == b'\t' {
            if delimiter {
                words += 1;
            }
            delimiter = true;
        } else {
            if delimiter {
                words += 1;
            }
            delimiter = false;
        }
    }
    if delimiter {
        words += 1;
    }
    words
}

/// `parseLine` into `count` columns, `None` for `null`; `Err(index)` with
/// the parser's index at its `ArrayIndexOutOfBoundsException`.
fn parse_line(line: &str, count: usize) -> std::result::Result<Vec<Option<&str>>, usize> {
    let mut parts: Vec<Option<&str>> = vec![None; count];
    let mut delimiter = true;
    let mut index = 0;
    let mut start = 0;
    for (i, b) in line.bytes().enumerate() {
        if b == b'\t' {
            // `parts[index++] = ...`: the index moves before the store fails.
            if index >= count {
                return Err(index + 1);
            }
            parts[index] = if delimiter {
                None
            } else {
                Some(&line[start..i])
            };
            index += 1;
            delimiter = true;
        } else {
            if delimiter {
                start = i;
            }
            delimiter = false;
        }
    }
    if !delimiter {
        if index >= count {
            return Err(index);
        }
        parts[index] = Some(&line[start..]);
    }
    Ok(parts)
}

/// `Arrays.toString` of a parsed line.
fn array_text(parts: &[Option<&str>]) -> String {
    let cells: Vec<&str> = parts.iter().map(|p| p.unwrap_or("null")).collect();
    format!("[{}]", cells.join(", "))
}

/// `getStringStringMap(file, option)`: the pairs of `path` in file order,
/// at most [`MAX_MAP_BYTES`] bytes and [`MAX_MAP_LINE_BYTES`] per line.
/// Picard's sentences for a line without two columns and for a first
/// column seen twice; a line of two columns with an empty one (Picard's
/// `null`) is refused with a bammetrics sentence.
pub fn read_two_column(path: &Path, option: &str) -> Result<Vec<(String, String)>> {
    let text = crate::text_input::read_text(path, MAX_MAP_BYTES)?;
    let lines = crate::text_input::read_lines(path, &text, MAX_MAP_LINE_BYTES, usize::MAX)?;
    let absolute = JavaFile::new(&path.to_string_lossy()).absolute;
    let records: Vec<usize> = (0..lines.len())
        .filter(|&i| !lines[i].is_empty() && !lines[i].starts_with('#'))
        .collect();
    // The current line once the reader stopped before line `bound`.
    let current = |bound: usize| -> &str {
        (0..bound)
            .rev()
            .map(|i| lines[i])
            .find(|line| !line.starts_with('#'))
            .unwrap_or("null")
    };
    let count = records.first().map_or(0, |&at| word_count(lines[at]));
    let parse = |at: usize| {
        let line = lines[at];
        parse_line(line, count).map_err(|index| {
            Error::Metric(format!(
                "Unexpected number of elements found when parsing file {absolute}: {index}.  \
                 Expected a maximum of {count} elements per line:{line}"
            ))
        })
    };
    let mut pairs: Vec<(String, String)> = Vec::new();
    let mut seen = std::collections::HashSet::new();
    for (r, &at) in records.iter().enumerate() {
        let parts = parse(at)?;
        // The parser reads one entry ahead: the next line fails before
        // this entry is checked (probe `space_hash`).
        if let Some(&next) = records.get(r + 1) {
            parse(next)?;
        }
        let bound = records.get(r + 1).copied().unwrap_or(lines.len());
        if parts.len() != 2 {
            return Err(Error::Metric(format!(
                "Each line of the {option} must have exactly two strings separated by a tab. \
                 Found: [{}] right before [{}], in {absolute}",
                array_text(&parts),
                current(bound)
            )));
        }
        let key = parts[0].unwrap_or("null");
        if !seen.insert(parts[0]) {
            return Err(Error::Metric(format!(
                "Strings in first column of the {option} must be unique. found [{key}] twice. \
                 Right before [{}] in {absolute}",
                current(bound)
            )));
        }
        let (Some(first), Some(second)) = (parts[0], parts[1]) else {
            return Err(Error::Metric(format!(
                "Line {} of the {option} {absolute} has an empty column ({}); Picard 3.5.0 \
                 reads it as null, which bammetrics refuses",
                at + 1,
                array_text(&parts)
            )));
        };
        pairs.push((first.to_owned(), second.to_owned()));
    }
    Ok(pairs)
}

/// The refusal of `remapFingerprints` when the sample names after the map
/// (`resulting`, in Picard's list order) repeat: `Duplicates are:` lists
/// every distinct name in that order, as Picard's set of first sightings
/// does. `None` when no name repeats.
pub fn duplicates_sentence(option: &str, resulting: &[String]) -> Option<String> {
    let mut unique: Vec<&str> = Vec::new();
    for name in resulting {
        if !unique.contains(&name.as_str()) {
            unique.push(name);
        }
    }
    (unique.len() != resulting.len()).then(|| {
        format!(
            "After applying the mapping found in the {option} the resulting sample names must be \
             unique when taken together with the remaining unmapped samples. Duplicates are: [{}]",
            unique.join(", ")
        )
    })
}

/// The refusal of `remapFingerprintsFromFiles` for a file holding several
/// samples: `samples` joined with nothing between them in `HashSet`
/// order, the parenthesis never closed, as Picard prints it.
pub fn multiple_samples_sentence(file: &str, samples: &[&str]) -> String {
    let mut set = StringHashSet::new();
    for sample in samples {
        set.insert(sample);
    }
    format!(
        "fingerprinting file ({file}in INPUT_SAMPLE_FILE_MAP contains multiple samples: {}",
        set.iter().concat()
    )
}
