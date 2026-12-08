//! The `Coverage gaps` table (docs/06 section 1.7): the BED
//! `CollectCoverageGaps` writes as `GAPS_FILE`, read from beside the
//! `CoverageGapMetrics` file (`<metrics path>.bed`, the name `qc` gives
//! it), its longest gaps first.

use std::io::Read;
use std::path::Path;

/// The short class name of the gap metrics.
pub const CLASS: &str = "CoverageGapMetrics";

/// The most gaps the table shows.
pub const SHOWN: usize = 200;

/// Maximum bytes read from a coverage-gaps BED sidecar.
pub const MAX_BED_BYTES: usize = 64 * 1024 * 1024;

/// Read a coverage-gaps BED sidecar up to [`MAX_BED_BYTES`].
pub fn read_file(path: &Path) -> std::io::Result<String> {
    let file = std::fs::File::open(path)?;
    let mut buf = Vec::new();
    file.take(MAX_BED_BYTES as u64 + 1).read_to_end(&mut buf)?;
    if buf.len() > MAX_BED_BYTES {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            format!("gaps BED exceeds {MAX_BED_BYTES} bytes"),
        ));
    }
    String::from_utf8(buf).map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))
}

/// One line of the gaps BED. Depths are kept as printed.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Gap {
    pub chrom: String,
    /// 0-based, half-open, as BED has it.
    pub start: i64,
    pub end: i64,
    pub target: String,
    pub mean_depth: String,
    pub min_depth: String,
}

/// The gaps of a BED text: `#` lines are skipped, a line with fewer than
/// six fields or a start or end that is not a number is skipped too.
pub fn parse(text: &str) -> Vec<Gap> {
    text.lines()
        .filter(|line| !line.starts_with('#') && !line.trim().is_empty())
        .filter_map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            let [chrom, start, end, target, mean_depth, min_depth, ..] = fields[..] else {
                return None;
            };
            let start: i64 = start.parse().ok()?;
            let end: i64 = end.parse().ok()?;
            if start < 0 || end < start || start == i64::MAX {
                return None;
            }
            Some(Gap {
                chrom: chrom.to_owned(),
                start,
                end,
                target: target.to_owned(),
                mean_depth: mean_depth.to_owned(),
                min_depth: min_depth.to_owned(),
            })
        })
        .collect()
}

/// The `n` longest gaps, longest first (file order between equal lengths),
/// and the total count.
pub fn longest(gaps: &[Gap], n: usize) -> (Vec<&Gap>, usize) {
    let mut sorted: Vec<&Gap> = gaps.iter().collect();
    sorted.sort_by_key(|g| std::cmp::Reverse(g.end.saturating_sub(g.start)));
    sorted.truncate(n);
    (sorted, gaps.len())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bed_lines_parse_and_sort_by_length() {
        let text = "#chrom\tstart\tend\ttarget\tmean_depth\tmin_depth\n\
                    chr1\t1000\t1200\tt1\t0.5\t0\n\
                    chr1\t2000\t2400\tt2\t3.25\t1\n\
                    bad line\n\
                    chr2\t10\t20\tt3\t0\t0\n";
        let gaps = parse(text);
        assert_eq!(gaps.len(), 3);
        assert_eq!(gaps[1].mean_depth, "3.25");
        let (shown, total) = longest(&gaps, 2);
        assert_eq!(total, 3);
        assert_eq!(
            shown.iter().map(|g| g.target.as_str()).collect::<Vec<_>>(),
            ["t2", "t1"]
        );
        assert_eq!(longest(&[], 5), (Vec::new(), 0));
    }

    #[test]
    fn rejects_negative_or_inverted_coordinates() {
        let text = "chr1\t-5\t10\tneg\t0\t0\n\
                    chr1\t200\t100\tinv\t0\t0\n\
                    chr1\t9223372036854775807\t9223372036854775807\tmax\t0\t0\n\
                    chr1\t10\t20\tok\t1\t0\n";
        let gaps = parse(text);
        assert_eq!(gaps.len(), 1);
        assert_eq!(gaps[0].target, "ok");
    }
}
