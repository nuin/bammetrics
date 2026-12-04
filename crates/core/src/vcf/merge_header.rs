//! htsjdk 5.0.0's `VCFUtils.smartMergeHeaders(headers, false)`: the lines
//! of several headers merged into one set, as `SortVcf`, `MergeVcfs` and
//! `CombineGenotypingArrayVcfs` write it.
//!
//! - The headers are taken in the order given, each header's lines in the
//!   order it writes them (`getMetaDataInSortedOrder`). Each line has a
//!   key: `INFO-<ID>`, `FORMAT-<ID>`, `FILTER-<ID>`, `contig-<ID>` and
//!   `<key>-<ID>` for the other lines of `<...>` pairs, the key alone for a
//!   `##key=value` line. The first line of a key is kept; a later line of
//!   the key changes it only as follows.
//! - A later `##INFO` or `##FORMAT` line whose `Number` differs, of the
//!   same `Type`, sets the kept line's `Number` to `.`
//!   (`setNumberToUnbounded`). Of an `Integer` and a `Float` line the first
//!   is kept, whichever it is. Any other pair of types fails with htsjdk's
//!   sentence. `Description`, `Source` and `Version` are never compared.
//! - A later line of another kind (a `##key=value` line whose key is
//!   `INFO-X`, say) fails: `Incompatible header types`.
//! - A plain key repeated keeps one line, even inside one header: two
//!   `##source` lines become the one written first.
//! - A `VCFv4.3` header merged with a header of any other version fails;
//!   other versions mix freely. The merged header has no version: it is
//!   written as `VCFv4.2`.
//!
//! [`MergedLines::into_header`] is `new VCFHeader(lines, samples)`; its
//! lines are written sorted, as [`VcfHeader::each_line`] writes any.

use std::collections::HashMap;

use super::full_header::{HeaderLine, Line};
use super::{Count, VcfHeader};
use crate::error::{Error, Result};

/// The lines of a merge, in the order their keys were first met.
#[derive(Clone, Debug)]
pub struct MergedLines {
    lines: Vec<HeaderLine>,
}

/// What `line.getClass()` tells apart among lines of one key.
fn class(line: &Line) -> (&str, bool) {
    match line {
        Line::Compound { key, .. } => (key, true),
        Line::Structured { key, .. } => (key, true),
        Line::Other { .. } => ("", false),
    }
}

/// The key of the merge's `LinkedHashMap`.
fn map_key(line: &HeaderLine) -> String {
    match line.id() {
        Some(id) => format!("{}-{id}", line.key()),
        None => line.key().to_owned(),
    }
}

/// `enforceHeaderVersionMergePolicy`: `VCFv4.3` mixes with no other
/// version.
fn check_versions(versions: &mut Vec<u8>, minor: u8) -> Result<()> {
    if !versions.contains(&minor) {
        versions.push(minor);
    }
    if versions.len() > 1 && versions.contains(&3) {
        let others: Vec<String> = versions
            .iter()
            .filter(|&&v| v != 3)
            .map(|v| format!("VCFv4.{v}"))
            .collect();
        return Err(Error::Metric(format!(
            "Attempt to merge version VCFv4.3 header with incompatible header version {}",
            others.join(" ")
        )));
    }
    Ok(())
}

/// `smartMergeHeaders(headers, false)`.
pub fn smart_merge(headers: &[&VcfHeader]) -> Result<MergedLines> {
    smart_merge_with(headers, true)
}

/// [`smart_merge`] with the version policy only when `versions`: Picard
/// 3.5.0 `CombineGenotypingArrayVcfs` merges a `VCFv4.3` header with a
/// `VCFv4.2` one, as `getVCFHeaderVersion` is null for the headers its
/// `VCFFileReader`s read.
pub fn smart_merge_with(headers: &[&VcfHeader], versions: bool) -> Result<MergedLines> {
    let mut lines: Vec<HeaderLine> = Vec::new();
    let mut keys: HashMap<String, usize> = HashMap::new();
    let mut seen = Vec::with_capacity(2);
    for header in headers {
        // Every header holds its version line, so each is checked.
        if versions {
            check_versions(&mut seen, header.minor())?;
        }
        for line in header.sorted_lines().map_err(Error::Metric)? {
            let key = map_key(&line);
            let Some(&at) = keys.get(&key) else {
                keys.insert(key, lines.len());
                lines.push(line);
                continue;
            };
            let other = &mut lines[at];
            if class(&line.line) != class(&other.line) {
                return Err(Error::Metric(format!(
                    "Incompatible header types: {} {}",
                    line.text(),
                    other.text()
                )));
            }
            let (
                Line::Compound { count, ty, .. },
                Line::Compound {
                    count: kept_count,
                    ty: kept_ty,
                    ..
                },
            ) = (&line.line, &mut other.line)
            else {
                // Equal or not, the first line of the key is kept.
                continue;
            };
            if count == kept_count && ty == kept_ty {
                continue;
            }
            if ty == kept_ty {
                *kept_count = Count::Unbounded;
            } else if !matches!(
                (ty.as_str(), kept_ty.as_str()),
                ("Integer", "Float") | ("Float", "Integer")
            ) {
                return Err(Error::Metric(format!(
                    "Incompatible header types, collision between these two types: {} {}",
                    line.text(),
                    other.text()
                )));
            }
        }
    }
    Ok(MergedLines { lines })
}

impl MergedLines {
    /// `removeIf(line -> keys.contains(line.getKey()))`.
    pub fn remove_keys(&mut self, keys: &[&str]) {
        self.lines.retain(|line| !keys.contains(&line.key()));
    }

    /// The text of each line, without its `##`, in merge order.
    pub fn texts(&self) -> Vec<String> {
        self.lines.iter().map(HeaderLine::text).collect()
    }

    /// `new VCFHeader(lines, samples)`.
    pub fn into_header(self, samples: Vec<String>) -> Result<VcfHeader> {
        VcfHeader::from_lines(self.lines, samples).map_err(Error::Metric)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn header(version: u8, body: &str) -> VcfHeader {
        let text = format!(
            "##fileformat=VCFv4.{version}\n{body}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        );
        VcfHeader::read(&mut text.as_bytes()).expect("a header")
    }

    fn merged(headers: &[&VcfHeader]) -> String {
        smart_merge(headers)
            .expect("merges")
            .into_header(Vec::new())
            .expect("a header")
            .text()
    }

    #[test]
    fn smart_merge_unbounded_number() {
        let a = header(
            2,
            "##INFO=<ID=XX,Number=1,Type=Integer,Description=\"first\",Source=s>\n",
        );
        let b = header(
            2,
            "##INFO=<ID=XX,Number=2,Type=Integer,Description=\"second\">\n",
        );
        let text = merged(&[&a, &b]);
        assert!(
            text.contains(
                "##INFO=<ID=XX,Number=.,Type=Integer,Description=\"first\",Source=\"s\">\n"
            ),
            "{text}"
        );
        assert_eq!(text.matches("ID=XX").count(), 1);
        // The codec repairs a standard line as it reads it, so `DP` of
        // `Number=A` reads as the standard `Number=1` and merges equal.
        let a = header(
            2,
            "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n",
        );
        let b = header(
            2,
            "##INFO=<ID=DP,Number=A,Type=Integer,Description=\"d\">\n",
        );
        assert!(
            merged(&[&a, &b]).contains("##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n")
        );
        // Two lines of one ID inside one header merge the same way.
        let one = header(
            2,
            "##FORMAT=<ID=ZZ,Number=1,Type=String,Description=\"z\">\n\
             ##FORMAT=<ID=ZZ,Number=R,Type=String,Description=\"y\">\n",
        );
        assert!(
            merged(&[&one]).contains("##FORMAT=<ID=ZZ,Number=.,Type=String,Description=\"z\">\n")
        );
    }

    #[test]
    fn smart_merge_float_kept_over_integer() {
        let float = header(2, "##INFO=<ID=Q,Number=1,Type=Float,Description=\"f\">\n");
        let integer = header(2, "##INFO=<ID=Q,Number=A,Type=Integer,Description=\"i\">\n");
        let text = merged(&[&float, &integer]);
        assert!(
            text.contains("##INFO=<ID=Q,Number=1,Type=Float,Description=\"f\">\n"),
            "{text}"
        );
        // The other order keeps the Integer line: htsjdk logs a promotion
        // it never stores.
        let text = merged(&[&integer, &float]);
        assert!(
            text.contains("##INFO=<ID=Q,Number=A,Type=Integer,Description=\"i\">\n"),
            "{text}"
        );
        // Description, Source and Version are not compared.
        let other = header(
            2,
            "##INFO=<ID=Q,Number=1,Type=Float,Description=\"g\",Version=\"3\">\n",
        );
        let text = merged(&[&float, &other]);
        assert!(text.contains("##INFO=<ID=Q,Number=1,Type=Float,Description=\"f\">\n"));
        assert_eq!(text.matches("ID=Q,").count(), 1);
    }

    #[test]
    fn smart_merge_incompatible_types_fails() {
        let integer = header(
            2,
            "##FORMAT=<ID=AB,Number=1,Type=Integer,Description=\"i\">\n",
        );
        let string = header(
            2,
            "##FORMAT=<ID=AB,Number=1,Type=String,Description=\"s\">\n",
        );
        let error = smart_merge(&[&integer, &string]).unwrap_err().to_string();
        assert!(
            error.contains(
                "Incompatible header types, collision between these two types: \
                 FORMAT=<ID=AB,Number=1,Type=String,Description=\"s\"> \
                 FORMAT=<ID=AB,Number=1,Type=Integer,Description=\"i\">"
            ),
            "{error}"
        );
        // The codec refuses a plain line whose key starts as an ID line's
        // (`##INFO-AB=x`), so two lines of one key always share a class.
        let text =
            "##fileformat=VCFv4.2\n##INFO-AB=x\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        assert!(VcfHeader::read(&mut text.as_bytes()).is_err());
    }

    #[test]
    fn smart_merge_repeated_plain_key_keeps_sorted_first() {
        let a = header(
            2,
            "##source=zeta\n##source=alpha\n##contig=<ID=c1,length=5>\n\
             ##FILTER=<ID=q,Description=\"a\">\n",
        );
        let b = header(
            2,
            "##source=beta\n##reference=r\n##contig=<ID=c1,length=9>\n\
             ##FILTER=<ID=q,Description=\"b\">\n",
        );
        let text = merged(&[&a, &b]);
        assert_eq!(
            text,
            "##fileformat=VCFv4.2\n##FILTER=<ID=q,Description=\"a\">\n\
             ##contig=<ID=c1,length=5>\n##reference=r\n##source=alpha\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        );
    }

    #[test]
    fn smart_merge_versions() {
        let four_three = header(3, "##source=a\n");
        let four_two = header(2, "##source=b\n");
        let four_one = header(1, "");
        let error = smart_merge(&[&four_three, &four_two])
            .unwrap_err()
            .to_string();
        assert!(
            error.contains(
                "Attempt to merge version VCFv4.3 header with incompatible header version VCFv4.2"
            ),
            "{error}"
        );
        assert!(smart_merge(&[&four_one, &four_two]).is_ok());
        let merged = smart_merge(&[&four_three, &four_three])
            .expect("merges")
            .into_header(vec!["S1".to_owned()])
            .expect("a header");
        assert_eq!(merged.minor(), 2);
        assert!(merged.text().starts_with("##fileformat=VCFv4.2\n"));
        assert!(merged.text().ends_with("INFO\tFORMAT\tS1\n"));
    }

    #[test]
    fn merged_header_keeps_contig_places_and_lookups() {
        let a = header(
            2,
            "##contig=<ID=c2,length=3>\n##contig=<ID=c1,length=5>\n\
             ##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n",
        );
        let b = header(
            2,
            "##contig=<ID=c2,length=3>\n##contig=<ID=c1,length=5>\n\
             ##INFO=<ID=NEW,Number=0,Type=Flag,Description=\"n\">\n##FILTER=<ID=f,Description=\"x\">\n",
        );
        let mut lines = smart_merge(&[&a, &b]).expect("merges");
        lines.remove_keys(&["FILTER"]);
        let merged = lines.into_header(Vec::new()).expect("a header");
        assert_eq!(
            merged.contig_ranks(),
            [("c2".to_owned(), 0), ("c1".to_owned(), 1)]
        );
        let names: Vec<&str> = merged
            .dictionary()
            .expect("contigs")
            .iter()
            .map(|c| c.name.as_str())
            .collect();
        assert_eq!(names, ["c2", "c1"]);
        assert_eq!(merged.info("NEW").map(|d| d.flag), Some(true));
        assert!(!merged.has_filter("f"));
        assert!(!merged.site().end_is_flag);
        assert_eq!(merged.site().contigs.len(), 2);
    }
}
