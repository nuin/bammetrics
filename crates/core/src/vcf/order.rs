//! The record order of htsjdk 5.0.0's `VariantContextComparator` and the
//! dictionary check `SAMSequenceDictionary.assertSameDictionary`, shared by
//! the tools that gather, sort and merge VCFs.
//!
//! - [`Place`] is a record's `CHROM` and `POS`.
//! - [`Comparator`] orders places by contig, then start. The contig's
//!   index is its `##contig` line's place: among the deduplicated
//!   dictionary for `GatherVcfs` ([`Comparator::new`]), or among every
//!   `##contig` line of a header, the first line of an `ID` kept
//!   ([`Comparator::of_header`], the `contigIndex` htsjdk's codec gives
//!   each line). Both differences are Java `int` subtractions. A contig the
//!   lines lack is Picard's `NullPointerException`, met only when a
//!   comparison needs it.
//! - [`same_dictionary`] compares two dictionaries as htsjdk compares them:
//!   the same count, and at each place the same name and length, a length
//!   of 0 (or none) matching any.

use std::cmp::Ordering;
use std::collections::HashMap;
use std::path::Path;

use super::{Contig, Dictionary, VcfHeader};
use crate::error::{Error, Result};

/// A record's place: its contig and start.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Place {
    pub contig: String,
    pub start: i64,
}

impl Place {
    /// The `CHROM` and `POS` of a record line, `None` for a line the codec
    /// skips (a `#` line or an empty one).
    pub fn of(line: &str) -> std::result::Result<Option<Self>, String> {
        if line.is_empty() || line.starts_with('#') {
            return Ok(None);
        }
        let mut fields = line.splitn(3, '\t');
        let contig = fields.next().unwrap_or_default();
        let pos = fields.next().unwrap_or_default();
        let start = pos
            .parse::<i64>()
            .map_err(|_| format!("a record whose POS is not a number: {pos:?}"))?;
        Ok(Some(Self {
            contig: contig.to_owned(),
            start,
        }))
    }
}

impl std::fmt::Display for Place {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}:{}", self.contig, self.start)
    }
}

/// The sign of Java's `int` subtraction `a - b`, which wraps.
fn java_difference(a: i32, b: i32) -> Ordering {
    a.wrapping_sub(b).cmp(&0)
}

/// htsjdk's `VariantContextComparator`: contig by index, then start.
#[derive(Clone, Debug)]
pub struct Comparator {
    order: HashMap<String, u32>,
}

impl Comparator {
    /// The comparator `GatherVcfs` builds from the first input's
    /// dictionary: each contig at its place in the dictionary, the first of
    /// a name kept.
    pub fn new(dictionary: &Dictionary) -> Self {
        let mut order = HashMap::with_capacity(dictionary.len());
        for (at, contig) in dictionary.iter().enumerate() {
            order
                .entry(contig.name.clone())
                .or_insert(u32::try_from(at).unwrap_or(u32::MAX));
        }
        Self { order }
    }

    /// `new VariantContextComparator(header.getContigLines())`: each contig
    /// at the index of its `##contig` line among every such line of
    /// `header` ([`VcfHeader::contig_ranks`]).
    pub fn of_header(header: &VcfHeader) -> Self {
        Self {
            order: header.contig_ranks().into_iter().collect(),
        }
    }

    /// The comparator holds no contig: htsjdk's constructor refuses one
    /// made from no `##contig` line.
    pub fn is_empty(&self) -> bool {
        self.order.is_empty()
    }

    /// `VariantContextComparator.isCompatible`: every `##contig` line of
    /// `header` names a contig of this comparator at the same index. A
    /// subset is compatible; lengths are not compared.
    pub fn is_compatible(&self, header: &VcfHeader) -> bool {
        header
            .contig_ranks()
            .iter()
            .all(|(name, rank)| self.order.get(name) == Some(rank))
    }

    /// The index of `contig`; one the comparator lacks is the failure of
    /// Picard's `NullPointerException`.
    pub fn index(&self, contig: &str) -> Result<u32> {
        self.order.get(contig).copied().ok_or_else(|| {
            Error::Metric(format!(
                "a record on {contig}, a contig the ##contig lines of the first input lack \
                 (Picard fails with a NullPointerException comparing it)"
            ))
        })
    }

    /// Two places in record order: the contig indexes, then the starts, each
    /// as Java's `int` subtraction.
    pub fn compare(&self, a: &Place, b: &Place) -> Result<Ordering> {
        Ok(self.compare_keys(
            (self.index(&a.contig)?, a.start as i32),
            (self.index(&b.contig)?, b.start as i32),
        ))
    }

    /// [`Comparator::compare`] of two (contig index, start) keys.
    pub fn compare_keys(&self, a: (u32, i32), b: (u32, i32)) -> Ordering {
        key_order(&a, &b)
    }
}

/// The order of two (contig index, start) keys: the Java `int`
/// difference of the indexes, then of the starts.
pub fn key_order(a: &(u32, i32), b: &(u32, i32)) -> Ordering {
    java_difference(a.0 as i32, b.0 as i32).then(java_difference(a.1, b.1))
}

/// How [`same_dictionary`] words its failure.
#[derive(Clone, Copy, Debug)]
pub enum Wrap<'p> {
    /// `GatherVcfs`: htsjdk's sentence, a record present in only one
    /// dictionary followed by the file that lacks or adds it.
    Gather(&'p Path),
    /// `SortVcf`: htsjdk's sentence as the `AssertionError` its
    /// `IllegalArgumentException` wraps prints it.
    Assertion,
}

/// `SAMSequenceRecord.toString` of a `##contig` entry at `at`.
pub fn sequence_record(contig: &Contig, at: usize) -> String {
    format!(
        "SAMSequenceRecord(name={},length={},dict_index={at},assembly=null,alternate_names=[])",
        contig.name,
        contig.length.unwrap_or(0)
    )
}

/// `SAMSequenceDictionary.assertSameDictionary` of `first` against
/// `other`: the same count, and at each place the same name and length,
/// a length of 0 (or none) matching any.
pub fn same_dictionary(first: &Dictionary, other: &Dictionary, wrap: Wrap<'_>) -> Result<()> {
    let only_one = |record: String, verb: &str| match wrap {
        Wrap::Gather(path) => Error::Metric(format!(
            "SAM dictionaries are not the same: {record} is present in only one dictionary \
             ({} {verb} it)",
            path.display()
        )),
        Wrap::Assertion => Error::Metric(format!(
            "java.lang.AssertionError: SAM dictionaries are not the same: {record} is present \
             in only one dictionary."
        )),
    };
    for (at, expected) in first.iter().enumerate() {
        let Some(found) = other.get(at) else {
            return Err(only_one(sequence_record(expected, at), "lacks"));
        };
        let lengths = match (expected.length.unwrap_or(0), found.length.unwrap_or(0)) {
            (0, _) | (_, 0) => true,
            (a, b) => a == b,
        };
        if expected.name != found.name || !lengths {
            let prefix = match wrap {
                Wrap::Gather(_) => "",
                Wrap::Assertion => "java.lang.AssertionError: ",
            };
            return Err(Error::Metric(format!(
                "{prefix}SAM dictionaries are not the same: {} was found when {} was expected.",
                sequence_record(found, at),
                sequence_record(expected, at)
            )));
        }
    }
    if let Some(extra) = other.get(first.len()) {
        return Err(only_one(sequence_record(extra, first.len()), "adds"));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn header(text: &str) -> VcfHeader {
        VcfHeader::read(&mut text.as_bytes()).expect("a header")
    }

    const COLUMNS: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";

    /// The codec numbers every `##contig` line; a second line of an `ID`
    /// keeps its number but the comparator keeps the first.
    #[test]
    fn contig_ranks_keep_first_of_an_id() {
        let read = header(&format!(
            "##fileformat=VCFv4.2\n##contig=<ID=c2,length=3>\n##contig=<ID=c1,length=5>\n\
             ##contig=<ID=c2,length=1>\n##contig=<ID=c3,length=1>\n{COLUMNS}"
        ));
        assert_eq!(
            read.contig_ranks(),
            [
                ("c2".to_owned(), 0),
                ("c1".to_owned(), 1),
                ("c3".to_owned(), 3)
            ]
        );
        let comparator = Comparator::of_header(&read);
        let place = |contig: &str, start| Place {
            contig: contig.to_owned(),
            start,
        };
        assert_eq!(
            comparator
                .compare(&place("c1", 1), &place("c3", 1))
                .expect("known"),
            Ordering::Less
        );
        assert_eq!(
            comparator
                .compare(&place("c2", 9), &place("c1", 1))
                .expect("known"),
            Ordering::Less
        );
        assert!(
            comparator
                .compare(&place("c9", 1), &place("c1", 1))
                .is_err()
        );
        // A subset at the same indexes is compatible; a contig at another
        // index or one the comparator lacks is not.
        let subset = header(&format!(
            "##fileformat=VCFv4.2\n##contig=<ID=c2,length=3>\n##contig=<ID=c1,length=9>\n{COLUMNS}"
        ));
        assert!(comparator.is_compatible(&subset));
        let moved = header(&format!(
            "##fileformat=VCFv4.2\n##contig=<ID=c1,length=5>\n{COLUMNS}"
        ));
        assert!(!comparator.is_compatible(&moved));
        let extra = header(&format!(
            "##fileformat=VCFv4.2\n##contig=<ID=c2,length=3>\n##contig=<ID=c1,length=5>\n\
             ##contig=<ID=c4,length=1>\n{COLUMNS}"
        ));
        assert!(!comparator.is_compatible(&extra));
        assert!(
            Comparator::of_header(&header(&format!("##fileformat=VCFv4.2\n{COLUMNS}"))).is_empty()
        );
    }

    #[test]
    fn same_dictionary_words_both_forms() {
        let contig = |name: &str, length| Contig {
            name: name.to_owned(),
            length,
        };
        let first = vec![contig("c1", Some(10)), contig("c2", Some(20))];
        let shorter = vec![contig("c1", Some(10))];
        let other_length = vec![contig("c1", Some(10)), contig("c2", Some(21))];
        let no_length = vec![contig("c1", None), contig("c2", Some(0))];
        assert!(same_dictionary(&first, &no_length, Wrap::Assertion).is_ok());
        let text = |e: Error| e.to_string();
        assert!(
            text(same_dictionary(&first, &shorter, Wrap::Assertion).unwrap_err()).contains(
                "java.lang.AssertionError: SAM dictionaries are not the same: \
                 SAMSequenceRecord(name=c2,length=20,dict_index=1,assembly=null,\
                 alternate_names=[]) is present in only one dictionary."
            )
        );
        assert!(
            text(same_dictionary(&first, &shorter, Wrap::Gather(Path::new("b.vcf"))).unwrap_err())
                .contains("is present in only one dictionary (b.vcf lacks it)")
        );
        assert!(
            text(same_dictionary(&first, &other_length, Wrap::Assertion).unwrap_err()).contains(
                "java.lang.AssertionError: SAM dictionaries are not the same: \
                 SAMSequenceRecord(name=c2,length=21,dict_index=1,assembly=null,\
                 alternate_names=[]) was found when SAMSequenceRecord(name=c2,length=20,\
                 dict_index=1,assembly=null,alternate_names=[]) was expected."
            )
        );
        assert!(
            text(same_dictionary(&shorter, &first, Wrap::Gather(Path::new("b.vcf"))).unwrap_err())
                .contains("(b.vcf adds it)")
        );
    }

    #[test]
    fn starts_compare_as_java_ints() {
        let comparator = Comparator::new(&vec![Contig {
            name: "c1".to_owned(),
            length: None,
        }]);
        assert_eq!(comparator.compare_keys((0, 5), (0, 7)), Ordering::Less);
        assert_eq!(comparator.compare_keys((0, 7), (0, 7)), Ordering::Equal);
        // `i32::MAX - (-2)` wraps negative in Java, as here.
        assert_eq!(
            comparator.compare_keys((0, i32::MAX), (0, -2)),
            Ordering::Less
        );
    }
}
