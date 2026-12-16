//! htsjdk 5.0.0 `DuplicateSetIterator.next` over records already in
//! duplicate order (`SAMRecordDuplicateComparator`).
//!
//! A set starts with its first record, the representative. The next record
//! joins when `duplicateSetCompare(representative, record)` is 0, and then
//! becomes the representative when `compare(representative, record)` is
//! above 0. A record whose set order is below 0 starts the next set; above 0
//! is htsjdk's "not sorted in duplicate order". An unmapped or secondary or
//! supplementary representative closes its set at the next record, whatever
//! that record is.
//!
//! Users: `CompareSAMs LENIENT_DUP` (`compare_sams/duplicates.rs`),
//! `CollectUmiPrevalenceMetrics` (`umi_prevalence.rs`) and
//! `SimpleMarkDuplicatesWithMateCigar`.

use std::cmp::Ordering;

use crate::error::{Error, Result};
use crate::sam_order::DuplicateKey;

/// What the set walk reads from one record.
pub trait SetMember {
    /// The record's duplicate key.
    fn key(&self) -> &DuplicateKey<'_>;
    /// Flag 0x4.
    fn is_unmapped(&self) -> bool;
    /// Flag 0x100 or 0x800.
    fn is_secondary_or_supplementary(&self) -> bool;
    /// The record as htsjdk's `getSAMString` prints it, for the order error.
    fn sam_text(&self) -> String;
}

/// The sets of a sorted record stream.
pub struct DuplicateSets<I, T>
where
    I: Iterator<Item = Result<T>>,
    T: SetMember,
{
    members: I,
    /// The first record of the next set.
    ahead: Option<T>,
    started: bool,
}

impl<I, T> DuplicateSets<I, T>
where
    I: Iterator<Item = Result<T>>,
    T: SetMember,
{
    pub fn new(members: I) -> Self {
        Self {
            members,
            ahead: None,
            started: false,
        }
    }

    fn next_member(&mut self) -> Result<Option<T>> {
        self.members.next().transpose()
    }

    /// The next set, its records in input order; `None` after the last.
    pub fn next_set(&mut self) -> Result<Option<Vec<T>>> {
        if !self.started {
            self.started = true;
            self.ahead = self.next_member()?;
        }
        let Some(first) = self.ahead.take() else {
            return Ok(None);
        };
        let mut records = vec![first];
        let mut representative = 0;
        while let Some(member) = self.next_member()? {
            let rep = &records[representative];
            let order = if rep.is_unmapped() || rep.is_secondary_or_supplementary() {
                Ordering::Less
            } else {
                rep.key().set_order(member.key())
            };
            match order {
                Ordering::Greater => {
                    return Err(Error::Metric(format!(
                        "The input records were not sorted in duplicate order:\n{}\n{}",
                        rep.sam_text(),
                        member.sam_text()
                    )));
                }
                Ordering::Less => {
                    self.ahead = Some(member);
                    break;
                }
                Ordering::Equal => {
                    let replace = rep.key().compare(member.key()) == Ordering::Greater;
                    records.push(member);
                    if replace {
                        representative = records.len() - 1;
                    }
                }
            }
        }
        Ok(Some(records))
    }
}

#[cfg(test)]
mod tests {
    use std::borrow::Cow;

    use super::*;

    const UNMAPPED: u16 = 0x4;
    const SECONDARY: u16 = 0x100;

    struct Rec {
        key: DuplicateKey<'static>,
    }

    impl SetMember for Rec {
        fn key(&self) -> &DuplicateKey<'_> {
            &self.key
        }
        fn is_unmapped(&self) -> bool {
            self.key.flags & UNMAPPED != 0
        }
        fn is_secondary_or_supplementary(&self) -> bool {
            self.key.flags & (SECONDARY | 0x800) != 0
        }
        fn sam_text(&self) -> String {
            String::from_utf8_lossy(&self.key.name).into_owned()
        }
    }

    /// An unpaired forward record at `coordinate` with `score`.
    fn rec(name: &str, coordinate: i32, flags: u16, score: i16) -> Rec {
        Rec {
            key: DuplicateKey {
                library: 1,
                reference_id: 0,
                read_coordinate: coordinate,
                flags,
                mate_reference_id: -1,
                mate_coordinate: -1,
                score,
                unscored: false,
                read_group: None,
                name: Cow::Owned(name.as_bytes().to_vec()),
            },
        }
    }

    fn sets(records: Vec<Rec>) -> Result<Vec<Vec<String>>> {
        let mut walk = DuplicateSets::new(records.into_iter().map(Ok));
        let mut out = Vec::new();
        while let Some(set) = walk.next_set()? {
            out.push(set.iter().map(SetMember::sam_text).collect());
        }
        Ok(out)
    }

    #[test]
    fn closes_on_secondary_representative() {
        let found = sets(vec![
            rec("a", 100, SECONDARY, 10),
            rec("b", 100, 0, 5),
            rec("c", 100, 0, 4),
        ])
        .unwrap();
        assert_eq!(found, [vec!["a"], vec!["b", "c"]]);
    }

    #[test]
    fn closes_on_unmapped_representative() {
        let found = sets(vec![
            rec("a", 100, UNMAPPED, 0),
            rec("b", 100, UNMAPPED, 0),
            rec("c", 200, 0, 1),
        ])
        .unwrap();
        assert_eq!(found, [vec!["a"], vec!["b"], vec!["c"]]);
    }

    #[test]
    fn out_of_order_names_both_records() {
        let error = sets(vec![rec("late", 200, 0, 1), rec("early", 100, 0, 1)]).unwrap_err();
        assert_eq!(
            error.to_string(),
            "The input records were not sorted in duplicate order:\nlate\nearly"
        );
    }

    #[test]
    fn representative_replaced_by_better() {
        // The secondary `s` scores higher than `a`, so it becomes the
        // representative and closes the set at `c`, which would otherwise
        // have joined.
        let found = sets(vec![
            rec("a", 100, 0, 1),
            rec("s", 100, SECONDARY, 9),
            rec("c", 100, 0, 0),
        ])
        .unwrap();
        assert_eq!(found, [vec!["a", "s"], vec!["c"]]);
        let kept = sets(vec![
            rec("a", 100, 0, 9),
            rec("s", 100, SECONDARY, 1),
            rec("c", 100, 0, 0),
        ])
        .unwrap();
        assert_eq!(kept, [vec!["a", "s", "c"]]);
    }
}
