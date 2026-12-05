//! The record sort of `SortVcf`: htsjdk 5.0.0's `SortingCollection` of
//! `VariantContext`s under `VariantContextComparator`, which orders records
//! by contig index, then start, and is stable (`Arrays.parallelSort`, runs
//! merged ties-earlier).
//!
//! Each record goes in as a [`SortItem`]: the contig index and start the
//! caller read from it, its place among records of one (contig, start),
//! the input it came from and its line. Items of one key come back in the
//! order they were pushed, across spills too ([`crate::spill::Sorter`]
//! merges ties to the earlier run). The buffer holds at most the
//! `MAX_RECORDS_IN_RAM` given and at most [`SORT_BYTES`] of lines; runs are
//! BGZF level 1 under the first `TMP_DIR`.

use std::cmp::Ordering;
use std::io::{self, BufRead};
use std::path::PathBuf;
use std::sync::Arc;

use crate::error::Result;
use crate::spill::{
    DirRef, SortStats, Sorted, Sorter, Spill, TempDir, get_u64, need_bytes, need_i64, need_u64,
    put_bytes, put_i64, put_u64,
};

/// Most bytes of records ([`Spill::memory`]) the sort buffer holds.
pub const SORT_BYTES: usize = 256 << 20;
/// BGZF level of the run files.
const RUN_LEVEL: u8 = 1;
/// Bytes a [`SortItem`] holds besides its line.
const ITEM_BYTES: usize = 24;

/// One record to sort.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SortItem {
    /// The contig's index in the output header's `##contig` lines.
    pub contig: u32,
    /// `POS` as a Java `int`.
    pub start: i32,
    /// The place among records of one (contig, start): the order htsjdk's
    /// sort leaves them in ([`crate::sort_vcf`] gives it).
    pub tie: u64,
    /// The index of the input the line came from.
    pub input: u16,
    /// The record line, without its line end.
    pub line: Box<str>,
    /// The side record of a line read from a BCF, kept through a spill.
    pub side: Option<Arc<crate::bcf::SideRecord>>,
}

impl Ord for SortItem {
    /// Contig, then start, then the tie. The comparator compares with Java
    /// `int` subtraction; both are the same order for starts of one sign,
    /// which is every start the codec reads (`POS` of 0 or more).
    fn cmp(&self, other: &Self) -> Ordering {
        (self.contig, self.start, self.tie).cmp(&(other.contig, other.start, other.tie))
    }
}

impl PartialOrd for SortItem {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Spill for SortItem {
    fn encode(&self, out: &mut Vec<u8>) {
        put_u64(out, u64::from(self.contig));
        put_i64(out, i64::from(self.start));
        put_u64(out, self.tie);
        put_u64(out, u64::from(self.input));
        put_bytes(out, self.line.as_bytes());
        match &self.side {
            None => put_u64(out, 0),
            Some(side) => {
                put_u64(out, 1);
                side.encode(out);
            }
        }
    }

    fn decode(input: &mut impl BufRead) -> io::Result<Option<Self>> {
        let Some(contig) = get_u64(input)? else {
            return Ok(None);
        };
        let bad =
            |what: &str| io::Error::new(io::ErrorKind::InvalidData, format!("spill file: {what}"));
        let contig = u32::try_from(contig).map_err(|_| bad("a contig index past 32 bits"))?;
        let start = i32::try_from(need_i64(input)?).map_err(|_| bad("a start past 32 bits"))?;
        let tie = need_u64(input)?;
        let from =
            u16::try_from(need_u64(input)?).map_err(|_| bad("an input index past 16 bits"))?;
        let line = String::from_utf8(need_bytes(input)?).map_err(|_| bad("a line not UTF-8"))?;
        let side = match need_u64(input)? {
            0 => None,
            _ => Some(Arc::new(crate::bcf::SideRecord::decode(input)?)),
        };
        Ok(Some(Self {
            contig,
            start,
            tie,
            input: from,
            line: line.into_boxed_str(),
            side,
        }))
    }

    fn memory(&self) -> usize {
        ITEM_BYTES + self.line.len() + self.side.as_ref().map_or(0, |s| s.memory())
    }
}

/// The temporary directory of a sort under the first of `tmp` (the system
/// temporary directory when `tmp` is empty). It is made only when the sort
/// spills.
pub fn temp_dir(tmp: &[PathBuf]) -> TempDir {
    TempDir::new(tmp.first().map(PathBuf::as_path), "sort-vcf")
}

/// Records pushed in any order, given back by (contig, start), ties in the
/// order pushed.
pub struct VcfSorter<'d> {
    sorter: Sorter<'d, SortItem>,
}

impl<'d> VcfSorter<'d> {
    /// A sort holding at most `records` records (`MAX_RECORDS_IN_RAM`) and
    /// [`SORT_BYTES`] bytes, spilling BGZF runs compressed on `threads`
    /// threads into `dir` ([`temp_dir`]).
    pub fn new(dir: &'d TempDir, records: usize, threads: usize) -> Self {
        Self::in_dir(DirRef::Borrowed(dir), records, threads)
    }

    /// [`VcfSorter::new`] in a directory given borrowed or shared.
    pub fn in_dir(dir: DirRef<'d>, records: usize, threads: usize) -> Self {
        Self {
            sorter: Sorter::in_dir(dir, "sort-vcf", records)
                .byte_limit(SORT_BYTES)
                .compressed(RUN_LEVEL, threads),
        }
    }

    /// The same sort spilling past `bytes` bytes in place of [`SORT_BYTES`].
    #[must_use]
    pub fn byte_limit(self, bytes: usize) -> Self {
        Self {
            sorter: self.sorter.byte_limit(bytes),
        }
    }

    pub fn push(&mut self, item: SortItem) -> Result<()> {
        self.sorter.push(item)
    }

    /// Records pushed so far: Picard's regime is chosen by this count.
    pub fn count(&self) -> u64 {
        self.sorter.len()
    }

    /// What the sort has done so far.
    pub fn stats(&self) -> SortStats {
        self.sorter.stats()
    }

    /// Every record in order.
    pub fn finish(self) -> Result<SortedItems<'d>> {
        Ok(SortedItems {
            sorted: self.sorter.finish()?,
        })
    }
}

impl VcfSorter<'static> {
    /// [`VcfSorter::new`] in a directory it shares with its owner, so the
    /// sort can live in a chain step that holds both.
    pub fn shared(dir: Arc<TempDir>, records: usize, threads: usize) -> Self {
        Self::in_dir(DirRef::Shared(dir), records, threads)
    }
}

/// The records of a [`VcfSorter`] in order; run files are removed once read.
pub struct SortedItems<'d> {
    sorted: Sorted<'d, SortItem>,
}

impl Iterator for SortedItems<'_> {
    type Item = Result<SortItem>;

    fn next(&mut self) -> Option<Self::Item> {
        self.sorted.next_item().transpose()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn item(contig: u32, start: i32, input: u16, line: &str) -> SortItem {
        SortItem {
            contig,
            start,
            tie: 0,
            input,
            line: line.into(),
            side: None,
        }
    }

    /// A side record holding every field, floats whose bits the line's
    /// three digits cannot give back among them.
    fn full_side() -> crate::bcf::SideRecord {
        use crate::bcf::{GenotypeLayout, RawGenotypes, SideRecord, Value};
        SideRecord {
            info_floats: vec![("AF".into(), vec![0.123_456_79, f32::NAN])],
            format_floats: vec![("BAF".into(), 2, vec![1.999_999_9])],
            gq_uncapped: vec![Some(120), None, Some(-3)],
            ploidy_zero: vec![1],
            qual: Some(0.1f32.to_bits()),
            info: vec![
                (
                    "AF".into(),
                    Value::List(vec![Value::Float(0.1), Value::Null]),
                ),
                ("DB".into(), Value::Flag),
                ("DP".into(), Value::Int(-7)),
                ("S".into(), Value::Str("a;b".into())),
            ],
            info_hash: u64::MAX,
            filter_order: vec!["q10".into(), "LowQD".into()],
            raw_genotypes: Some(RawGenotypes {
                fields: 3,
                bytes: vec![0, 1, 2, 0x80],
                layout: Arc::new(GenotypeLayout {
                    samples: vec!["A".into(), "B".into()],
                    id_lines: vec![("FORMAT".into(), "GT".into())],
                }),
                text_hash: 42,
            }),
            renamed: None,
            checked_info: true,
            genotype_error: None,
        }
    }

    #[test]
    fn a_side_record_comes_back_from_a_spill_bit_for_bit() {
        let mut with_side = item(1, 5, 0, "c1\t5\tx");
        with_side.side = Some(Arc::new(full_side()));
        let mut bytes = Vec::new();
        with_side.encode(&mut bytes);
        item(1, 6, 1, "c1\t6\ty").encode(&mut bytes);
        let mut input = bytes.as_slice();
        let back = SortItem::decode(&mut input)
            .expect("reads")
            .expect("an item");
        assert_eq!(back, with_side);
        let back = back.side.expect("a side record");
        assert_eq!(
            back.info_floats[0].1[0].to_bits(),
            0.123_456_79f32.to_bits()
        );
        assert!(back.info_floats[0].1[1].is_nan());
        let plain = SortItem::decode(&mut input)
            .expect("reads")
            .expect("an item");
        assert_eq!(plain.side, None);
        assert!(SortItem::decode(&mut input).expect("reads").is_none());
    }

    #[test]
    fn side_records_survive_a_sort_that_spills() {
        let dir = scratch("side");
        let temp = TempDir::new(Some(&dir), "test");
        let mut sorter = VcfSorter::new(&temp, 2, 1);
        for start in [9, 3, 7, 1, 5] {
            let mut pushed = item(0, start, 0, &format!("c0\t{start}"));
            let mut side = full_side();
            side.info_hash = start as u64;
            pushed.side = Some(Arc::new(side));
            sorter.push(pushed).expect("pushes");
        }
        assert!(sorter.stats().spilled_bytes > 0, "the sort spilled");
        let hashes: Vec<u64> = sorter
            .finish()
            .expect("sorts")
            .map(|item| item.expect("an item").side.expect("a side").info_hash)
            .collect();
        assert_eq!(hashes, [1, 3, 5, 7, 9]);
        let _ = std::fs::remove_dir_all(dir);
    }

    fn scratch(name: &str) -> PathBuf {
        let dir =
            std::env::temp_dir().join(format!("bammetrics-vcf-sort-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("scratch directory");
        dir
    }

    /// 60 records over 3 contigs and 4 starts from 2 inputs in a seeded
    /// order; each line names its push index.
    fn shuffled() -> Vec<SortItem> {
        let mut state = 0x2545_f491_4f6c_dd1du64;
        (0..60)
            .map(|i| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                let contig = (state % 3) as u32;
                let start = 1 + ((state >> 8) % 4) as i32;
                let input = ((state >> 16) % 2) as u16;
                item(
                    contig,
                    start,
                    input,
                    &format!("c{contig}\t{start}\tpush{i}"),
                )
            })
            .collect()
    }

    fn sorted(
        items: Vec<SortItem>,
        records: usize,
        bytes: Option<usize>,
        name: &str,
    ) -> (Vec<SortItem>, SortStats) {
        let base = scratch(name);
        let dir = temp_dir(std::slice::from_ref(&base));
        let mut sorter = VcfSorter::new(&dir, records, 2);
        if let Some(bytes) = bytes {
            sorter = sorter.byte_limit(bytes);
        }
        for item in items {
            sorter.push(item).expect("push");
        }
        assert_eq!(sorter.count(), 60);
        let stats = sorter.stats();
        let out = sorter
            .finish()
            .expect("finish")
            .collect::<Result<Vec<_>>>()
            .expect("read");
        drop(dir);
        let _ = std::fs::remove_dir_all(&base);
        (out, stats)
    }

    /// The stable sort of `items` by (contig, start).
    fn expected(mut items: Vec<SortItem>) -> Vec<SortItem> {
        items.sort_by_key(|i| (i.contig, i.start));
        items
    }

    #[test]
    fn sorter_is_stable_across_spills() {
        let (out, stats) = sorted(shuffled(), 7, None, "stable");
        assert!(stats.runs >= 8, "{stats:?}");
        assert_eq!(out, expected(shuffled()));
        // Records of one place keep their push order across the runs: the
        // place pushed most often holds pushes from several runs of 7.
        let places: Vec<(u32, i32)> = out.iter().map(|i| (i.contig, i.start)).collect();
        let place = *places
            .iter()
            .max_by_key(|p| places.iter().filter(|q| q == p).count())
            .expect("a place");
        let pushes: Vec<usize> = out
            .iter()
            .filter(|i| (i.contig, i.start) == place)
            .map(|i| i.line.rsplit("push").next().unwrap().parse().unwrap())
            .collect();
        assert!(
            pushes.len() > 1 && pushes.windows(2).all(|w| w[0] < w[1]),
            "{pushes:?}"
        );
        assert!(pushes.last().unwrap() / 7 > pushes[0] / 7, "{pushes:?}");
    }

    #[test]
    fn sorter_in_memory_keeps_every_record() {
        let (out, stats) = sorted(shuffled(), 500_000, None, "memory");
        assert_eq!(stats.runs, 0);
        assert_eq!(out, expected(shuffled()));
    }

    #[test]
    fn sorter_spills_under_byte_limit() {
        // Each item holds 24 bytes plus a line of about 16: 200 bytes hold
        // at most 5 of them.
        let (out, stats) = sorted(shuffled(), 500_000, Some(200), "bytes");
        assert!(stats.peak_bytes <= 200, "{stats:?}");
        assert!(stats.runs >= 11, "{stats:?}");
        assert_eq!(out, expected(shuffled()));
    }

    #[test]
    fn items_round_trip_through_a_run() {
        let mut one = item(u32::MAX, i32::MIN, u16::MAX, "x\ty\u{e9}");
        one.tie = u64::MAX;
        let mut bytes = Vec::new();
        one.encode(&mut bytes);
        let mut input = &bytes[..];
        assert_eq!(
            SortItem::decode(&mut input).expect("decode"),
            Some(one.clone())
        );
        assert_eq!(SortItem::decode(&mut input).expect("end"), None);
        assert_eq!(one.memory(), 24 + "x\ty\u{e9}".len());
    }
}
