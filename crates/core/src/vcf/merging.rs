//! htsjdk 5.0.0's `MergingIterator` over the record lines of several VCFs,
//! as `MergeVcfs` reads its inputs.
//!
//! - Each input holds its next record line, read and checked under its own
//!   header as the codec reads it (`PeekableIterator` reads one record
//!   ahead, so a bad line fails when it becomes an input's head).
//! - The inputs with a record sit in a `java.util.PriorityQueue`
//!   ([`crate::java_priority_queue`]) ordered by their heads under
//!   [`Comparator`]: contig and start alone, no tie broken, so heads at one
//!   place come out in the heap's order.
//! - Each step polls the least input, takes its head, fails when that
//!   record comes before the record handed out last (htsjdk's sentence),
//!   then offers the input again with its next record. The check is on
//!   the records handed out, so an input out of order fails when its later
//!   record is handed out, after every record before it was.
//! - A comparison over a contig the comparator lacks fails as Picard's
//!   `NullPointerException`; a single input never compares its first
//!   record.

use std::cmp::Ordering;

use super::VcfLines;
use super::order::Comparator;
use super::site::{Rules, parse_line};
use crate::error::{Error, Result};
use crate::java_priority_queue::PriorityQueue;

/// htsjdk's sentence for a record before the one handed out last.
pub const NOT_SORTED: &str = "The elements of the input Iterators are not sorted according to \
                              the comparator htsjdk.variant.variantcontext.VariantContextComparator";

/// One input's next record: its line and its place, the contig's index
/// `None` when the comparator lacks the contig.
struct Head {
    line: String,
    side: Option<std::sync::Arc<crate::bcf::SideRecord>>,
    contig: String,
    key: (Option<u32>, i32),
}

struct Input {
    lines: VcfLines,
    rules: Rules,
    head: Option<Head>,
}

impl Input {
    /// Read the next record line into `head`; `#` lines are skipped.
    fn advance(&mut self, comparator: &Comparator) -> Result<()> {
        self.head = None;
        let mut line = String::new();
        let mut side = None;
        while self.lines.next_line_with_side(&mut line, &mut side)? {
            let site = parse_line(&line, &self.rules).map_err(|message| {
                Error::Metric(format!("{}: {message}", self.lines.path().display()))
            })?;
            if let Some(site) = site {
                let index = comparator.index(&site.contig).ok();
                self.head = Some(Head {
                    line,
                    side,
                    key: (index, site.start),
                    contig: site.contig,
                });
                return Ok(());
            }
        }
        Ok(())
    }
}

/// One record of a merge ([`MergingLines::next_record`]).
pub struct Merged {
    pub input: usize,
    pub line: String,
    pub side: Option<std::sync::Arc<crate::bcf::SideRecord>>,
}

/// The merge of every input's record lines.
pub struct MergingLines {
    inputs: Vec<Input>,
    comparator: Comparator,
    queue: PriorityQueue<usize>,
    /// The place of the record handed out last.
    last: Option<(Option<u32>, i32, String)>,
}

/// Compare two keys; a missing contig index is held in `failed`.
fn compare(
    comparator: &Comparator,
    a: (Option<u32>, i32, &str),
    b: (Option<u32>, i32, &str),
    failed: &mut Option<String>,
) -> Ordering {
    match (a.0, b.0) {
        (Some(x), Some(y)) => comparator.compare_keys((x, a.1), (y, b.1)),
        (None, _) => {
            failed.get_or_insert_with(|| a.2.to_owned());
            Ordering::Equal
        }
        (_, None) => {
            failed.get_or_insert_with(|| b.2.to_owned());
            Ordering::Equal
        }
    }
}

impl MergingLines {
    /// `new MergingIterator(comparator, iterators)`: each input's first
    /// record read, then the inputs with one offered in input order.
    pub fn new(inputs: Vec<VcfLines>, comparator: Comparator) -> Result<Self> {
        if inputs.is_empty() {
            return Err(Error::Metric(
                "One or more CloseableIterators must be provided.".to_owned(),
            ));
        }
        let mut merging = Self {
            inputs: inputs
                .into_iter()
                .map(|lines| Input {
                    rules: Rules::of(lines.header().site()),
                    lines,
                    head: None,
                })
                .collect(),
            comparator,
            queue: PriorityQueue::new(),
            last: None,
        };
        for at in 0..merging.inputs.len() {
            merging.inputs[at].advance(&merging.comparator)?;
            merging.offer(at)?;
        }
        Ok(merging)
    }

    /// The headers of the inputs, in input order.
    pub fn headers(&self) -> impl Iterator<Item = &super::VcfHeader> {
        self.inputs.iter().map(|input| input.lines.header())
    }

    fn key(&self, input: usize) -> (Option<u32>, i32, &str) {
        let head = self.inputs[input]
            .head
            .as_ref()
            .expect("an offered input has a head");
        (head.key.0, head.key.1, &head.contig)
    }

    fn missing(contig: String) -> Error {
        Error::Metric(format!(
            "a record on {contig}, a contig the ##contig lines of the first input lack \
             (Picard fails with a NullPointerException comparing it)"
        ))
    }

    /// Offer input `at` when it has a record.
    fn offer(&mut self, at: usize) -> Result<()> {
        if self.inputs[at].head.is_none() {
            return Ok(());
        }
        let mut failed = None;
        let mut queue = std::mem::take(&mut self.queue);
        queue.offer(at, &mut |a, b| {
            compare(&self.comparator, self.key(*a), self.key(*b), &mut failed)
        });
        self.queue = queue;
        failed.map_or(Ok(()), |contig| Err(Self::missing(contig)))
    }

    /// The next record line, the input it came from and the line's side
    /// record when that input is a BCF (htsjdk's `MergingIterator` hands
    /// on the decoded record); `None` after the last.
    pub fn next_record(&mut self) -> Result<Option<Merged>> {
        let mut failed = None;
        let mut queue = std::mem::take(&mut self.queue);
        let polled = queue
            .poll(&mut |a, b| compare(&self.comparator, self.key(*a), self.key(*b), &mut failed));
        self.queue = queue;
        if let Some(contig) = failed {
            return Err(Self::missing(contig));
        }
        let Some(at) = polled else {
            return Ok(None);
        };
        let head = self.inputs[at]
            .head
            .take()
            .expect("an offered input has a head");
        if let Some((index, start, contig)) = &self.last {
            let mut failed = None;
            let order = compare(
                &self.comparator,
                (*index, *start, contig),
                (head.key.0, head.key.1, &head.contig),
                &mut failed,
            );
            if let Some(contig) = failed {
                return Err(Self::missing(contig));
            }
            if order == Ordering::Greater {
                return Err(Error::Metric(NOT_SORTED.to_owned()));
            }
        }
        self.inputs[at].advance(&self.comparator)?;
        self.offer(at)?;
        self.last = Some((head.key.0, head.key.1, head.contig));
        Ok(Some(Merged {
            input: at,
            line: head.line,
            side: head.side,
        }))
    }
}

impl Iterator for MergingLines {
    type Item = Result<(usize, String)>;

    fn next(&mut self) -> Option<Self::Item> {
        self.next_record()
            .map(|merged| merged.map(|m| (m.input, m.line)))
            .transpose()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vcf::VcfHeader;

    const HEADER: &str = "##fileformat=VCFv4.2\n##contig=<ID=c1,length=100>\n\
                          ##contig=<ID=c2,length=100>\n\
                          #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";

    fn input(dir: &std::path::Path, name: &str, records: &[&str]) -> VcfLines {
        let path = dir.join(name);
        let mut text = HEADER.to_owned();
        for record in records {
            text.push_str(record);
            text.push('\n');
        }
        std::fs::write(&path, text).expect("written");
        VcfLines::open(&path).expect("opens")
    }

    fn scratch(name: &str) -> std::path::PathBuf {
        let dir = std::env::temp_dir().join(format!(
            "bammetrics-merging-lines-{name}-{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("scratch dir");
        dir
    }

    fn comparator() -> Comparator {
        Comparator::of_header(&VcfHeader::read(&mut HEADER.as_bytes()).expect("a header"))
    }

    fn drain(mut merging: MergingLines) -> Result<Vec<(usize, String)>> {
        let mut out = Vec::new();
        for item in merging.by_ref() {
            out.push(item?);
        }
        Ok(out)
    }

    fn ids(items: &[(usize, String)]) -> Vec<&str> {
        items
            .iter()
            .map(|(_, line)| line.split('\t').nth(2).unwrap_or_default())
            .collect()
    }

    #[test]
    fn merging_lines_interleave_in_heap_order() {
        let dir = scratch("interleave");
        let inputs = vec![
            input(
                &dir,
                "a.vcf",
                &["c1\t5\ta5\tA\tC\t.\t.\t.", "c2\t1\ta21\tA\tC\t.\t.\t."],
            ),
            input(
                &dir,
                "b.vcf",
                &["c1\t5\tb5\tA\tG\t.\t.\t.", "c1\t9\tb9\tA\tG\t.\t.\t."],
            ),
            input(&dir, "c.vcf", &["c1\t5\tc5\tA\tT\t.\t.\t."]),
        ];
        let items = drain(MergingLines::new(inputs, comparator()).expect("opens")).expect("merges");
        // Three heads at c1:5: the heap hands them out as Java's does.
        let mut heap = PriorityQueue::new();
        let mut equal = |_: &usize, _: &usize| Ordering::Equal;
        for at in 0..3 {
            heap.offer(at, &mut equal);
        }
        let first = heap.poll(&mut equal).expect("an input");
        assert_eq!(items[0].0, first);
        assert_eq!(ids(&items).len(), 5);
        assert_eq!(ids(&items)[3..], ["b9", "a21"]);
        let mut at_five: Vec<&str> = ids(&items)[..3].to_vec();
        at_five.sort_unstable();
        assert_eq!(at_five, ["a5", "b5", "c5"]);
    }

    #[test]
    fn merging_lines_unsorted_input_fails() {
        let dir = scratch("unsorted");
        let inputs = vec![input(
            &dir,
            "a.vcf",
            &["c1\t9\ta\tA\tC\t.\t.\t.", "c1\t3\tb\tA\tC\t.\t.\t."],
        )];
        let error = drain(MergingLines::new(inputs, comparator()).expect("opens"))
            .unwrap_err()
            .to_string();
        assert!(error.contains(NOT_SORTED), "{error}");
        // With another input the failure comes when the record is handed
        // out, after the records before it.
        let inputs = vec![
            input(
                &dir,
                "a.vcf",
                &[
                    "c1\t2\ta2\tA\tC\t.\t.\t.",
                    "c1\t8\ta8\tA\tC\t.\t.\t.",
                    "c1\t6\ta6\tA\tC\t.\t.\t.",
                ],
            ),
            input(&dir, "b.vcf", &["c1\t9\tb9\tA\tC\t.\t.\t."]),
        ];
        assert!(drain(MergingLines::new(inputs, comparator()).expect("opens")).is_err());
        let inputs = vec![
            input(
                &dir,
                "a.vcf",
                &[
                    "c1\t2\ta2\tA\tC\t.\t.\t.",
                    "c1\t8\ta8\tA\tC\t.\t.\t.",
                    "c1\t6\ta6\tA\tC\t.\t.\t.",
                ],
            ),
            input(&dir, "b.vcf", &["c1\t7\tb7\tA\tC\t.\t.\t."]),
        ];
        let error = drain(MergingLines::new(inputs, comparator()).expect("opens"))
            .unwrap_err()
            .to_string();
        assert!(error.contains(NOT_SORTED), "{error}");
    }

    #[test]
    fn a_contig_the_comparator_lacks_fails_only_when_compared() {
        let dir = scratch("lacks");
        let one = vec![input(&dir, "a.vcf", &["c9\t2\ta\tA\tC\t.\t.\t."])];
        assert_eq!(
            drain(MergingLines::new(one, comparator()).expect("opens"))
                .expect("one record compares nothing")
                .len(),
            1
        );
        let two = vec![input(
            &dir,
            "a.vcf",
            &["c9\t2\ta\tA\tC\t.\t.\t.", "c1\t2\tb\tA\tC\t.\t.\t."],
        )];
        let error = drain(MergingLines::new(two, comparator()).expect("opens"))
            .unwrap_err()
            .to_string();
        assert!(error.contains("NullPointerException"), "{error}");
        assert!(MergingLines::new(Vec::new(), comparator()).is_err());
    }
}
