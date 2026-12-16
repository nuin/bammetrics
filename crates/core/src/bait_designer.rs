//! `BaitDesigner`, mirroring Picard 3.5.0 `picard.util.BaitDesigner`: baits
//! for hybrid selection laid over the targets of an interval list against
//! the reference, written as interval lists, a parameters file, a FASTA
//! and pool files into `OUTPUT_DIRECTORY`.
//!
//! `doWork` step by step, each kept literal:
//!
//! - The targets are read as `IntervalList.fromFile` reads them and padded
//!   by `PADDING` on both sides, clamped to 1 and the `@SQ` length of the
//!   list's own dictionary. Picard calls `uniqued()` and drops the result,
//!   so the targets stay in file order, unsorted, duplicates kept.
//! - `MERGE_NEARBY_TARGETS` walks the list in file order and joins a target
//!   to the one before it on the same contig when `estimateBaits` of the
//!   two is at least `estimateBaits` of the joined span; the joined target
//!   keeps the first one's name and strand. A target that starts before the
//!   previous one is absorbed. An empty list fails with Java's
//!   `NoSuchElementException`.
//! - The reference is read start to end (`ReferenceSequenceFileWalker` over
//!   a plain `FastaSequenceFile`: no `.fai`, case kept). With a `.dict`
//!   beside it, the reference's dictionary must equal the list's (the
//!   reference named first). A target on an earlier contig than the one
//!   held fails as htsjdk's walker does.
//! - Each target is laid out by `DESIGN_STRATEGY` ([`strategy`]); a bait
//!   with more than `REPEAT_TOLERANCE` bytes other than upper-case `ACGT` is
//!   discarded.
//! - The statistics: unique base counts of the joined targets and the kept
//!   baits, and the intersection summed per target over every distinct
//!   overlapping bait (Picard drops its `uniqued()` result again).
//! - The files, in Picard's order: `DESIGN_NAME.targets.interval_list` (the
//!   targets as read), `.baits.interval_list`, `.design_parameters.txt`,
//!   `.design.fasta`, then `.poolN.design.fasta` and, with
//!   `OUTPUT_AGILENT_FILES`, `.poolN.design.txt` while `POOL_SIZE` is above
//!   0 and a bait was kept.
//!
//! Where this differs from Picard (KNOWN_DIFFERENCES.md):
//!
//! - Every file is written under a temporary name and the set renamed into
//!   place at the end: a failed run leaves no file, and removes the
//!   directory it made. Picard makes the directory before it reads the
//!   targets and leaves it, and the files written before a failure.
//! - No log line is printed (`Starting with N targets.`, `Bait contains
//!   non-synthesizable bases`).
//! - Bait numbers are grouped as en_US groups them (`#1,000`); Picard uses
//!   the JVM's locale.
//!
//! The Python function returns one row of the seven statistics.

mod files;
mod strategy;

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use crate::cleanup::{AtomicFile, MadeDirs};
use crate::compare_metrics::JavaFile;
use crate::error::{Error, Result};
use crate::fasta_reader::FastaReader;
use crate::indexed_fasta;
use crate::interval_ops::ops::OverlapTree;
use crate::interval_ops::{Header, Interval, IntervalList};
use crate::metric::{MetricsOutput, ToolOutput, Value};
use crate::registry::{Invocation, Opt, Tool};

pub use strategy::{Bait, Layout, Strategy};

pub const TOOL: Tool = Tool {
    name: "BaitDesigner",
    summary: "designs baits for hybrid selection over the targets of an interval list against \
              the reference and writes DESIGN_NAME.targets.interval_list, .baits.interval_list, \
              .design_parameters.txt, .design.fasta and the pool files into OUTPUT_DIRECTORY \
              (default DESIGN_NAME). Returns one row: TARGET_TERRITORY, TARGET_COUNT, \
              BAIT_TERRITORY, BAIT_COUNT, BAIT_TARGET_TERRITORY_INTERSECTION, ZERO_BAIT_TARGETS \
              and DESIGN_EFFICIENCY.",
    options: &[
        Opt::path(
            &["TARGETS", "T"],
            "The interval list of the targets, read in file order.",
        )
        .required(),
        Opt::text(
            &["DESIGN_NAME"],
            "The name of the design: the prefix of every file, and the directory without \
             OUTPUT_DIRECTORY.",
        )
        .required(),
        Opt::path(
            &["REFERENCE_SEQUENCE", "R"],
            "The reference FASTA, read start to end (no .fai needed); a .dict beside it must \
             equal the targets' dictionary.",
        )
        .required(),
        Opt::path(
            &["OUTPUT_DIRECTORY", "O"],
            "The directory the files go to, made when missing (default DESIGN_NAME in the \
             current directory).",
        )
        .written(),
        Opt::text(
            &["LEFT_PRIMER"],
            "The primer written before every bait sequence; null writes none (default \
             ATCGCACCAGCGTGT).",
        ),
        Opt::text(
            &["RIGHT_PRIMER"],
            "The primer written after every bait sequence; null writes none (default \
             CACTGCGGCTCCTCA).",
        ),
        Opt::text(
            &["DESIGN_STRATEGY"],
            "CenteredConstrained, FixedOffset or Simple: how baits are laid over a target \
             (default FixedOffset).",
        ),
        Opt::int(&["BAIT_SIZE"], "The length of each bait (default 120)."),
        Opt::int(
            &["MINIMUM_BAITS_PER_TARGET"],
            "The fewest baits per target, FixedOffset and the merge test (default 2).",
        ),
        Opt::int(
            &["BAIT_OFFSET"],
            "The distance between the starts of two baits of one target (default 80).",
        ),
        Opt::int(
            &["PADDING"],
            "Bases added to both sides of each target before the design (default 0).",
        ),
        Opt::int(
            &["REPEAT_TOLERANCE"],
            "A bait with more bases that are not upper-case ACGT is discarded (default 50).",
        ),
        Opt::int(
            &["POOL_SIZE"],
            "Baits per pool file; 0 writes no pool file (default 55000).",
        ),
        Opt::bool(
            &["FILL_POOLS"],
            "Fill the pools with alternating forward and reverse-complement copies of every \
             bait (default true).",
        ),
        Opt::bool(
            &["DESIGN_ON_TARGET_STRAND"],
            "Take a bait's bases from its target's strand, else from + (default false).",
        ),
        Opt::bool(
            &["MERGE_NEARBY_TARGETS"],
            "Join neighbouring targets when one design over both needs no more baits (default \
             true).",
        ),
        Opt::bool(
            &["OUTPUT_AGILENT_FILES"],
            "Write a .design.txt beside each pool FASTA, one line per bait (default true).",
        ),
        Opt::rejected(&["INPUT", "I"]),
        Opt::rejected(&["OUTPUT"]),
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
        crate::registry::STRINGENCY_NO_RECORDS,
    ],
    run: run_tool,
    collector: None,
    status: None,
};

/// The columns of the one row the Python function returns.
pub const COLUMNS: [&str; 7] = [
    "TARGET_TERRITORY",
    "TARGET_COUNT",
    "BAIT_TERRITORY",
    "BAIT_COUNT",
    "BAIT_TARGET_TERRITORY_INTERSECTION",
    "ZERO_BAIT_TARGETS",
    "DESIGN_EFFICIENCY",
];

/// The options as `BaitDesigner` holds them.
#[derive(Clone, Debug)]
pub struct Options {
    pub targets: PathBuf,
    /// `TARGETS` as `File.toString` prints it.
    pub targets_text: String,
    pub design_name: String,
    pub reference: PathBuf,
    /// `OUTPUT_DIRECTORY` as `File.toString` prints it (`DESIGN_NAME`
    /// without one).
    pub directory_text: String,
    pub left_primer: Option<String>,
    pub right_primer: Option<String>,
    pub strategy: Strategy,
    pub layout: Layout,
    pub padding: i32,
    pub pool_size: i32,
    pub fill_pools: bool,
    pub merge: bool,
    pub agilent: bool,
}

/// A Picard `String` option: `null` is no value.
fn nullable(inv: &Invocation, name: &str, default: &str) -> Option<String> {
    match inv.get(name) {
        None => Some(default.to_owned()),
        Some("null") => None,
        Some(text) => Some(text.to_owned()),
    }
}

fn int(inv: &Invocation, name: &str, default: i32) -> Result<i32> {
    match inv.get(name) {
        None => Ok(default),
        Some(text) => crate::java::parse_integer(text, 32)
            .map(|v| v as i32)
            .map_err(|message| Error::Usage(format!("{name}={text}: {message}"))),
    }
}

/// `customCommandLineValidation`: a primer is `^[ACGTacgt]*$`.
fn valid_primer(primer: &str) -> bool {
    primer
        .bytes()
        .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't'))
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let missing = |name: &str| Error::Usage(format!("BaitDesigner: {name} is required"));
        let targets_given = inv.get("TARGETS").ok_or_else(|| missing("TARGETS (T)"))?;
        let design_name = inv
            .get("DESIGN_NAME")
            .ok_or_else(|| missing("DESIGN_NAME"))?
            .to_owned();
        let reference = inv
            .get("REFERENCE_SEQUENCE")
            .ok_or_else(|| missing("REFERENCE_SEQUENCE (R)"))?;
        let strategy = match inv.get("DESIGN_STRATEGY") {
            None => Strategy::FixedOffset,
            Some(text) => Strategy::parse(text)?,
        };
        let left_primer = nullable(inv, "LEFT_PRIMER", "ATCGCACCAGCGTGT");
        let right_primer = nullable(inv, "RIGHT_PRIMER", "CACTGCGGCTCCTCA");
        let layout = Layout {
            bait_size: int(inv, "BAIT_SIZE", 120)?,
            bait_offset: int(inv, "BAIT_OFFSET", 80)?,
            minimum_baits: int(inv, "MINIMUM_BAITS_PER_TARGET", 2)?,
            repeat_tolerance: int(inv, "REPEAT_TOLERANCE", 50)?,
            on_target_strand: inv.flag("DESIGN_ON_TARGET_STRAND", false)?,
        };
        let padding = int(inv, "PADDING", 0)?;
        let pool_size = int(inv, "POOL_SIZE", 55_000)?;
        let fill_pools = inv.flag("FILL_POOLS", true)?;
        let merge = inv.flag("MERGE_NEARBY_TARGETS", true)?;
        let agilent = inv.flag("OUTPUT_AGILENT_FILES", true)?;
        let mut errors = Vec::new();
        if let Some(primer) = left_primer.as_deref().filter(|p| !valid_primer(p)) {
            errors.push(format!(
                "Left primer {primer} is not a valid primer sequence."
            ));
        }
        if let Some(primer) = right_primer.as_deref().filter(|p| !valid_primer(p)) {
            errors.push(format!(
                "Right primer {primer} is not a valid primer sequence."
            ));
        }
        if !errors.is_empty() {
            return Err(Error::Usage(errors.join("\n")));
        }
        if layout.bait_offset < 1 {
            // Picard lays baits at one place forever and runs out of memory.
            return Err(Error::Usage(format!(
                "BAIT_OFFSET must be at least 1, got {}",
                layout.bait_offset
            )));
        }
        let directory_given = match inv.get("OUTPUT_DIRECTORY") {
            None | Some("null") => design_name.clone(),
            Some(text) => text.to_owned(),
        };
        Ok(Self {
            targets: PathBuf::from(targets_given),
            targets_text: JavaFile::new(targets_given).given().to_owned(),
            design_name,
            reference: PathBuf::from(reference),
            directory_text: JavaFile::new(&directory_given).given().to_owned(),
            left_primer,
            right_primer,
            strategy,
            layout,
            padding,
            pool_size,
            fill_pools,
            merge,
            agilent,
        })
    }

    /// `OUTPUT_DIRECTORY`, relative to the current directory as given.
    pub fn directory(&self) -> PathBuf {
        PathBuf::from(&self.directory_text)
    }
}

/// The statistics of `calculateStatistics`, Java `int`s.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Stats {
    pub target_territory: i32,
    pub target_count: i32,
    pub bait_territory: i32,
    pub bait_count: i32,
    pub intersection: i32,
    pub zero_bait_targets: i32,
    pub efficiency: f64,
}

impl Stats {
    fn values(&self) -> Vec<Value> {
        vec![
            Value::Int(i64::from(self.target_territory)),
            Value::Int(i64::from(self.target_count)),
            Value::Int(i64::from(self.bait_territory)),
            Value::Int(i64::from(self.bait_count)),
            Value::Int(i64::from(self.intersection)),
            Value::Int(i64::from(self.zero_bait_targets)),
            Value::Float(self.efficiency),
        ]
    }
}

/// The design: the targets as read, the targets designed against (padded
/// and joined), the kept baits and the statistics.
#[derive(Debug)]
pub struct Design {
    pub original: IntervalList,
    pub targets: IntervalList,
    pub baits: Vec<Bait>,
    pub stats: Stats,
}

/// `estimateBaits`: `max(MINIMUM_BAITS_PER_TARGET, (int) (Math.ceil(length -
/// BAIT_SIZE) / (double) BAIT_OFFSET) + 1)`; the `ceil` acts on an `int`.
pub fn estimate_baits(layout: &Layout, start: i32, end: i32) -> i32 {
    let length = end.wrapping_sub(start).wrapping_add(1);
    let estimate =
        (f64::from(length.wrapping_sub(layout.bait_size)) / f64::from(layout.bait_offset)) as i32;
    layout.minimum_baits.max(estimate.wrapping_add(1))
}

/// The targets padded by `padding` on both sides, clamped to 1 and the
/// `@SQ` length of the list's own dictionary.
pub fn padded(list: &IntervalList, padding: i32) -> IntervalList {
    let mut out = IntervalList::new(list.header.clone());
    out.intervals = list
        .intervals
        .iter()
        .map(|i| Interval {
            contig: i.contig,
            start: i.start.wrapping_sub(padding).max(1),
            end: i
                .end
                .wrapping_add(padding)
                .min(list.header.sequences[i.contig].length),
            negative_strand: i.negative_strand,
            name: i.name.clone(),
        })
        .collect();
    out
}

/// `MERGE_NEARBY_TARGETS` in file order. An empty list is Java's
/// `NoSuchElementException` from `iterator.next()`.
pub fn merged(list: &IntervalList, layout: &Layout) -> Result<IntervalList> {
    let mut iter = list.intervals.iter();
    let Some(first) = iter.next() else {
        return Err(Error::Metric("java.util.NoSuchElementException".to_owned()));
    };
    let mut out = IntervalList::new(list.header.clone());
    let mut previous = first.clone();
    for next in iter {
        let joined = estimate_baits(layout, previous.start, previous.end)
            .wrapping_add(estimate_baits(layout, next.start, next.end));
        if previous.contig == next.contig
            && joined >= estimate_baits(layout, previous.start, next.end)
        {
            previous.end = previous.end.max(next.end);
        } else {
            out.intervals
                .push(std::mem::replace(&mut previous, next.clone()));
        }
    }
    out.intervals.push(previous);
    Ok(out)
}

/// `ReferenceSequenceFileWalker` over a `FastaSequenceFile`: contigs read
/// forward, one held at a time.
struct Walker {
    reader: FastaReader,
    /// The `.dict` lengths, read as the known length of each sequence.
    lengths: Option<Vec<i32>>,
    /// The index of the contig in `bases`.
    held: Option<usize>,
    /// The index of the next sequence the reader gives.
    next: usize,
    bases: Vec<u8>,
}

impl Walker {
    fn get(&mut self, index: usize) -> Result<&[u8]> {
        match self.held {
            Some(held) if held == index => return Ok(&self.bases),
            Some(held) if held > index => {
                return Err(Error::Metric(format!(
                    "htsjdk.samtools.SAMException: Requesting earlier reference sequence: \
                     {index} < {held}"
                )));
            }
            _ => {}
        }
        self.held = None;
        loop {
            let known = match &self.lengths {
                None => None,
                Some(lengths) => match lengths.get(self.next) {
                    Some(&length) => Some(u64::try_from(length).unwrap_or(0)),
                    None => {
                        return Err(Error::Metric(
                            "java.lang.NullPointerException: Cannot invoke \
                             \"htsjdk.samtools.SAMSequenceRecord.getSequenceLength()\" because \
                             the return value of \
                             \"htsjdk.samtools.SAMSequenceDictionary.getSequence(int)\" is null"
                                .to_owned(),
                        ));
                    }
                },
            };
            self.bases.clear();
            let bases = &mut self.bases;
            let read = self
                .reader
                .next_sequence_with(known, |piece| bases.extend_from_slice(piece))?;
            if read.is_none() {
                return Err(Error::Metric(format!(
                    "htsjdk.samtools.SAMException: Reference sequence ({index}) not found in {}",
                    self.reader.source()
                )));
            }
            self.next += 1;
            if self.next > index {
                break;
            }
        }
        self.held = Some(index);
        Ok(&self.bases)
    }
}

/// The reference's dictionary from the `.dict` beside it; `None` without
/// one or with no `@SQ` line.
fn reference_dictionary(reference: &Path) -> Result<Option<Header>> {
    Ok(indexed_fasta::dictionary_path(reference)?
        .map(|dict| indexed_fasta::read_dictionary(&dict))
        .transpose()?
        .filter(|header| !header.sequences.is_empty()))
}

/// `IOUtil.assertFileIsReadable` with htsjdk's exception class.
fn assert_readable(path: &Path) -> Result<()> {
    crate::normalize_fasta::assert_readable(path).map_err(|e| match e {
        Error::Metric(message) => Error::Metric(format!("htsjdk.samtools.SAMException: {message}")),
        other => other,
    })
}

/// Pad, join, walk the reference and lay out the baits of every target.
pub fn design(opts: &Options) -> Result<Design> {
    let original = IntervalList::read(&opts.targets)?;
    let padded = padded(&original, opts.padding);
    let targets = if opts.merge {
        merged(&padded, &opts.layout)?
    } else {
        padded
    };
    let reader = FastaReader::open(&opts.reference, true)?;
    let dictionary = reference_dictionary(&opts.reference)?;
    if let Some(dictionary) = &dictionary {
        crate::extract_sequences::check_dictionary_pair(
            dictionary,
            &targets.header,
            [
                &JavaFile::new(&opts.reference.to_string_lossy()).absolute,
                &JavaFile::new(&opts.targets.to_string_lossy()).absolute,
            ],
        )?;
    }
    let mut walker = Walker {
        reader,
        lengths: dictionary.map(|d| d.sequences.iter().map(|s| s.length).collect()),
        held: None,
        next: 0,
        bases: Vec::new(),
    };
    let mut baits = Vec::new();
    for target in &targets.intervals {
        let contig = walker.get(target.contig)?;
        for bait in strategy::design(opts.strategy, &opts.layout, target, contig)? {
            let length = bait.bases.len() as i32;
            if strategy::masked_count(&bait.bases, 0, length)? <= opts.layout.repeat_tolerance {
                baits.push(bait);
            }
        }
    }
    let stats = statistics(&targets, &baits);
    Ok(Design {
        original,
        targets,
        baits,
        stats,
    })
}

/// `calculateStatistics`.
pub fn statistics(targets: &IntervalList, baits: &[Bait]) -> Stats {
    let mut bait_list = IntervalList::new(targets.header.clone());
    bait_list.intervals = baits.iter().map(|b| b.interval.clone()).collect();
    let target_territory = targets.unique_base_count() as i32;
    let bait_territory = bait_list.unique_base_count() as i32;
    let tree = OverlapTree::new(&bait_list.intervals, targets.header.sequences.len());
    let mut zero = 0i32;
    let mut intersection = 0i64;
    for target in &targets.intervals {
        let mut any = false;
        tree.for_each_overlap(target.contig, target.start, target.end, |at| {
            any = true;
            let bait = &bait_list.intervals[at];
            let start = target.start.max(bait.start);
            let end = target.end.min(bait.end);
            intersection += i64::from(end.wrapping_sub(start).wrapping_add(1));
        });
        if !any {
            zero = zero.wrapping_add(1);
        }
    }
    Stats {
        target_territory,
        target_count: targets.len() as i32,
        bait_territory,
        bait_count: baits.len() as i32,
        intersection: intersection as i32,
        zero_bait_targets: zero,
        efficiency: f64::from(target_territory) / f64::from(bait_territory),
    }
}

/// One file of the set: staged under a temporary name, written through a
/// buffer.
struct Staged {
    file: AtomicFile,
    out: BufWriter<File>,
}

impl Staged {
    fn create(path: &Path, first: bool) -> Result<Self> {
        let file = AtomicFile::new(path);
        let handle = file.create().map_err(|source| {
            if first {
                Error::Metric(format!(
                    "htsjdk.samtools.SAMException: Error opening file for writing: {}",
                    JavaFile::new(&path.to_string_lossy()).uri()
                ))
            } else {
                Error::Output {
                    path: path.to_path_buf(),
                    source,
                }
            }
        })?;
        Ok(Self {
            file,
            out: BufWriter::with_capacity(1 << 16, handle),
        })
    }

    fn write(&mut self, body: impl FnOnce(&mut dyn Write) -> std::io::Result<()>) -> Result<()> {
        let path = self.file.path().to_path_buf();
        body(&mut self.out).map_err(|source| Error::Output { path, source })
    }

    fn finish(mut self) -> Result<AtomicFile> {
        let path = self.file.path().to_path_buf();
        self.out
            .flush()
            .map_err(|source| Error::Output { path, source })?;
        Ok(self.file)
    }
}

/// `new File(dir, child)`: the child appended after a `/` even when it is
/// absolute, so `DESIGN_NAME=/x/name` names `dir/x/name`. `Path::join`
/// would replace `dir` by an absolute child.
pub fn child_path(dir: &Path, child: &str) -> PathBuf {
    let mut path = dir.as_os_str().to_owned();
    path.push("/");
    path.push(child);
    PathBuf::from(path)
}

/// Write the files of `design` into `dir` as one set.
pub fn write_files(opts: &Options, design: &Design, dir: &Path, inputs: &[PathBuf]) -> Result<()> {
    let name = &opts.design_name;
    let path = |suffix: &str| child_path(dir, &format!("{name}{suffix}"));
    let mut done = Vec::new();
    let mut add = |path: PathBuf,
                   first: bool,
                   body: &dyn Fn(&mut dyn Write) -> std::io::Result<()>|
     -> Result<()> {
        crate::interval_ops::check_target(&path, inputs)?;
        let mut staged = Staged::create(&path, first)?;
        staged.write(|out| body(out))?;
        done.push(staged.finish()?);
        Ok(())
    };
    add(path(".targets.interval_list"), true, &|out| {
        design.original.write_to(out)
    })?;
    let mut baits = IntervalList::new(design.targets.header.clone());
    baits.intervals = design.baits.iter().map(|b| b.interval.clone()).collect();
    add(path(".baits.interval_list"), false, &|out| {
        baits.write_to(out)
    })?;
    let parameters = files::parameters(opts, &design.stats);
    add(path(".design_parameters.txt"), false, &|out| {
        out.write_all(parameters.as_bytes())
    })?;
    add(path(".design.fasta"), false, &|out| {
        for bait in &design.baits {
            files::write_fasta_record(out, opts, bait, false)?;
        }
        Ok(())
    })?;
    if opts.pool_size > 0 {
        write_pools(opts, design, &path, inputs, &mut done)?;
    }
    crate::split_sam::commit_all(done)?;
    Ok(())
}

/// `writePoolFiles`: every copy of every bait, a new pool after every
/// `POOL_SIZE` baits written, counted across copies.
fn write_pools(
    opts: &Options,
    design: &Design,
    path: &dyn Fn(&str) -> PathBuf,
    inputs: &[PathBuf],
    done: &mut Vec<AtomicFile>,
) -> Result<()> {
    let copies = files::copies(opts, design.baits.len());
    let prefix = files::agilent_prefix(&opts.design_name);
    let pool_size = u64::try_from(opts.pool_size).unwrap_or(1);
    let mut written = 0u64;
    let mut pool = 0u64;
    let mut open: Option<(Staged, Option<Staged>)> = None;
    for copy in 0..copies {
        let rc = copy % 2 == 1;
        let mut id = 1i32;
        for bait in &design.baits {
            if written.is_multiple_of(pool_size) {
                if let Some((fasta, agilent)) = open.take() {
                    done.push(fasta.finish()?);
                    if let Some(agilent) = agilent {
                        done.push(agilent.finish()?);
                    }
                }
                let stem = format!(".pool{pool}.design.");
                pool += 1;
                let fasta_path = path(&format!("{stem}fasta"));
                crate::interval_ops::check_target(&fasta_path, inputs)?;
                let fasta = Staged::create(&fasta_path, false)?;
                let agilent = if opts.agilent {
                    let txt = path(&format!("{stem}txt"));
                    crate::interval_ops::check_target(&txt, inputs)?;
                    Some(Staged::create(&txt, false)?)
                } else {
                    None
                };
                open = Some((fasta, agilent));
            }
            written += 1;
            let (fasta, agilent) = open.as_mut().expect("a pool is open");
            fasta.write(|out| files::write_fasta_record(out, opts, bait, rc))?;
            if let Some(agilent) = agilent {
                agilent.write(|out| files::write_agilent_line(out, opts, &prefix, id, bait, rc))?;
                id = id.wrapping_add(1);
            }
        }
    }
    if let Some((fasta, agilent)) = open {
        done.push(fasta.finish()?);
        if let Some(agilent) = agilent {
            done.push(agilent.finish()?);
        }
    }
    Ok(())
}

/// The tool: check the inputs, make the directory, design, write the set.
/// A failure removes the directories the run made.
pub fn run(opts: &Options) -> Result<Stats> {
    assert_readable(&opts.targets)?;
    assert_readable(&opts.reference)?;
    let dir = opts.directory();
    let mut made = MadeDirs::default();
    made.create_parent(&dir.join("x"))
        .map_err(|source| Error::Output {
            path: dir.clone(),
            source,
        })?;
    let design = design(opts)?;
    let mut inputs = indexed_fasta::files_read(&opts.reference);
    inputs.push(opts.targets.clone());
    write_files(opts, &design, &dir, &inputs)?;
    made.keep();
    Ok(design.stats)
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let opts = Options::from_invocation(inv)?;
    let stats = run(&opts)?;
    Ok(MetricsOutput::text(&COLUMNS, vec![stats.values()], String::new()).into())
}

#[cfg(test)]
mod tests;
