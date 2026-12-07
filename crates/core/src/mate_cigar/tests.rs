//! The engine against Picard 3.5.0 `MarkDuplicatesWithMateCigar` on the
//! fixtures of `tests/data/make_mate_cigar_fixtures.py`: the flags below are
//! Picard's output, record for record.

use std::path::{Path, PathBuf};

use noodles::sam;

use super::*;
use crate::bam_raw::RawRecord;
use crate::error::{Error, Result};
use crate::metrics_file::format_double;
use crate::pass;
use crate::spill::TempDir;

fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data")
        .join(name)
}

fn fixture(name: &str) -> PathBuf {
    data("mate_cigar").join(name)
}

fn read(path: &Path) -> (sam::Header, Vec<RawRecord>) {
    pass::with_record_stream(path, None, 1, |header, reader, _| {
        let mut records = Vec::new();
        let mut record = RawRecord::default();
        while record.read_from(reader).map_err(Error::Record)? {
            records.push(record.clone());
        }
        Ok((header.clone(), records))
    })
    .unwrap()
}

fn run_records(
    header: &sam::Header,
    records: Vec<RawRecord>,
    opts: EngineOptions,
    temp: &TempDir,
) -> Result<(Vec<RawRecord>, Counts)> {
    let mut marker = Marker::new(header, opts, temp)?;
    let mut out = Vec::new();
    for record in records {
        marker.push(record, &mut out)?;
    }
    marker.finish(&mut out)?;
    Ok((out, marker.counts()))
}

fn run_with(path: &Path, opts: EngineOptions) -> Result<(Vec<RawRecord>, Counts)> {
    let (header, records) = read(path);
    let temp = TempDir::new(None, "mate-cigar");
    run_records(&header, records, opts, &temp)
}

fn run(path: &Path) -> (Vec<RawRecord>, Counts) {
    run_with(path, EngineOptions::default()).unwrap()
}

fn error(path: &Path, opts: EngineOptions) -> String {
    match run_with(path, opts) {
        Ok(_) => panic!("{} ran", path.display()),
        Err(e) => e.to_string(),
    }
}

fn flags(out: &[RawRecord]) -> Vec<u16> {
    out.iter().map(RawRecord::flags).collect()
}

fn marked(out: &[RawRecord]) -> usize {
    out.iter().filter(|r| r.flags() & 0x400 != 0).count()
}

/// The finished rows as the metrics file prints them, `''` for an empty
/// cell.
fn rows(counts: &Counts) -> Vec<String> {
    counts
        .rows
        .values()
        .map(|row| {
            let mut row = row.clone();
            if let Some(n) = counts
                .library_ids
                .get(&row.library)
                .and_then(|id| counts.optical_by_library.get(id))
            {
                row.read_pair_optical_duplicates = *n as i64;
            }
            let row = row.finish();
            format!(
                "{} {} {} {} {} {} {} {} {} {}",
                row.library,
                row.unpaired_reads_examined,
                row.read_pairs_examined,
                row.secondary_or_supplementary_rds,
                row.unmapped_reads,
                row.unpaired_read_duplicates,
                row.read_pair_duplicates,
                row.read_pair_optical_duplicates,
                format_double(row.percent_duplication),
                row.estimated_library_size
                    .map_or_else(|| "''".to_owned(), |n| n.to_string()),
            )
        })
        .collect()
}

/// The `set_size` histogram rows: key, all, optical, non-optical.
fn histogram(counts: &Counts) -> Vec<String> {
    let sets = &counts.sets;
    let mut keys: Vec<i64> = sets
        .all_sets
        .keys()
        .chain(sets.optical_sets.keys())
        .chain(sets.non_optical_sets.keys())
        .collect();
    keys.sort_unstable();
    keys.dedup();
    let cell = |h: &crate::histogram::Histogram, k| h.get(k).unwrap_or(0.0) as i64;
    keys.into_iter()
        .map(|k| {
            format!(
                "{k}.0 {} {} {}",
                cell(&sets.all_sets, k),
                cell(&sets.optical_sets, k),
                cell(&sets.non_optical_sets, k)
            )
        })
        .collect()
}

const MARKDUP_FLAGS: [u16; 36] = [
    99, 1123, 1123, 1024, 1024, 147, 1171, 1171, 99, 147, 99, 1187, 1123, 1187, 147, 1107, 1171,
    1107, 99, 1123, 147, 1171, 99, 1123, 147, 1171, 99, 147, 0, 1024, 73, 133, 329, 2121, 77, 141,
];

#[test]
fn markdup_flags_and_counts() {
    let (out, counts) = run(&data("markdup.bam"));
    assert_eq!(flags(&out), MARKDUP_FLAGS);
    assert_eq!(marked(&out), 17);
    assert_eq!(counts.duplicates, 17);
    assert_eq!(counts.optical_clusters, 6);
    assert_eq!(counts.no_mate_cigar, 1);
    assert_eq!(
        rows(&counts),
        [
            "lib1 3 6 1 1 2 3 3 0.533333 ''",
            "lib2 2 7 1 2 1 4 3 0.5625 6"
        ]
    );
    assert_eq!(
        histogram(&counts),
        ["1.0 2 0 5", "2.0 2 2 1", "3.0 1 2 0", "4.0 1 0 0"]
    );
}

#[test]
fn first_template_of_equal_score_kept() {
    let (out, _) = run(&data("markdup.bam"));
    let kept: Vec<String> = out
        .iter()
        .filter(|r| r.flags() & 0xD04 == 0)
        .map(|r| {
            format!(
                "{}@{}",
                String::from_utf8_lossy(r.name()),
                r.alignment_start()
            )
        })
        .collect();
    assert_eq!(
        kept,
        [
            "M1:7:FC1:1:1101:1000:2000@1001",
            "M1:7:FC1:1:1101:1000:2000@1251",
            "M1:7:FC1:1:1102:1000:2000@2001",
            "M1:7:FC1:1:1102:1000:2000@2301",
            "M1:7:FC1:1:1101:1000:2000@3001",
            "M1:7:FC1:1:1101:1000:2000@3281",
            "M1:7:FC1:1:1102:1000:2000@4001",
            "M1:7:FC1:1:1102:1000:2000@4321",
            "M1:7:FC1:1:1101:1000:2000@5001",
            "M1:7:FC1:1:1101:1000:2000@5251",
            "M1:7:FC1:1:1102:1000:2000@6001",
            "M1:7:FC1:1:1102:1000:2000@6401",
            "single0@7001",
            "mateless@8001",
        ]
    );
}

#[test]
fn no_mate_cigar_skipped() {
    let (out, counts) = run(&fixture("nomc.bam"));
    assert_eq!(
        flags(&out),
        [
            99, 99, 99, 0, 1024, 147, 147, 147, 99, 147, 99, 163, 99, 163, 147, 83, 147, 83, 99,
            99, 147, 147, 99, 99, 147, 147, 99, 147, 0, 1024, 73, 133, 329, 2121, 77, 141
        ]
    );
    assert_eq!(counts.no_mate_cigar, 27);
    assert_eq!(marked(&out), 2);
    assert_eq!(
        rows(&counts),
        [
            "lib1 3 6 1 1 1 0 0 0.066667 ''",
            "lib2 2 7 1 2 1 0 0 0.0625 ''"
        ]
    );
    assert!(histogram(&counts).is_empty());
}

#[test]
fn no_mate_cigar_refused_when_skip_false() {
    let opts = EngineOptions {
        skip_pairs_with_no_mate_cigar: false,
        ..EngineOptions::default()
    };
    assert_eq!(
        error(&data("markdup.bam"), opts),
        "Read mateless was mapped and had a mapped mate, but no mate cigar (\"MC\") tag."
    );
}

#[test]
fn secondary_without_mc_fails_too() {
    let (out, counts) = run(&fixture("secondary_no_mc.sam"));
    assert_eq!(marked(&out), 0);
    assert_eq!(counts.no_mate_cigar, 1);
    let opts = EngineOptions {
        skip_pairs_with_no_mate_cigar: false,
        ..EngineOptions::default()
    };
    assert_eq!(
        error(&fixture("secondary_no_mc.sam"), opts),
        "Read p:1:1:1101:1:1 was mapped and had a mapped mate, but no mate cigar (\"MC\") tag."
    );
}

#[test]
fn cross_contig_pair_decided_per_end() {
    let (out, counts) = run(&fixture("cross.sam"));
    assert_eq!(flags(&out), [99, 1123, 99, 99, 147, 147, 1171, 147]);
    assert_eq!(
        rows(&counts),
        ["lib1 0 4 0 0 0 1 0 0.25 6", "lib2 0 0 0 0 0 0 0 0 ''"]
    );
    assert_eq!(histogram(&counts), ["1.0 3 0 3"]);
}

#[test]
fn stale_library_key() {
    let (out, counts) = run(&fixture("stale.sam"));
    assert_eq!(flags(&out), [99, 147, 99, 0, 0, 147]);
    assert_eq!(counts.duplicates, 0);
}

#[test]
fn stale2_marks_lib2_fragment() {
    let (out, counts) = run(&fixture("stale2.sam"));
    assert_eq!(flags(&out), [0, 99, 147, 99, 0, 1024, 147]);
    assert_eq!(
        rows(&counts),
        ["lib1 2 1 0 0 0 0 0 0 ''", "lib2 1 1 0 0 1 0 0 0.333333 ''"]
    );
    assert_eq!(histogram(&counts), ["1.0 2 0 2"]);
}

/// The error of a run over `path`, with the first record's SEQ and QUAL
/// written as `*` when `seq_star`.
fn window_error(path: &Path, seq_star: bool) -> String {
    let dir = TempDir::new(None, "mate-cigar");
    let copy = dir.file("win").unwrap();
    let text = std::fs::read_to_string(path).unwrap();
    let mut first = true;
    let lines: Vec<String> = text
        .lines()
        .map(|line| {
            if line.starts_with('@') || !first || !seq_star {
                return line.to_owned();
            }
            first = false;
            let mut fields: Vec<&str> = line.split('\t').collect();
            fields[9] = "*";
            fields[10] = "*";
            fields.join("\t")
        })
        .collect();
    std::fs::write(&copy, lines.join("\n") + "\n").unwrap();
    error(&copy, EngineOptions::default())
}

#[test]
fn window_from_first_read() {
    let message = window_error(&fixture("win150.sam"), false);
    assert!(message.contains("(was 300)."), "{message}");
    let message = window_error(&fixture("win150.sam"), true);
    assert!(message.contains("(was 100)."), "{message}");
}

#[test]
fn clip_wider_than_window_fails() {
    let message = error(&fixture("clip.sam"), EngineOptions::default());
    assert!(
        message.starts_with(
            "Found a samRecordWithOrdinal with sufficiently large clipping that we may have\n \
             missed including it in an early duplicate marking iteration.  Please increase the \
             minimum distance to at least 247bp\nto ensure it is considered (was 100).\n\
             Record was: w1\t16\tchr1\t1000\t60\t50M200S\t"
        ),
        "{message}"
    );
}

#[test]
fn skipped_reference_fails() {
    let message = error(&fixture("skip_n.sam"), EngineOptions::default());
    assert!(
        message.starts_with(
            "Found a samRecordWithOrdinal with sufficiently large code length that we may have\n \
             missed including it in an early duplicate marking iteration.  Alignment contains \
             skipped reference bases (N's). If this is an\n RNAseq aligned bam, please use \
             MarkDuplicates instead, as this tool does not work well with spliced reads.\n \
             Minimum distance set to 100 but 247 would be required.\nRecord was: w1\t16\t"
        ),
        "{message}"
    );
}

#[test]
fn window_check_before_order_check() {
    let message = error(&fixture("unsorted_recs.sam"), EngineOptions::default());
    assert!(message.contains("at least 399bp"), "{message}");
    assert_eq!(
        error(&fixture("order.sam"), EngineOptions::default()),
        "Records were not found coordinate sort order"
    );
}

#[test]
fn contig_back_fails() {
    let (header, records) = read(&fixture("cross.sam"));
    let mut records: Vec<RawRecord> = records;
    // chr2 first, then chr1.
    records.rotate_left(5);
    let temp = TempDir::new(None, "mate-cigar");
    let message = run_records(&header, records, EngineOptions::default(), &temp)
        .err()
        .unwrap()
        .to_string();
    assert_eq!(message, "Records out of order: 0 < 1");
}

#[test]
fn unmapped_tail_drains_then_streams() {
    let (out, counts) = run(&fixture("tail.sam"));
    assert_eq!(flags(&out), [99, 1123, 147, 1171, 0, 77, 141, 4]);
    assert_eq!(
        rows(&counts),
        ["lib1 0 2 0 2 0 1 0 0.5 1", "lib2 1 0 0 1 0 0 0 0 ''"]
    );
}

#[test]
fn held_record_at_tail_fails() {
    let (header, records) = read(&data("markdup.bam"));
    let mut doubled: Vec<RawRecord> = Vec::new();
    // Each mapped record twice in place, the unmapped tail once at the end.
    for record in &records {
        if record.reference_id() != -1 {
            doubled.push(record.clone());
            doubled.push(record.clone());
        }
    }
    doubled.extend(records.iter().filter(|r| r.reference_id() == -1).cloned());
    let temp = TempDir::new(None, "mate-cigar");
    let message = run_records(&header, doubled, EngineOptions::default(), &temp)
        .err()
        .unwrap()
        .to_string();
    assert_eq!(
        message,
        "Encountered unmapped reads at the end of the file, but the alignment start buffer was \
         not empty."
    );
}

#[test]
fn unresolved_head_fails() {
    assert_eq!(
        error(&fixture("unresolved.sam"), EngineOptions::default()),
        "Read d:1:1:1101:1:1 was never resolved as a duplicate or not: its other end never \
         reached the mark queue"
    );
}

/// A mapped end on chr1 from the fields given.
fn end(name: &str, coord: i32, orientation: i8, coord2: i32, score: i16, first: bool) -> EndMc {
    let paired = orientation >= 2;
    EndMc {
        library_id: 1,
        ref1: 0,
        coord1: coord,
        orientation,
        ref2: if paired { 0 } else { -1 },
        coord2: if paired { coord2 } else { -1 },
        paired,
        has_unmapped: false,
        first_of_pair: first,
        score,
        canonical: format!("rg1:{name}").into_bytes(),
        name: name.as_bytes().to_vec(),
        orientation_optical: if paired { orientation } else { -1 },
        tile: -1,
        x: -1,
        y: -1,
        read_group: -1,
        ordinal: 0,
        has_skip: false,
        locations: None,
    }
}

/// `add` on one queue, the results in a list.
fn add_all(ends: Vec<EndMc>) -> (MarkQueue, Vec<(u64, bool)>, Counts) {
    let mut queue = MarkQueue::new();
    let mut results = Vec::new();
    let mut counts = Counts::default();
    counts.library_id("lib1");
    for (i, mut e) in ends.into_iter().enumerate() {
        e.ordinal = i as u64;
        queue
            .add(
                e,
                &mut |o, d| {
                    results.push((o, d));
                    Ok(())
                },
                &mut counts,
            )
            .unwrap();
    }
    (queue, results, counts)
}

#[test]
fn same_key_mates_mark_nothing() {
    // Both ends of one pair at one key: the second waits as the other end.
    let (mut queue, results, counts) = add_all(vec![
        end("a", 100, 2, 100, 100, true),
        end("a", 100, 2, 100, 100, false),
    ]);
    assert!(results.is_empty());
    assert_eq!(counts.duplicates, 0);
    let mut polled = Vec::new();
    let mut counts = counts;
    let head = queue
        .poll(
            &mut |o, d| {
                polled.push((o, d));
                Ok(())
            },
            &mut counts,
        )
        .unwrap()
        .unwrap();
    assert_eq!(head.ordinal, 0);
    assert_eq!(polled, [(1, false), (0, false)]);
    assert!(queue.is_empty());
}

#[test]
fn better_end_marks_current_and_its_mate() {
    // Pair a sits at one key with both ends; b, scoring higher, takes the
    // key: a's two ends are duplicates.
    let (queue, results, counts) = add_all(vec![
        end("a", 100, 2, 100, 100, true),
        end("a", 100, 2, 100, 100, false),
        end("b", 100, 2, 100, 120, true),
    ]);
    assert_eq!(results, [(1, true), (0, true)]);
    assert_eq!(counts.duplicates, 2);
    assert_eq!(counts.rows["lib1"].read_pair_duplicates, 2);
    assert_eq!(queue.peek().unwrap().ordinal, 2);
}

#[test]
fn compare_ends_never_equal() {
    let mut random = crate::java_random::JavaRandom::new(24);
    let mut draw = |n: i32| random.next_int_bound(n);
    for _ in 0..10_000 {
        let mut ends = Vec::new();
        for _ in 0..2 {
            let orientation = draw(6) as i8;
            let mut e = end(
                &format!("n{}", draw(3)),
                100 + draw(2),
                orientation,
                300 + draw(2),
                draw(3) as i16,
                draw(2) == 0,
            );
            e.has_unmapped = e.paired && draw(4) == 0;
            e.library_id = 1 + draw(2) as i16;
            ends.push(e);
        }
        let (a, b) = (&ends[0], &ends[1]);
        let same_template =
            a.name == b.name && (!a.paired || !b.paired || a.first_of_pair == b.first_of_pair);
        let forward = compare_ends(a, b);
        let backward = compare_ends(b, a);
        if same_template
            && a.key() == b.key()
            && a.paired == b.paired
            && a.has_unmapped == b.has_unmapped
            && a.score == b.score
        {
            continue;
        }
        assert_ne!(forward, std::cmp::Ordering::Equal, "{a:?} {b:?}");
        assert_eq!(forward, backward.reverse(), "{a:?} {b:?}");
    }
}

#[test]
fn qc_fail_score_loses() {
    let (out, counts) = run(&fixture("qc_fail.sam"));
    assert_eq!(flags(&out), [99, 611, 147, 659, 0, 1536]);
    assert_eq!(
        rows(&counts),
        ["lib1 2 2 0 0 1 0 0 0.166667 ''", "lib2 0 0 0 0 0 0 0 0 ''"]
    );
}

#[test]
fn random_scores_by_name() {
    let (header, records) = read(&data("markdup.bam"));
    let groups = crate::mark_duplicates::build::ReadGroups::new(&header);
    let mut tags = crate::mark_duplicates::build::TagCache::default();
    for record in records.iter().filter(|r| r.flags() & 0x4 == 0) {
        tags.load(record).unwrap();
        let e = EndMc::of(
            record,
            &tags,
            0,
            1,
            &groups,
            &crate::optical::ReadNameParser::Default,
            crate::mark_duplicates::Scoring::Random,
        );
        let Ok(e) = e else { continue };
        let hash = crate::java_random::Murmur3::new(1).hash_bytes(record.name());
        let mut score = ((hash & 0x3FFF) as i16).wrapping_add(8192);
        if record.flags() & 0x200 != 0 {
            score = score.wrapping_add(i16::MIN / 2);
        }
        assert_eq!(e.score, score);
    }
    let opts = EngineOptions {
        scoring: crate::mark_duplicates::Scoring::Random,
        ..EngineOptions::default()
    };
    let (out, _) = run_with(&data("markdup.bam"), opts).unwrap();
    assert_eq!(out.len(), 36);
}

/// `optical_mix.sam` with the name regex that parses its six-field names.
fn optical_mix(
    parser: crate::optical::ReadNameParser,
    max_set_size: i64,
) -> (Vec<RawRecord>, Counts) {
    let opts = EngineOptions {
        read_name: parser,
        max_optical_set_size: max_set_size,
        ..EngineOptions::default()
    };
    run_with(&fixture("optical_mix.sam"), opts).unwrap()
}

fn six_fields() -> crate::optical::ReadNameParser {
    crate::optical::ReadNameParser::new(Some("[^:]+:[^:]+:[^:]+:([0-9]+):([0-9]+):([0-9]+)"))
        .unwrap()
}

#[test]
fn optical_mix_splits_fr_rf() {
    // Picard with the regex: FR and RF halves of two each, 1 optical in
    // each; without the split the four would give 3.
    let (out, counts) = optical_mix(six_fields(), 300_000);
    assert_eq!(flags(&out), [99, 1123, 1187, 1187, 147, 1171, 1107, 1107]);
    assert_eq!(
        rows(&counts),
        ["lib1 0 4 0 0 0 3 2 0.75 1", "lib2 0 0 0 0 0 0 0 0 ''"]
    );
    assert_eq!(histogram(&counts), ["2.0 0 0 1", "3.0 0 1 0", "4.0 1 0 0"]);
    // The default parser reads no location from six fields: one place.
    let (_, counts) = optical_mix(crate::optical::ReadNameParser::Default, 300_000);
    assert_eq!(histogram(&counts), ["1.0 1 0 1"]);
}

#[test]
fn optical_off_with_regex_none() {
    let (out, counts) = optical_mix(crate::optical::ReadNameParser::None, 300_000);
    assert_eq!(marked(&out), 6);
    assert_eq!(counts.optical_clusters, 0);
    assert_eq!(histogram(&counts), ["1.0 1 0 1"]);
}

#[test]
fn optical_off_with_max_set_size_minus_1() {
    let (out, counts) = optical_mix(six_fields(), -1);
    assert_eq!(marked(&out), 6);
    assert_eq!(counts.optical_clusters, 0);
    assert_eq!(histogram(&counts), ["4.0 1 0 1"]);
}

#[test]
fn remove_duplicates_keeps_tail() {
    let opts = EngineOptions {
        remove_duplicates: true,
        ..EngineOptions::default()
    };
    let (out, counts) = run_with(&fixture("tail.sam"), opts).unwrap();
    assert_eq!(flags(&out), [99, 147, 0, 77, 141, 4]);
    assert_eq!(counts.duplicates, 2);
    let opts = EngineOptions {
        remove_duplicates: true,
        ..EngineOptions::default()
    };
    let (out, _) = run_with(&data("markdup.bam"), opts).unwrap();
    assert_eq!(out.len(), 36 - 17);
}

#[test]
fn sum_of_base_qualities_refused() {
    let opts = EngineOptions {
        scoring: crate::mark_duplicates::Scoring::SumOfBaseQualities,
        ..EngineOptions::default()
    };
    assert_eq!(
        error(&fixture("tail.sam"), opts),
        "SUM_OF_BASE_QUALITIES not supported as this may cause inconsistencies across ends in a \
         pair.  Please use a different scoring strategy."
    );
}

#[test]
fn negative_block_size_refused() {
    let opts = EngineOptions {
        block_size: -1,
        ..EngineOptions::default()
    };
    assert_eq!(
        error(&fixture("tail.sam"), opts),
        "maxRecordsInRamQueue must be >= 0"
    );
}

#[test]
fn malformed_mc_sentence() {
    assert_eq!(
        error(&fixture("bad_mc.sam"), EngineOptions::default()),
        "Read m:1:1:1101:1:1 has a mate cigar (\"MC\") tag that is not a CIGAR: 10Q"
    );
}

#[test]
fn integer_mc_sentence() {
    assert_eq!(
        error(&fixture("int_mc.sam"), EngineOptions::default()),
        "Read n:1:1:1101:1:1 has a mate cigar (\"MC\") tag that is not a string"
    );
}

#[test]
fn output_independent_of_buffer_sizes() {
    for path in [
        data("markdup.bam"),
        fixture("cross.sam"),
        fixture("tail.sam"),
    ] {
        let (expected, _) = run(&path);
        for (block_size, records) in [(100_000, 500_000), (1, 1), (2, 2), (0, 3)] {
            let opts = EngineOptions {
                block_size,
                ram: BufferLimits {
                    records,
                    bytes: None,
                },
                ..EngineOptions::default()
            };
            let (out, _) = run_with(&path, opts).unwrap();
            assert_eq!(out, expected, "{} {block_size} {records}", path.display());
        }
        let opts = EngineOptions {
            ram: BufferLimits {
                records: usize::MAX,
                bytes: Some(1),
            },
            ..EngineOptions::default()
        };
        let (out, _) = run_with(&path, opts).unwrap();
        assert_eq!(out, expected, "{} one byte", path.display());
    }
}

#[test]
fn spill_files_removed() {
    let (header, records) = read(&data("markdup.bam"));
    let temp = TempDir::new(None, "mate-cigar");
    let opts = EngineOptions {
        block_size: 2,
        ram: BufferLimits {
            records: 2,
            bytes: None,
        },
        ..EngineOptions::default()
    };
    let mut marker = Marker::new(&header, opts, &temp).unwrap();
    let mut out = Vec::new();
    let mut most = 0;
    for record in records {
        marker.push(record, &mut out).unwrap();
        let held = std::fs::read_dir(temp.path().unwrap_or(Path::new("/nonexistent")))
            .map_or(0, |dir| dir.count());
        most = most.max(held);
    }
    marker.finish(&mut out).unwrap();
    assert!(most > 0, "nothing spilled");
    let left = std::fs::read_dir(temp.path().unwrap()).unwrap().count();
    assert_eq!(left, 0);
    assert_eq!(flags(&out), MARKDUP_FLAGS);
}

/// A location set of 100,000 ends at one key, each at its own place, built
/// and then emptied by `replace`, stays linear: Picard holds two `HashSet`s,
/// and a scan per call made this quadratic (277 s in a debug build, 0.36 s
/// with the hash sets).
#[test]
fn location_set_of_many_places_is_linear() {
    const N: i32 = 100_000;
    let placed = |i: i32, ordinal: u64| {
        let mut e = end("r", 100, 0, -1, 10, true);
        e.tile = 1101;
        e.x = i % 1000;
        e.y = i / 1000;
        e.ordinal = ordinal;
        e
    };
    let started = std::time::Instant::now();
    let mut set = LocationSet::default();
    let ends: Vec<EndMc> = (0..N).map(|i| placed(i, i as u64)).collect();
    for e in &ends {
        set.add(Member::of(e));
    }
    assert_eq!(set.read_ends().len(), N as usize);
    for (i, e) in ends.iter().enumerate() {
        let other = placed(N + i as i32, (N as usize + i) as u64);
        set.replace(e, &other).unwrap();
    }
    let kept = set.read_ends();
    assert_eq!(kept.len(), N as usize);
    assert_eq!((kept[0].x, kept[0].y), (0, N / 1000));
    assert_eq!(
        (kept[N as usize - 1].x, kept[N as usize - 1].y),
        (999, 2 * N / 1000 - 1)
    );
    let took = started.elapsed();
    assert!(took.as_secs_f64() < 4.0, "{N} members took {took:?}");
}
