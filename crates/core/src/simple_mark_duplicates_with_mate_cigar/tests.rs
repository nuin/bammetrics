use std::borrow::Cow;
use std::path::{Path, PathBuf};

use super::*;
use crate::pass;

fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data")
        .join(name)
}

fn invocation(args: &[String]) -> Result<Invocation> {
    TOOL.parse(args)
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
    .expect("read")
}

/// What one run wrote: the header and records of `OUTPUT`, and the metrics
/// file as text.
struct Written {
    header: sam::Header,
    records: Vec<RawRecord>,
    metrics: String,
}

impl Written {
    fn flags(&self, name: &str) -> Vec<u16> {
        self.records
            .iter()
            .filter(|r| r.name() == name.as_bytes())
            .map(RawRecord::flags)
            .collect()
    }

    fn marked(&self) -> usize {
        self.records
            .iter()
            .filter(|r| r.flags() & DUPLICATE != 0)
            .count()
    }

    /// The metrics rows (`LIBRARY` first), tab-separated.
    fn rows(&self) -> Vec<&str> {
        self.metrics
            .lines()
            .skip_while(|l| !l.starts_with("LIBRARY"))
            .skip(1)
            .take_while(|l| !l.is_empty())
            .collect()
    }

    /// The histogram rows after its column line.
    fn histogram(&self) -> Vec<&str> {
        self.metrics
            .lines()
            .skip_while(|l| !l.starts_with("## HISTOGRAM"))
            .skip(2)
            .take_while(|l| !l.is_empty())
            .collect()
    }
}

/// Run the tool on `inputs` into a scratch directory.
fn run_on(name: &str, inputs: &[PathBuf], extra: &[&str]) -> Result<Written> {
    run_through(name, inputs, extra, run)
}

/// `run_on` with another entry point (a run with a set hook).
fn run_through(
    name: &str,
    inputs: &[PathBuf],
    extra: &[&str],
    go: impl FnOnce(&Options, &Invocation) -> Result<MetricsOutput>,
) -> Result<Written> {
    let dir = std::env::temp_dir().join(format!("bammetrics-smdwmc-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("dir");
    let mut args: Vec<String> = inputs
        .iter()
        .map(|p| format!("I={}", p.display()))
        .collect();
    args.push(format!("O={}", dir.join("out.bam").display()));
    args.push(format!("M={}", dir.join("out.txt").display()));
    args.extend(extra.iter().map(|a| (*a).to_owned()));
    let result = (|| {
        let inv = invocation(&args)?;
        let opts = Options::from_invocation(&inv)?;
        let output = go(&opts, &inv)?;
        let mut text = Vec::new();
        output.write(Vec::new(), &mut text).expect("metrics");
        let (header, records) = read(&dir.join("out.bam"));
        Ok(Written {
            header,
            records,
            metrics: String::from_utf8(text).expect("utf-8"),
        })
    })();
    let left = std::fs::read_dir(&dir).map_or(0, |d| d.count());
    let _ = std::fs::remove_dir_all(&dir);
    if result.is_err() {
        assert_eq!(left, 0, "a failed run leaves no file");
    }
    result
}

fn markdup(name: &str, extra: &[&str]) -> Result<Written> {
    run_on(name, &[data("markdup.bam")], extra)
}

fn split(name: &str, extra: &[&str]) -> Written {
    run_on(name, &[data("mate_cigar/split.sam")], extra).expect("run")
}

/// A member with `name`, `flags` and `score` at one position.
fn member(name: &str, flags: u16, score: i16) -> Member {
    let record = crate::bam_raw::build(name, flags, 0, 99, &[(4, 0)], &[30; 4], b"");
    let key = DuplicateKey {
        library: 1,
        reference_id: 0,
        read_coordinate: 100,
        flags,
        mate_reference_id: -1,
        mate_coordinate: -1,
        score,
        unscored: false,
        read_group: None,
        name: Cow::Owned(name.as_bytes().to_vec()),
    };
    Member { record, key }
}

#[test]
fn flag_set_clears_first_only() {
    // `b` scores higher, so it sorts first and loses its input flag; `a`
    // and `c` are flagged; the unmapped `u` and the secondary `s` keep
    // their input flags.
    let mut set = vec![
        member("a", 0, 5),
        member("b", DUPLICATE, 9),
        member("u", UNMAPPED, 0),
        member("s", 0x100, 1),
        member("c", 0, 2),
    ];
    flag_set(&mut set).expect("flag");
    let flags: Vec<(String, u16)> = set
        .iter()
        .map(|m| (m.sam_text(), m.record.flags()))
        .collect();
    assert_eq!(
        flags,
        [
            ("b".to_owned(), 0),
            ("a".to_owned(), DUPLICATE),
            ("c".to_owned(), DUPLICATE),
            ("s".to_owned(), 0x100),
            ("u".to_owned(), UNMAPPED),
        ]
    );
    let mut alone = vec![member("x", UNMAPPED | DUPLICATE, 0)];
    flag_set(&mut alone).expect("flag");
    assert_eq!(alone[0].record.flags(), UNMAPPED);
}

#[test]
fn split_representatives_per_end() {
    let out = split("split", &[]);
    assert_eq!(out.flags("A"), [99, 1171]);
    assert_eq!(out.flags("B"), [1123, 147]);
    assert_eq!(out.flags("E"), [1280]);
    assert_eq!(out.flags("C"), [73, 1157]);
    assert_eq!(out.flags("D"), [1024]);
    // `Marking 4 records as duplicates.`: B r1, A r2, C's unmapped end and
    // D; the secondary E is flagged but not counted.
    assert_eq!(out.marked(), 5);
    // Pair ends A, A, B, B: 4 / 2; pair duplicates B r1, A r2 and C's
    // unmapped end, whose mate is mapped: 3 / 2.
    assert_eq!(
        out.rows(),
        [
            "lib1\t2\t2\t1\t1\t1\t1\t0\t0.5\t1",
            "lib2\t0\t0\t0\t0\t0\t0\t0\t0\t"
        ]
    );
}

#[test]
fn random_ends_agree() {
    let out = split("random", &["DS=RANDOM"]);
    let a = out.flags("A");
    let b = out.flags("B");
    assert!(a.iter().all(|f| f & DUPLICATE == 0), "{a:?}");
    assert!(b.iter().all(|f| f & DUPLICATE != 0), "{b:?}");
}

#[test]
fn markdup_rows_and_sets() {
    let out = markdup("rows", &[]).expect("run");
    assert_eq!(
        out.rows(),
        [
            "lib1\t3\t6\t1\t1\t2\t3\t3\t0.533333\t",
            "lib2\t2\t7\t1\t2\t1\t4\t3\t0.5625\t6",
        ]
    );
    assert_eq!(
        out.histogram(),
        [
            "1.0\t0\t0\t3",
            "2.0\t2\t2\t1",
            "3.0\t1\t2\t0",
            "4.0\t1\t0\t0"
        ]
    );
    assert_eq!(out.records.len(), 36);
    assert_eq!(out.marked(), 17);
}

/// The flags MarkDuplicates gives markdup.bam, record by record.
#[test]
fn flags_equal_mark_duplicates() {
    let ours = markdup("flags", &[]).expect("run");
    let dir = std::env::temp_dir().join(format!("bammetrics-smdwmc-md-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("dir");
    let args = [
        format!("I={}", data("markdup.bam").display()),
        format!("O={}", dir.join("md.bam").display()),
        format!("M={}", dir.join("md.txt").display()),
    ];
    let tool = &crate::mark_duplicates::TOOL;
    let inv = tool.parse(&args).expect("arguments");
    (tool.run)(&inv).expect("MarkDuplicates");
    let (_, theirs) = read(&dir.join("md.bam"));
    let _ = std::fs::remove_dir_all(&dir);
    let flags = |records: &[RawRecord]| {
        records
            .iter()
            .map(|r| (r.name().to_vec(), r.flags()))
            .collect::<Vec<_>>()
    };
    assert_eq!(flags(&ours.records), flags(&theirs));
}

#[test]
fn no_pg_line_and_pg_tags_removed() {
    let out = markdup("pg", &[]).expect("run");
    let programs: Vec<Vec<u8>> = out
        .header
        .programs()
        .as_ref()
        .keys()
        .map(|k| k.to_vec())
        .collect();
    assert_eq!(programs, [b"bwa".to_vec()]);
    assert!(
        out.records
            .iter()
            .all(|r| r.tag(*b"PG").expect("tags").is_none())
    );
    // `DT` passes through.
    let dt = out
        .records
        .iter()
        .filter(|r| r.tag(*b"DT").expect("tags").is_some())
        .count();
    assert_eq!(dt, 2);
}

#[test]
fn pg_null_keeps_tags() {
    let out = markdup("pg-null", &["PROGRAM_RECORD_ID=null"]).expect("run");
    let kept = out
        .records
        .iter()
        .filter(|r| r.tag(*b"PG").expect("tags").is_some())
        .count();
    assert_eq!(kept, 30);
    assert_eq!(out.header.programs().as_ref().len(), 1);
}

#[test]
fn remove_duplicates_writes_19_of_36() {
    let out = markdup("remove", &["REMOVE_DUPLICATES=true"]).expect("run");
    assert_eq!(out.records.len(), 19);
    assert_eq!(out.marked(), 0);
}

#[test]
fn two_inputs_go_none() {
    let out = run_on(
        "two",
        &[data("markdup.bam"), data("oxog.bam")],
        &["VALIDATION_STRINGENCY=SILENT"],
    )
    .expect("run");
    let text = crate::bam_raw::header_text(&out.header).expect("text");
    assert!(
        text.starts_with("@HD\tVN:1.6\tGO:none\tSO:coordinate\n"),
        "{text}"
    );
    assert_eq!(out.records.len(), 36 + 120);
}

#[test]
fn regex_null_two_libraries_no_histogram() {
    let out = markdup("regex-null", &["READ_NAME_REGEX=null"]).expect("run");
    assert!(!out.metrics.contains("## HISTOGRAM"), "{}", out.metrics);
    assert_eq!(out.rows().len(), 2);
    assert!(
        out.rows()
            .iter()
            .all(|row| row.split('\t').nth(7) == Some("0"))
    );
}

#[test]
fn tmrl_on_markdup_fails() {
    let error = markdup("tmrl", &["DS=TOTAL_MAPPED_REFERENCE_LENGTH"])
        .err()
        .expect("fails");
    assert_eq!(
        error.to_string(),
        "Read mateless has a mapped mate but no mate cigar (\"MC\") tag, which \
         DUPLICATE_SCORING_STRATEGY=TOTAL_MAPPED_REFERENCE_LENGTH needs"
    );
}

#[test]
fn nomc_fails() {
    let error = run_on("nomc", &[data("mate_cigar/nomc.bam")], &[])
        .err()
        .expect("fails");
    assert!(
        error
            .to_string()
            .starts_with("Mate CIGAR (Tag MC) not found: "),
        "{error}"
    );
}

#[test]
fn as_and_aso_refused() {
    let args = [
        format!("I={}", data("markdup.bam").display()),
        "O=out.bam".to_owned(),
        "M=out.txt".to_owned(),
        "AS=true".to_owned(),
        "ASO=coordinate".to_owned(),
    ];
    let error =
        Options::from_invocation(&invocation(&args).expect("arguments")).expect_err("refused");
    assert!(matches!(error, Error::Usage(_)), "{error}");
    let queryname = run_on("aso-queryname", &[data("markdup.bam")], &["ASO=queryname"])
        .err()
        .expect("fails");
    assert_eq!(
        queryname.to_string(),
        "This program requires inputs in coordinate SortOrder"
    );
}

#[test]
fn spill_changes_nothing() {
    let whole = markdup("ram-default", &[]).expect("run");
    let spilled = markdup("ram-3", &["MAX_RECORDS_IN_RAM=3"]).expect("run");
    let bytes = |w: &Written| {
        w.records
            .iter()
            .map(|r| r.as_bytes().to_vec())
            .collect::<Vec<_>>()
    };
    assert_eq!(bytes(&whole), bytes(&spilled));
    assert_eq!(whole.metrics, spilled.metrics);
}

#[test]
fn no_split_equals_run() {
    let plain = markdup("plain", &[]).expect("run");
    let hooked = run_through("hooked", &[data("markdup.bam")], &[], |opts, inv| {
        run_with(opts, inv, &mut NoSplit)
    })
    .expect("run_with");
    assert_eq!(plain.records.len(), hooked.records.len());
    for (a, b) in plain.records.iter().zip(&hooked.records) {
        assert_eq!(a.name(), b.name());
        assert_eq!(a.flags(), b.flags());
        assert_eq!(a.as_bytes(), b.as_bytes());
    }
    assert_eq!(plain.metrics, hooked.metrics);
}

/// A hook that cuts every set into singletons.
struct Singletons;

impl Split for Singletons {
    fn split(&mut self, set: Vec<Member>) -> Result<Vec<Vec<Member>>> {
        Ok(set.into_iter().map(|member| vec![member]).collect())
    }
}

#[test]
fn split_hands_each_subset_to_the_walk() {
    let written = run_through("singletons", &[data("markdup.bam")], &[], |opts, inv| {
        run_with(opts, inv, &mut Singletons)
    })
    .expect("run_with");
    assert_eq!(written.records.len(), 36);
    assert_eq!(written.marked(), 0, "a singleton keeps no duplicate flag");
    let rows = written.rows();
    assert_eq!(rows.len(), 2, "one row per library");
    for row in rows {
        let cells: Vec<&str> = row.split('\t').collect();
        // UNPAIRED_READ_DUPLICATES and READ_PAIR_DUPLICATES.
        assert_eq!((cells[5], cells[6]), ("0", "0"), "{row}");
    }
}
