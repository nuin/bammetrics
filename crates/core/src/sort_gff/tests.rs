use std::path::{Path, PathBuf};

use super::*;

/// A fresh directory under the system temporary directory.
struct Scratch(PathBuf);

impl Scratch {
    fn path(&self) -> &Path {
        &self.0
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn scratch() -> Scratch {
    static NEXT: std::sync::atomic::AtomicU32 = std::sync::atomic::AtomicU32::new(0);
    let n = NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!("bammetrics-sort-gff-{}-{n}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("scratch dir");
    Scratch(dir)
}

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/sort_gff")
}

fn options(input: &Path, output: &Path) -> Options {
    Options {
        input: input.to_path_buf(),
        output: output.to_path_buf(),
        sequence_dictionary: None,
        records_in_memory: DEFAULT_RECORDS_IN_MEMORY,
        tmp: Vec::new(),
    }
}

fn sorted(opts: &Options) -> Result<Vec<u8>> {
    sort(opts)?;
    Ok(std::fs::read(&opts.output).expect("written"))
}

fn text(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).into_owned()
}

/// Picard 3.5.0's own test pairs (`SortGffTest`): each unsorted file sorts
/// to its sorted file, at `nRecordsInMemory=1` as the test runs it and at
/// the default.
#[test]
fn picard_test_files_sort_as_picard_sorts_them() {
    let pairs = [
        ("basic.unsorted", "basic.sorted"),
        (
            "basic.unsorted.with.comments.and.directives",
            "basic.sorted.with.comments.and.directives",
        ),
        (
            "child.before.parent.belongs.after.parent.unsorted",
            "child.belongs.after.parent.sorted",
        ),
        (
            "child.after.parent.belongs.after.parent.unsorted",
            "child.belongs.after.parent.sorted",
        ),
        (
            "child.before.parent.belongs.before.parent.unsorted",
            "child.belongs.before.parent.sorted",
        ),
        (
            "child.after.parent.belongs.before.parent.unsorted",
            "child.belongs.before.parent.sorted",
        ),
    ];
    let mut cases: Vec<(String, String)> = pairs
        .iter()
        .map(|(a, b)| ((*a).to_owned(), (*b).to_owned()))
        .collect();
    for first in ["parent", "child"] {
        for second in ["parent", "child"] {
            for third in ["parent", "child"] {
                let order = format!("{first}.{second}.{third}");
                if order.matches("child").count() != 1 {
                    continue;
                }
                for should in [
                    "parent.parent.child",
                    "parent.child.parent",
                    "child.parent.parent",
                ] {
                    cases.push((
                        format!("{order}.should.be.{should}.unsorted"),
                        format!("{should}.sorted"),
                    ));
                }
            }
        }
    }
    assert_eq!(cases.len(), 15);
    let dir = scratch();
    for (input, expected) in cases {
        let expected = std::fs::read(data().join(format!("{expected}.gff3"))).expect("fixture");
        for records in [1, DEFAULT_RECORDS_IN_MEMORY] {
            let mut opts = options(
                &data().join(format!("{input}.gff3")),
                &dir.path().join("out.gff3"),
            );
            opts.records_in_memory = records;
            let got = sorted(&opts).unwrap_or_else(|e| panic!("{input}: {e}"));
            assert_eq!(text(&got), text(&expected), "{input} at {records}");
        }
    }
}

/// `SD=standard.dict` and `SD=reverse.dict` on Picard's basic file.
#[test]
fn dictionaries_order_the_contigs() {
    let dir = scratch();
    for (input, dictionary) in [
        ("basic.unsorted", "standard.dict"),
        ("basic.unsorted", "reverse.dict"),
        ("dd", "dd.dict"),
    ] {
        let mut opts = options(
            &data().join(format!("{input}.gff3")),
            &dir.path().join("out.gff3"),
        );
        opts.sequence_dictionary = Some(data().join(dictionary));
        let expected = std::fs::read(data().join(format!("expected/{input}.{dictionary}.gff3")))
            .expect("fixture");
        assert_eq!(
            text(&sorted(&opts).expect("sorts")),
            text(&expected),
            "{input} {dictionary}"
        );
    }
}

/// One line of `expected/errors.tsv`: Picard's first exception line.
struct Failure {
    case: String,
    spilled: bool,
    message: String,
}

fn failures() -> Vec<Failure> {
    std::fs::read_to_string(data().join("expected/errors.tsv"))
        .expect("errors.tsv")
        .lines()
        .map(|line| {
            let mut fields = line.splitn(3, '\t');
            let case = fields.next().expect("case").to_owned();
            let spilled = fields.next().expect("setting") == ".n1";
            let message = fields.next().expect("message").to_owned();
            Failure {
                case,
                spilled,
                message,
            }
        })
        .collect()
}

/// The message Picard prints without its exception class, with `<dir>` for
/// the fixture directory.
fn picard_message(message: &str) -> String {
    let message = match message.find(": ") {
        Some(at) if message[..at].contains("Exception") => &message[at + 2..],
        _ => message,
    };
    message.replace(
        "<dir>",
        &std::path::absolute(data())
            .expect("absolute")
            .to_string_lossy(),
    )
}

/// Every synthetic case of spec-SortGff section 12 at the default and at
/// `nRecordsInMemory=1`: Picard's file byte for byte, or a failure whose
/// message holds Picard's, with no file left.
#[test]
fn synthetic_cases_equal_picard() {
    let failures = failures();
    let dir = scratch();
    let mut compared = 0;
    let mut failed = 0;
    for entry in std::fs::read_dir(data()).expect("fixtures") {
        let path = entry.expect("entry").path();
        let name = path
            .file_name()
            .expect("name")
            .to_string_lossy()
            .into_owned();
        if !name.ends_with(".gff3")
            || name.starts_with("basic.")
            || name.starts_with("child.")
            || name.starts_with("parent.")
        {
            continue;
        }
        let stem = name.trim_end_matches(".gff3");
        for (suffix, records) in [("", DEFAULT_RECORDS_IN_MEMORY), (".n1", 1)] {
            let output = dir.path().join(format!("{stem}{suffix}.gff3"));
            let mut opts = options(&path, &output);
            opts.records_in_memory = records;
            let result = sort(&opts);
            let expected = data().join(format!("expected/{stem}{suffix}.gff3"));
            if expected.exists() {
                result.unwrap_or_else(|e| panic!("{name}{suffix}: {e}"));
                assert_eq!(
                    text(&std::fs::read(&output).expect("written")),
                    text(&std::fs::read(&expected).expect("expected")),
                    "{name}{suffix}"
                );
                compared += 1;
            } else {
                let failure = failures
                    .iter()
                    .find(|f| f.case == name && f.spilled == (records == 1))
                    .unwrap_or_else(|| panic!("{name}{suffix}: no Picard output or error"));
                let error = result.expect_err(&name).to_string();
                let wanted = picard_message(&failure.message);
                assert!(
                    error.contains(&wanted),
                    "{name}{suffix}: {error:?} lacks {wanted:?}"
                );
                assert!(!output.exists(), "{name}{suffix} left {}", output.display());
                failed += 1;
            }
        }
    }
    assert!(
        compared >= 50 && failed >= 60,
        "{compared} compared, {failed} failed"
    );
}

#[test]
fn records_in_memory_must_be_positive() {
    let dir = scratch();
    for records in [0, -1] {
        let mut opts = options(&data().join("h.gff3"), &dir.path().join("out.gff3"));
        opts.records_in_memory = records;
        let error = sort(&opts).expect_err("refused").to_string();
        assert!(error.contains("maxRecordsInRam must be > 0"), "{error}");
    }
    // An input that cannot be decoded is reported first, as Picard does.
    let mut opts = options(&data().join("d_fail.gff3"), &dir.path().join("out.gff3"));
    opts.records_in_memory = 0;
    let error = sort(&opts).expect_err("refused").to_string();
    assert!(error.contains("cannot be read by Gff3Codec"), "{error}");
}

#[test]
fn file_checks_come_before_the_read() {
    let dir = scratch();
    let opts = options(&dir.path().join("none.gff3"), &dir.path().join("out.gff3"));
    let error = sort(&opts).expect_err("missing").to_string();
    assert!(
        error.contains("Cannot read non-existent file: file:///"),
        "{error}"
    );
    let opts = options(&data().join("h.gff3"), &dir.path().join("no/dir/out.gff3"));
    let error = sort(&opts).expect_err("no directory").to_string();
    assert!(
        error.contains("Neither file nor parent directory exist."),
        "{error}"
    );
    let opts = options(&data().join("h.gff3"), dir.path());
    let error = sort(&opts).expect_err("a directory").to_string();
    assert!(
        error.contains("Cannot write file because it is a directory"),
        "{error}"
    );
    let input = dir.path().join("in.txt");
    std::fs::copy(data().join("h.gff3"), &input).expect("copy");
    let opts = options(&input, &dir.path().join("out.gff3"));
    let error = sort(&opts).expect_err("extension").to_string();
    assert!(error.contains("cannot be read by Gff3Codec"), "{error}");
}

/// The output's name is checked after the read, with htsjdk's sentence,
/// and no file is made.
#[test]
fn output_names_need_a_gff3_extension() {
    let dir = scratch();
    for name in ["x.out.txt", "x.out.GFF3"] {
        let output = dir.path().join(name);
        let error = sort(&options(&data().join("h.gff3"), &output))
            .expect_err(name)
            .to_string();
        assert!(
            error.contains("does not have extension consistent with gff3"),
            "{error}"
        );
        assert!(!output.exists());
    }
    let expected = std::fs::read(data().join("expected/h.gff3")).expect("expected");
    for name in ["x.out.gff", "x.out.gff3.gz"] {
        let output = dir.path().join(name);
        sort(&options(&data().join("h.gff3"), &output)).expect(name);
        let bytes = std::fs::read(&output).expect("written");
        let bytes = if name.ends_with(".gz") {
            let mut out = Vec::new();
            std::io::Read::read_to_end(
                &mut crate::gzip::GzipReader::new(std::io::BufReader::new(&bytes[..])),
                &mut out,
            )
            .expect("inflates");
            out
        } else {
            bytes
        };
        assert_eq!(text(&bytes), text(&expected), "{name}");
    }
}

/// A gzip input reads as the plain one.
#[test]
fn gzip_input_reads_as_plain() {
    let dir = scratch();
    let input = dir.path().join("h.gff3.gz");
    let mut gz = noodles::bgzf::io::Writer::new(std::fs::File::create(&input).expect("create"));
    std::io::Write::write_all(&mut gz, &std::fs::read(data().join("h.gff3")).expect("h"))
        .expect("write");
    gz.finish().expect("finish");
    let got = sorted(&options(&input, &dir.path().join("out.gff3"))).expect("sorts");
    let expected = std::fs::read(data().join("expected/h.gff3")).expect("expected");
    assert_eq!(text(&got), text(&expected));
}

/// The output may not be the input, by name or by inode: refused before
/// any file is opened (Picard sorts in place).
#[test]
fn output_that_is_the_input_is_refused() {
    let dir = scratch();
    let input = dir.path().join("in.gff3");
    std::fs::copy(data().join("h.gff3"), &input).expect("copy");
    let before = std::fs::read(&input).expect("read");
    let error = sort(&options(&input, &input)).expect_err("refused");
    assert!(matches!(error, Error::Usage(_)), "{error}");
    let link = dir.path().join("link.gff3");
    std::fs::hard_link(&input, &link).expect("link");
    let error = sort(&options(&input, &link)).expect_err("refused");
    assert!(matches!(error, Error::Usage(_)), "{error}");
    assert_eq!(std::fs::read(&input).expect("read"), before);
}

/// A failed run keeps an earlier OUTPUT whole.
#[test]
fn failed_run_keeps_an_earlier_output() {
    let dir = scratch();
    let output = dir.path().join("out.gff3");
    std::fs::write(&output, "earlier\n").expect("write");
    let mut opts = options(&data().join("ws.gff3"), &output);
    opts.records_in_memory = 1;
    let error = sort(&opts).expect_err("spilled ws fails").to_string();
    assert!(error.contains("Map.get(Object)"), "{error}");
    assert_eq!(std::fs::read_to_string(&output).expect("read"), "earlier\n");
}

/// 20,000 features of one start: past 8,192 a run's ties come out in the
/// order `parallelSort` leaves them, the same at any spill of the sort
/// here; runs of 8,000 keep the input order.
#[test]
fn ties_follow_the_run_order() {
    let dir = scratch();
    let input = dir.path().join("ties.gff3");
    let mut body = String::from("##gff-version 3\n");
    for i in 0..20_000 {
        body.push_str(&format!("c1\tsrc\tgene\t7\t9\t.\t+\t.\tID=f{i}\n"));
    }
    std::fs::write(&input, body).expect("write");
    let ids = |records: i64| -> Vec<usize> {
        let mut opts = options(&input, &dir.path().join("out.gff3"));
        opts.records_in_memory = records;
        text(&sorted(&opts).expect("sorts"))
            .lines()
            .filter_map(|l| l.split("ID=f").nth(1))
            .map(|n| n.parse().expect("number"))
            .collect()
    };
    let short = ids(8_000);
    assert!(short.iter().enumerate().all(|(i, n)| i == *n));
    let parallelism = crate::java_parallel_sort::common_parallelism();
    let mut order: crate::sorting_collection::RunOrder<(u32, i32), usize> =
        crate::sorting_collection::RunOrder::new(20_000, parallelism);
    let mut ties = vec![0u64; 20_000];
    for i in 0..20_000 {
        for (tie, at) in order.push((0, 7), i).unwrap_or_default() {
            ties[at] = tie;
        }
    }
    for (tie, at) in order.finish() {
        ties[at] = tie;
    }
    let mut want: Vec<usize> = (0..20_000).collect();
    want.sort_by_key(|&i| ties[i]);
    assert_eq!(ids(20_000), want);
}

/// `updateLatestStart` over the read map: a child read before its parent
/// raises the parent; no `###` between features whose links reach on.
#[test]
fn flush_directives_follow_the_latest_start() {
    let latest: HashMap<String, i32> = [("g".to_owned(), 30), ("m".to_owned(), 20)].into();
    let mut flush = Flush::new(&latest);
    flush
        .update("c1", 5, Some("g"), &[] as &[&str])
        .expect("known");
    assert_eq!(flush.latest, 30);
    assert!(!flush.needs("c1", 30));
    assert!(flush.needs("c1", 31));
    assert!(flush.needs("c2", 1));
    flush
        .update("c2", 3, None, &["m".to_owned()])
        .expect("known");
    assert_eq!(flush.latest, 20);
    let error = flush
        .update("c2", 3, Some("x"), &[] as &[&str])
        .expect_err("unknown");
    assert!(error.to_string().contains("Map.get(Object)\" is null"));
}
