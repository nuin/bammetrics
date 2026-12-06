use std::io::{BufReader, Cursor, Read};
use std::path::{Path, PathBuf};

use super::quality_format::{self, Context, Detector, QualityFormat};
use super::*;
use crate::error::{Error, Result};

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data/fastq")
        .join(name)
}

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-fastq-test.{}.{name}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).expect("scratch dir");
    dir
}

fn reader_of(bytes: &[u8], allow_empty_lines: bool) -> Reader {
    Reader::new(
        Box::new(BufReader::with_capacity(3, Cursor::new(bytes.to_vec()))),
        allow_empty_lines,
    )
    .expect("first record")
}

fn records(mut reader: Reader) -> Result<Vec<FastqRecord>> {
    let mut out = Vec::new();
    let mut rec = FastqRecord::default();
    while reader.next(&mut rec)? {
        out.push(rec.clone());
    }
    Ok(out)
}

fn read_all(bytes: &[u8], allow_empty_lines: bool) -> Result<Vec<FastqRecord>> {
    let reader = Reader::new(
        Box::new(BufReader::with_capacity(3, Cursor::new(bytes.to_vec()))),
        allow_empty_lines,
    )?;
    records(reader)
}

fn names(records: &[FastqRecord]) -> Vec<String> {
    records
        .iter()
        .map(|r| String::from_utf8(r.name.clone()).expect("utf8"))
        .collect()
}

fn message(result: Result<Vec<FastqRecord>>) -> String {
    result.expect_err("fails").to_string()
}

#[test]
fn reads_every_line_end_form() {
    let lf = std::fs::read(fixture("single.fastq")).expect("fixture");
    let expected = read_all(&lf, false).expect("reads");
    assert_eq!(expected.len(), 4);
    for name in ["crlf.fastq", "cr.fastq", "no_final_newline.fastq"] {
        let reader = Reader::open(&fixture(name), false).expect("opens");
        assert_eq!(records(reader).expect("reads"), expected, "{name}");
    }
    let text = b"@a b\r\nAC\r\n+a b\r\nII\r@c\nGT\r\n+\nI#";
    let got = read_all(text, false).expect("reads");
    assert_eq!(names(&got), ["a b", "c"]);
    assert_eq!(got[0].quality_header, b"a b");
    assert_eq!(got[1].qualities, b"I#");
    assert_eq!(got[1].quality_header, b"");
}

#[test]
fn blank_lines_fail_unless_allowed() {
    let path = fixture("blank_lines.fastq");
    let err = records(Reader::open(&path, false).expect("first record")).expect_err("fails");
    assert_eq!(
        err.to_string(),
        "Missing sequence header at line 5 in fastq "
    );
    let allowed = records(Reader::open(&path, true).expect("opens")).expect("reads");
    let single = records(Reader::open(&fixture("single.fastq"), false).expect("opens"));
    assert_eq!(allowed, single.expect("reads"));
    // A blank line inside a record is skipped too, and a line of Java
    // whitespace is blank.
    let inner = b"@a\n\nACGT\n \t\n+\n\x0b\nIIII\n\n";
    assert_eq!(read_all(inner, true).expect("reads").len(), 1);
    assert_eq!(
        message(read_all(b"@a\n \t\n+\nII\n", false)),
        "Missing Sequence Line at line 1 in fastq "
    );
    // U+00A0 is no Java whitespace: the line is a sequence line.
    let nbsp = "@a\n\u{a0}\n+\nI\n".as_bytes();
    assert_eq!(
        read_all(nbsp, false).expect("reads")[0].bases,
        "\u{a0}".as_bytes()
    );
}

#[test]
fn gzip_and_bgzip_read_by_magic() {
    let plain =
        records(Reader::open(&fixture("pair_1.fastq"), false).expect("opens")).expect("reads");
    assert_eq!(plain.len(), 68);
    for name in ["pair_1.fastq.gz", "pair_1.bgz.fastq.gz", "pair_1.fastq.txt"] {
        let got = records(Reader::open(&fixture(name), false).expect("opens")).expect("reads");
        assert_eq!(got, plain, "{name}");
    }
    let empty = Reader::open(&fixture("empty.fastq"), false).expect("opens");
    assert!(records(empty).expect("reads").is_empty());
    let missing = Reader::open(&fixture("no_such.fastq"), false).expect_err("fails");
    assert!(matches!(missing, Error::Input { .. }), "{missing}");
}

#[test]
fn cut_record_fails_with_htsjdk_sentence() {
    let path = fixture("cut_record.fastq");
    let err = records(Reader::open(&path, false).expect("opens")).expect_err("fails");
    assert_eq!(
        err.to_string(),
        "File is too short - missing Quality Line at line 13 in fastq "
    );
    let cases: [(&[u8], &str); 9] = [
        (
            b"@a\n",
            "File is too short - missing Sequence Line at line 1",
        ),
        (
            b"@a\nAC\n",
            "File is too short - missing Quality Header at line 1",
        ),
        (b"@a\nAC\n\n", "Missing Quality Header at line 1"),
        (b"@a\nAC\n+\n\n", "Missing Quality Line at line 1"),
        (
            b"a\nAC\n+\nII\n",
            "Sequence header must start with @: a at line 1",
        ),
        (
            b"@a\nAC\n-\nII\n",
            "Quality header must start with +: - at line 1",
        ),
        (
            b"@a\nAC\n+\nIII\n",
            "Sequence and quality line must be the same length at line 1",
        ),
        (
            b"@a\nA\n+\nI\n@b\nAC\n+\nI\n",
            "Sequence and quality line must be the same length at line 5",
        ),
        (b"@a\nA\n+\nI\n\n", "Missing sequence header at line 5"),
    ];
    for (text, expected) in cases {
        assert_eq!(
            message(read_all(text, false)),
            format!("{expected} in fastq ")
        );
    }
    // The length is counted in UTF-16 units, as Java counts it.
    let wide = "@a\n\u{e9}\u{1f600}\n+\nIII\n".as_bytes();
    assert_eq!(read_all(wide, false).expect("reads")[0].qualities, b"III");
    // The label names the file when the caller gives one.
    let mut labelled = Reader::new(Box::new(Cursor::new(b"@a\nA\n+\nI\nx\n".to_vec())), false)
        .expect("first record")
        .labelled("/data/r1.fastq");
    let mut rec = FastqRecord::default();
    assert_eq!(
        labelled
            .next(&mut rec)
            .expect_err("reads ahead")
            .to_string(),
        "Sequence header must start with @: x at line 5 in fastq /data/r1.fastq"
    );
}

#[test]
fn the_reader_reads_one_record_ahead() {
    // htsjdk reads the next record when it hands one out, so a bad second
    // record fails the call that would return the first.
    let mut reader = reader_of(b"@a\nA\n+\nI\n@b\nAC\n+\nI\n", false);
    let mut rec = FastqRecord::default();
    assert!(reader.next(&mut rec).is_err());
    // A bad first record fails when the reader is made.
    assert!(
        Reader::new(Box::new(Cursor::new(b"x\n".to_vec())), false).is_err(),
        "the first record is read at open"
    );
}

#[test]
fn names_and_lines_are_decoded_as_java_decodes_them() {
    let text = b"@n\xc3\xa9\xff x\nAC\n+\nII\n";
    let got = read_all(text, false).expect("reads");
    assert_eq!(got[0].name, "n\u{e9}\u{fffd} x".as_bytes());
    assert_eq!(java_low_bytes(&got[0].name).as_ref(), b"n\xe9\xfd x");
    let long = vec![b'A'; MAX_LINE_BYTES + 1];
    let mut text = b"@a\n".to_vec();
    text.extend_from_slice(&long);
    let err = message(read_all(&text, false));
    assert!(err.contains("16777216"), "{err}");
}

fn rec(name: &str, bases: &str, quals: &str) -> FastqRecord {
    FastqRecord {
        name: name.into(),
        bases: bases.into(),
        quality_header: b"ignored".to_vec(),
        qualities: quals.into(),
    }
}

fn inflate(bytes: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    crate::gzip::GzipReader::new(BufReader::new(bytes))
        .read_to_end(&mut out)
        .expect("inflates");
    out
}

#[test]
fn writer_text_equals_fastq_encoder() {
    let dir = scratch("writer");
    let path = dir.join("r.fastq");
    let mut writer = Writer::create(&path, 5, true).expect("creates");
    writer
        .write(&rec("r1/1", "ACGTN", "!!5?I"))
        .expect("writes");
    writer.write(&rec("", "", "")).expect("writes");
    assert!(!path.exists(), "nothing in place before the commit");
    writer.commit().expect("commits");
    assert_eq!(
        std::fs::read(&path).expect("written"),
        b"@r1/1\nACGTN\n+\n!!5?I\n@\n\n+\n\n"
    );
    let md5 = std::fs::read_to_string(dir.join("r.fastq.md5")).expect("md5");
    assert_eq!(md5, "029b4b3ce74ef431f0d398c2e35bb7d8");
    // A dropped writer leaves no file.
    let dropped = dir.join("dropped.fastq");
    let mut writer = Writer::create(&dropped, 5, false).expect("creates");
    writer.write(&rec("a", "A", "I")).expect("writes");
    drop(writer);
    assert!(!dropped.exists());
    assert_eq!(std::fs::read_dir(&dir).expect("dir").count(), 2);
    // Staged files commit as one set.
    let (one, two) = (dir.join("s_1.fastq"), dir.join("s_2.fastq.gz"));
    let mut staged = Vec::new();
    for path in [&one, &two] {
        let mut writer = Writer::create(path, 1, false).expect("creates");
        writer.write(&rec("s", "AC", "II")).expect("writes");
        staged.extend(writer.staged().expect("finished"));
    }
    crate::split_sam::commit_all(staged).expect("commits");
    assert_eq!(std::fs::read(&one).expect("written"), b"@s\nAC\n+\nII\n");
    assert_eq!(
        inflate(&std::fs::read(&two).expect("written")),
        b"@s\nAC\n+\nII\n"
    );
    std::fs::remove_dir_all(&dir).expect("clean");
}

#[test]
fn gzip_writer_header_is_javas() {
    let dir = scratch("gzip");
    for name in ["r.fastq.gz", "r.fq.gzip", "r.0.1.bfq"] {
        let path = dir.join(name);
        let mut writer = Writer::create(&path, 5, false).expect("creates");
        for i in 0..2000 {
            writer
                .write(&rec(&format!("read{i}"), "ACGTACGTAC", "IIIII#####"))
                .expect("writes");
        }
        writer.commit().expect("commits");
        let bytes = std::fs::read(&path).expect("written");
        assert_eq!(
            &bytes[..10],
            [0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 0xff],
            "{name}"
        );
        let text = inflate(&bytes);
        assert_eq!(
            text.len(),
            (0..2000)
                .map(|i| format!("@read{i}\n").len() + 24)
                .sum::<usize>()
        );
        let trailer = &bytes[bytes.len() - 8..];
        let crc = zlib_rs::crc32::crc32(0, &text);
        assert_eq!(trailer[..4], crc.to_le_bytes());
        assert_eq!(
            trailer[4..],
            u32::try_from(text.len()).expect("fits").to_le_bytes()
        );
        assert!(bytes.len() < text.len() / 4, "{name} is compressed");
    }
    // Every level from 0 to 9 inflates back, an empty file included.
    for level in 0..=9 {
        let mut gz = GzipWriter::new(Vec::new(), level).expect("header");
        std::io::Write::write_all(&mut gz, b"@a\nA\n+\nI\n").expect("writes");
        assert_eq!(inflate(&gz.finish().expect("finishes")), b"@a\nA\n+\nI\n");
    }
    let empty = GzipWriter::new(Vec::new(), 5)
        .expect("header")
        .finish()
        .expect("finishes");
    assert!(inflate(&empty).is_empty());
    std::fs::remove_dir_all(&dir).expect("clean");
}

fn detect_file(name: &str, expected: Option<QualityFormat>) -> Result<QualityFormat> {
    let mut readers = [Reader::open(&fixture(name), false).expect("opens")];
    quality_format::detect(&mut readers, quality_format::MAX_RECORDS, expected)
}

#[test]
fn detects_phred33_phred64_and_solexa() {
    assert_eq!(
        detect_file("pair_1.fastq", None).expect("detects"),
        QualityFormat::Standard
    );
    assert_eq!(
        detect_file("phred64.fastq", None).expect("detects"),
        QualityFormat::Illumina
    );
    assert_eq!(
        detect_file("solexa.fastq", None).expect("detects"),
        QualityFormat::Solexa
    );
    // Every quality at 64 or above: Illumina or Solexa, so Illumina.
    assert_eq!(
        detect_file("standard_high.fastq", None).expect("detects"),
        QualityFormat::Illumina
    );
    // An expected format the qualities allow is taken.
    let given = detect_file("standard_high.fastq", Some(QualityFormat::Standard));
    assert_eq!(given.expect("detects"), QualityFormat::Standard);
    // Two readers are read in turn: two records are one of each.
    let mut pair = [
        Reader::open(&fixture("standard_high.fastq"), false).expect("opens"),
        Reader::open(&fixture("solexa.fastq"), false).expect("opens"),
    ];
    let both = quality_format::detect(&mut pair, 2, None).expect("detects");
    assert_eq!(both, QualityFormat::Solexa);
    let mut pair = [
        Reader::open(&fixture("pair_1.fastq"), false).expect("opens"),
        Reader::open(&fixture("all_excluded.fastq"), false).expect("opens"),
    ];
    let both = quality_format::detect(&mut pair, quality_format::MAX_RECORDS, None);
    assert_eq!(
        both.expect_err("both").to_string(),
        "The quality format cannot be determined: all formats were excluded."
    );
    // The first 10,000 records only: `#` in record 10,001 is not seen.
    assert_eq!(
        detect_file("ambiguous.fastq.gz", None).expect("detects"),
        QualityFormat::Illumina
    );
    let mut over = [Reader::open(&fixture("ambiguous.fastq.gz"), false).expect("opens")];
    let seen = quality_format::detect(&mut over, 10_001, None).expect("detects");
    assert_eq!(seen, QualityFormat::Standard);
    // The Solexa table, as SolexaQualityConverter builds it.
    let table: Vec<u8> = b";@J`h"
        .iter()
        .map(|&b| quality_format::solexa_to_phred(b))
        .collect();
    assert_eq!(table, [0, 3, 10, 32, 40]);
    assert_eq!(
        QualityFormat::parse("Illumina"),
        Some(QualityFormat::Illumina)
    );
    assert_eq!(QualityFormat::parse("standard"), None);
}

#[test]
fn ambiguous_qualities_fail_as_htsjdk() {
    assert_eq!(
        detect_file("all_excluded.fastq", None)
            .expect_err("fails")
            .to_string(),
        "The quality format cannot be determined: all formats were excluded."
    );
    assert_eq!(
        detect_file("pair_1.fastq", Some(QualityFormat::Illumina))
            .expect_err("fails")
            .to_string(),
        "The quality values do not fall in the range appropriate for the expected quality of Illumina."
    );
    // No observed value excludes nothing: three formats remain.
    let detector = Detector::default();
    assert_eq!(
        detector
            .best_guess(Context::Fastq, None)
            .expect_err("fails")
            .to_string(),
        "The quality format cannot be determined: no formats were excluded."
    );
    // Without the expected-value check all three formats fit `h`; with it
    // Standard is excluded and the guess is ambiguous.
    let mut high = Detector::default();
    high.add(b"hh");
    assert_eq!(high.candidates(false).len(), 3);
    assert!(high.is_ambiguous());
    assert_eq!(
        high.best_guess(Context::Sam, None).expect("guesses"),
        QualityFormat::Illumina
    );
    // A byte at or above 0x80 (a character beyond ASCII in UTF-8) fits no
    // format.
    let mut wide = Detector::default();
    wide.add("I\u{e9}".as_bytes());
    assert!(wide.candidates(false).is_empty());
}

#[test]
fn qualities_convert_as_fastq_to_sam_converts_them() {
    use quality_format::to_phred;
    assert_eq!(to_phred(QualityFormat::Standard, b'I'), Ok(40));
    assert_eq!(
        to_phred(QualityFormat::Standard, b' '),
        Err("Invalid fastq character:  ".to_owned())
    );
    assert_eq!(to_phred(QualityFormat::Illumina, b'h'), Ok(40));
    assert_eq!(to_phred(QualityFormat::Illumina, b'#'), Ok(227));
    assert_eq!(to_phred(QualityFormat::Solexa, b';'), Ok(0));
    assert!(to_phred(QualityFormat::Solexa, 0xe9).is_err());
}

/// htsjdk digests the text above the gzip stream: a `.fastq.gz` gets the
/// MD5 of the text a plain file of the same records holds (Picard 3.5.0
/// `SamToFastq CREATE_MD5_FILE=true` on `revert.bam`).
#[test]
fn md5_of_gzip_output_is_the_texts() {
    let dir = scratch("gzip-md5");
    for name in ["r.fastq", "r.fastq.gz"] {
        let mut writer = Writer::create(&dir.join(name), 5, true).expect("creates");
        writer
            .write(&rec("r1/1", "ACGTN", "!!5?I"))
            .expect("writes");
        writer.write(&rec("", "", "")).expect("writes");
        writer.commit().expect("commits");
    }
    let md5 = |name: &str| std::fs::read_to_string(dir.join(name)).expect("md5");
    assert_eq!(md5("r.fastq.gz.md5"), "029b4b3ce74ef431f0d398c2e35bb7d8");
    assert_eq!(md5("r.fastq.md5"), md5("r.fastq.gz.md5"));
    std::fs::remove_dir_all(&dir).expect("clean");
}
