//! The barcode list parser, the `_barcode.txt` reader and the BCL
//! low-quality tally against Picard 3.5.0's sources and probe texts.

use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};

use super::*;
use crate::illumina::barcode_file::BarcodeFileReader;
use crate::illumina::bcl::LowQualityTally;

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-barcode-params-{name}-{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch directory");
    dir
}

fn file(dir: &Path, name: &str, text: &str) -> PathBuf {
    let path = dir.join(name);
    fs::write(&path, text).expect("write");
    path
}

fn gzip(path: &Path, text: &str) {
    let mut writer = noodles::bgzf::io::Writer::new(fs::File::create(path).expect("create"));
    writer.write_all(text.as_bytes()).expect("deflate");
    writer.finish().expect("finish");
}

fn message<T>(result: Result<T>) -> String {
    match result {
        Ok(_) => panic!("an error was expected"),
        Err(e) => e.to_string(),
    }
}

fn parts(rows: &[BarcodeRow]) -> Vec<String> {
    rows.iter().map(|r| r.display.clone()).collect()
}

/// Header spellings: numbered columns, one `barcode` column, a repeated
/// label (its last column), `#` lines, CRLF and CR line ends.
#[test]
fn params_header_variants() {
    let dir = scratch("variants");
    let dual = file(
        &dir,
        "dual.txt",
        "# a comment\r\nbarcode_sequence_2\tbarcode_sequence_1\tbarcode_name\tlibrary_name\r\nCCCC\tAAAA\tn1\tlib1\r\n",
    );
    let (rows, messages) = parse_input_file(&dual, 2).expect("dual");
    assert!(messages.is_empty(), "{messages:?}");
    assert_eq!(rows[0].parts, ["AAAA", "CCCC"]);
    assert_eq!(rows[0].display, "AAAA-CCCC");
    assert_eq!(rows[0].key(), "AAAACCCC");
    assert_eq!(rows[0].name.as_deref(), Some("n1"));
    assert_eq!(rows[0].library.as_deref(), Some("lib1"));

    let one = file(&dir, "one.txt", "barcode\rGGGG\r#x\rTTTT\r");
    let (rows, messages) = parse_input_file(&one, 1).expect("one");
    assert!(messages.is_empty());
    assert_eq!(parts(&rows), ["GGGG", "TTTT"]);
    assert_eq!(rows[0].name.as_deref(), Some(""));

    let repeated = file(&dir, "repeated.txt", "barcode\tbarcode\nAAAA\tCCCC\n");
    let (rows, _) = parse_input_file(&repeated, 1).expect("repeated");
    assert_eq!(parts(&rows), ["CCCC"]);

    // `barcode_1` and `barcode_2` take the `barcode` base. `BARCODE_NAME_2`
    // is a barcode column whose base names `BARCODE_NAME_1`, which the
    // header lacks.
    let numbered = file(&dir, "numbered.txt", "barcode_1\tbarcode_2\nAC\tGT\n");
    let (rows, _) = parse_input_file(&numbered, 2).expect("numbered");
    assert_eq!(parts(&rows), ["AC-GT"]);
    let name2 = file(&dir, "name2.txt", "BARCODE_NAME_2\nACGT\n");
    assert!(
        message(parse_input_file(&name2, 1))
            .ends_with(&format!("column BARCODE_NAME_1 in {}", name2.display()))
    );
}

/// The validation messages of `parseInputFile`, the labels in `HashMap`
/// order (Picard 3.5.0 probe f13).
#[test]
fn params_messages() {
    let dir = scratch("messages");
    // Probe f13's header: `barcode_x` and `barcodes` share a bin, so their
    // order is the header's.
    let three = file(
        &dir,
        "three.txt",
        "BARCODE_NAME_2\tbarcode_x\tbarcodes\tbarcode_name\nA\tB\tC\tD\n",
    );
    let (_, messages) = parse_input_file(&three, 1).expect("three");
    assert_eq!(
        messages,
        ["Expected 1 valid barcode columns, but found BARCODE_NAME_2,barcode_x,barcodes"]
    );
    let null = file(&dir, "null.txt", "barcode_sequence_1\tname\n\ta\nCCCC\tb\n");
    let (rows, messages) = parse_input_file(&null, 1).expect("null");
    assert_eq!(
        messages,
        ["Null barcode in column barcode_sequence_1 of row: \ta"]
    );
    assert_eq!(parts(&rows), ["", "CCCC"]);
    // An empty line after a row stands in for it (`getCurrentLine` lags).
    let lag = file(
        &dir,
        "lag.txt",
        "barcode_sequence_1\tname\n\ta\n\nCCCC\tb\n",
    );
    let (_, messages) = parse_input_file(&lag, 1).expect("lag");
    assert_eq!(
        messages,
        ["Null barcode in column barcode_sequence_1 of row: "]
    );
    let dup = file(&dir, "dup.txt", "barcode\nCAACTCTC\nCAACTCTC\n");
    let (rows, messages) = parse_input_file(&dup, 1).expect("dup");
    assert_eq!(
        messages,
        [format!(
            "Barcode CAACTCTC specified more than once in {}",
            dup.display()
        )]
    );
    assert_eq!(rows.len(), 1);
    let empty = file(&dir, "empty.txt", "# only a comment\n\n");
    assert_eq!(
        message(parse_input_file(&empty, 1)),
        format!("No header line found in file {}", empty.display())
    );
    let none = file(&dir, "none.txt", "name\tlib\nx\ty\n");
    assert_eq!(
        message(parse_input_file(&none, 1)),
        format!(
            "bammetrics: IndexOutOfBoundsException: {} has no barcode column (Index 0 out of bounds for length 0)",
            none.display()
        )
    );
    let long = file(&dir, "long.txt", "barcode\tname\nACGT\tx\ty\n");
    assert_eq!(
        message(parse_input_file(&long, 1)),
        format!(
            "Unexpected number of elements found when parsing file {}: 2.  Expected a maximum of 2 elements per line:ACGT\tx\ty",
            long.display()
        )
    );
    let trailing = file(&dir, "trailing.txt", "barcode\tname\nACGT\tx\ty\t\n");
    assert!(message(parse_input_file(&trailing, 1)).contains(": 3.  Expected a maximum of 2"));
    let null_label = file(&dir, "null_label.txt", "barcode\t\tname\nACGT\t\tx\n");
    assert!(message(parse_input_file(&null_label, 1)).contains("empty column label"));
    let missing = file(&dir, "missing.txt", "barcode_sequence_1\nACGT\n");
    assert_eq!(
        message(parse_input_file(&missing, 2)),
        format!(
            "bammetrics: NoSuchElementException: column barcode_sequence_2 in {}",
            missing.display()
        )
    );
}

/// A row of `N`s and `n`s alone is skipped; `stringSeqsToString` puts no
/// `-` before a part while the text is empty.
#[test]
fn params_all_n_row_skipped() {
    let dir = scratch("all_n");
    let list = file(
        &dir,
        "n.txt",
        "barcode_sequence_1\tbarcode_sequence_2\nNNNN\tnnnn\n\tACGT\nACGT\t\n",
    );
    let (rows, messages) = parse_input_file(&list, 2).expect("n");
    // `ACGT` (key `ACGT`) is replaced in place by `ACGT-` (key `ACGT`).
    assert_eq!(parts(&rows), ["ACGT-"]);
    assert_eq!(messages.len(), 2);
    let only = file(&dir, "only.txt", "barcode\nNNNN\n");
    let (rows, messages) = parse_input_file(&only, 1).expect("only");
    assert!(rows.is_empty() && messages.is_empty());
}

/// `AC-GT` and `ACG-T` share the key `ACGT`: the later replaces the earlier
/// in its place, with no message.
#[test]
fn params_key_collision_replaces() {
    let dir = scratch("collision");
    let list = file(
        &dir,
        "c.txt",
        "barcode_1\tbarcode_2\tbarcode_name\nAC\tGT\tfirst\nTT\tTT\tmiddle\nACG\tT\tlast\n",
    );
    let (rows, messages) = parse_input_file(&list, 2).expect("c");
    assert!(messages.is_empty());
    assert_eq!(parts(&rows), ["ACG-T", "TT-TT"]);
    assert_eq!(rows[0].name.as_deref(), Some("last"));
}

#[test]
fn params_non_ascii_refused() {
    let dir = scratch("ascii");
    let list = file(&dir, "a.txt", "barcode\nACGTÅ\n");
    assert!(message(parse_input_file(&list, 1)).contains("is not ASCII text"));
}

/// R30: a line over 1 MiB, a header over 1,000 columns, more than 100,000
/// barcodes.
#[test]
fn params_caps() {
    let dir = scratch("caps");
    let long = file(
        &dir,
        "long.txt",
        &format!("barcode\n{}\n", "A".repeat(MAX_LINE_BYTES + 1)),
    );
    assert!(message(parse_input_file(&long, 1)).contains("a line is longer than 1048576 bytes"));
    let header: Vec<String> = (0..=MAX_COLUMNS).map(|i| format!("c{i}")).collect();
    let wide = file(&dir, "wide.txt", &format!("{}\n", header.join("\t")));
    assert!(message(parse_input_file(&wide, 1)).contains("1001 fields, more than 1000"));
    let mut text = String::from("barcode\n");
    for i in 0..=MAX_BARCODES {
        let mut code = String::new();
        let mut v = i;
        for _ in 0..10 {
            code.push(b"ACGT"[v % 4] as char);
            v /= 4;
        }
        text.push_str(&code);
        text.push('\n');
    }
    let many = file(&dir, "many.txt", &text);
    assert!(message(parse_input_file(&many, 1)).contains("more than 100000 barcodes"));
}

/// A forged list whose rows repeat one null barcode line of 1 KiB, or one
/// barcode, stops at MAX_MESSAGE_BYTES of messages: the gzip form holds
/// 20 MiB of text in a few kilobytes.
#[test]
fn params_message_cap() {
    let dir = scratch("message_cap");
    let line = format!("\t{}\n", "x".repeat(1 << 10));
    let rows = (MAX_MESSAGE_BYTES >> 10) + (4 << 10);
    let mut text = String::from("barcode\tbarcode_name\n");
    text.push_str(&line.repeat(rows));
    let gz = dir.join("null.txt.gz");
    gzip(&gz, &text);
    assert!(fs::metadata(&gz).expect("size").len() < (1 << 20));
    assert!(
        message(parse_input_file(&gz, 1))
            .contains("more than 16777216 bytes of barcode validation messages")
    );
    let repeats = MAX_MESSAGE_BYTES / 40 + 1;
    let mut text = String::from("barcode\n");
    text.push_str(&"ACGT\n".repeat(repeats));
    let plain = file(&dir, "repeats.txt", &text);
    assert!(
        message(parse_input_file(&plain, 1))
            .contains("more than 16777216 bytes of barcode validation messages")
    );
    let small = file(&dir, "small.txt", "barcode\nACGT\nACGT\n");
    let (kept, messages) = parse_input_file(&small, 1).expect("two rows");
    assert_eq!(kept.len(), 1);
    assert_eq!(messages.len(), 1);
}

/// `BarcodeFileReader`: space and tab split, an empty field, `#` and empty
/// lines skipped, gzip by name.
#[test]
fn barcode_file_fields() {
    let dir = scratch("barcode_file");
    let text = "# written by hand\nACGT Y ACGT 0 1\n\nACGA\tN\t\t8\t0\nACGT\tY\tacgt\t1\t2\nTTTT\ty\tTTTT\t0\t1\n";
    let plain = file(&dir, "s_1_1101_barcode.txt", text);
    let gz = dir.join("s_1_1102_barcode.txt.gz");
    gzip(&gz, text);
    for path in [&plain, &gz] {
        let mut reader = BarcodeFileReader::open(path, 100).expect("open");
        let mut got = Vec::new();
        while let Some(barcode) = reader.next_barcode().expect("line") {
            got.push(barcode);
        }
        assert_eq!(
            got,
            [Some("ACGT".to_owned()), None, Some("acgt".to_owned()), None]
        );
        assert_eq!(reader.lines_read(), 4);
    }
    let longer = file(&dir, "s_1_1103_barcode.txt", "A Y A 0 1\nA Y A 0 1 9\n");
    let mut reader = BarcodeFileReader::open(&longer, 100).expect("open");
    assert!(
        message(reader.next_barcode())
            .contains("Expected a maximum of 5 elements per line:A Y A 0 1 9")
    );
    let one = file(&dir, "s_1_1104_barcode.txt", "ACGT\n");
    let mut reader = BarcodeFileReader::open(&one, 100).expect("open");
    assert!(message(reader.next_barcode()).contains("needs at least 2"));
}

/// R21: a `.bz2` barcode file is refused with a named error.
#[test]
fn barcode_file_bz2_refused() {
    let dir = scratch("bz2");
    let path = file(&dir, "s_1_1101_barcode.txt.bz2", "BZh9");
    assert_eq!(
        message(BarcodeFileReader::open(&path, 10)),
        format!(
            "bammetrics: bzip2 barcode files are not supported: {}",
            path.display()
        )
    );
}

/// R30: lines past the tile's clusters plus one, and a line over 1 MiB.
#[test]
fn barcode_file_caps() {
    let dir = scratch("barcode_caps");
    let three = file(
        &dir,
        "s_1_1101_barcode.txt",
        "A Y A 0 1\nA Y A 0 1\nA Y A 0 1\n",
    );
    let mut reader = BarcodeFileReader::open(&three, 2).expect("open");
    reader.next_barcode().expect("1");
    reader.next_barcode().expect("2");
    assert!(message(reader.next_barcode()).contains("holds more than 2 lines"));
    let exact = file(&dir, "s_1_1102_barcode.txt", "A Y A 0 1\nA Y A 0 1\n");
    let mut reader = BarcodeFileReader::open(&exact, 2).expect("open");
    reader.next_barcode().expect("1");
    reader.next_barcode().expect("2");
    assert_eq!(reader.next_barcode().expect("end"), None);
    let long = file(
        &dir,
        "s_1_1103_barcode.txt",
        &format!("A Y {} 0 1\n", "A".repeat(MAX_LINE_BYTES)),
    );
    let mut reader = BarcodeFileReader::open(&long, 2).expect("open");
    assert!(message(reader.next_barcode()).contains("a line is longer than"));
}

/// R22: `assertMinimumQualities` names the qualities seen, 0 before 1,
/// times the lane's multiplier.
#[test]
fn low_quality_tally_text() {
    let tally = LowQualityTally::new();
    assert!(tally.check(1).is_ok());
    tally.add([2, 1]);
    assert_eq!(
        message(tally.check(1)),
        "Found BCL qualities that fell beneath minimum threshold of 2: quality 0 observed 2 times; quality 1 observed 1 times."
    );
    assert_eq!(
        message(tally.check(3)),
        "Found BCL qualities that fell beneath minimum threshold of 2: quality 0 observed 6 times; quality 1 observed 3 times."
    );
    let only_one = LowQualityTally::new();
    only_one.add([0, 4]);
    assert_eq!(
        message(only_one.check(1)),
        "Found BCL qualities that fell beneath minimum threshold of 2: quality 1 observed 4 times."
    );
}
