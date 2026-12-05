use std::path::{Path, PathBuf};

use super::*;
use crate::indexed_fasta::testing::{scratch, write_fasta};

fn put(dir: &Path, name: &str, bytes: &[u8]) -> PathBuf {
    let path = dir.join(name);
    std::fs::write(&path, bytes).expect("input");
    path
}

fn run_on(input: &Path, dir: &Path, extra: &[&str]) -> Result<Vec<u8>> {
    let output = dir.join("out.fa");
    let mut argv = vec![
        format!("I={}", input.display()),
        format!("O={}", output.display()),
    ];
    argv.extend(extra.iter().map(|s| (*s).to_owned()));
    TOOL.execute(&argv)?;
    Ok(std::fs::read(&output).expect("output"))
}

fn text(bytes: Vec<u8>) -> String {
    String::from_utf8(bytes).expect("UTF-8")
}

#[test]
fn lines_wrap_at_line_length_and_a_multiple_gets_no_blank_line() {
    let dir = scratch("nf-wrap");
    let input = put(&dir, "a.fa", b">a d\nACGTACGTAC\n>b\nACGTACGT\n>c\nA\n");
    assert_eq!(
        text(run_on(&input, &dir, &["LINE_LENGTH=4"]).unwrap()),
        ">a d\nACGT\nACGT\nAC\n>b\nACGT\nACGT\n>c\nA\n"
    );
    assert_eq!(
        text(run_on(&input, &dir, &["LINE_LENGTH=-4"]).unwrap()),
        ">a d\nACGT\nACGT\nAC\n>b\nACGT\nACGT\n>c\nA\n"
    );
    assert_eq!(
        text(run_on(&input, &dir, &[]).unwrap()),
        ">a d\nACGTACGTAC\n>b\nACGTACGT\n>c\nA\n"
    );
}

#[test]
fn line_length_zero_fails_at_the_second_base_and_leaves_no_file() {
    let dir = scratch("nf-zero");
    let input = put(&dir, "a.fa", b">a\nAC\n");
    let error = run_on(&input, &dir, &["LINE_LENGTH=0"]).unwrap_err();
    assert!(error.to_string().contains("/ by zero"), "{error}");
    assert!(!dir.join("out.fa").exists());
    let ones = put(&dir, "b.fa", b">a\nA\n>b\nC\n");
    assert_eq!(
        text(run_on(&ones, &dir, &["LINE_LENGTH=0"]).unwrap()),
        ">a\nA\n>b\nC\n"
    );
}

#[test]
fn case_crlf_cr_blanks_and_empty_sequences() {
    let dir = scratch("nf-shapes");
    let input = put(
        &dir,
        "a.fa",
        b">e1\r\n>x y\r\nacGT\r\nNN \r\n\r\n>e2\r>e3\n\n>z\rAC\rGT",
    );
    assert_eq!(
        text(run_on(&input, &dir, &["LINE_LENGTH=3"]).unwrap()),
        ">e1\n>x y\nacG\nTNN\n>e2\n>e3\n>z\nACG\nT\n"
    );
}

#[test]
fn bytes_above_0x7f_are_written_as_the_jvm_writes_them() {
    let dir = scratch("nf-high");
    let input = put(&dir, "a.fa", b">n\xe9\nA\xe9\x80\xff\n");
    assert_eq!(
        run_on(&input, &dir, &[]).unwrap(),
        b">n\xc3\xa9\nA\xef\xbf\xa9\xef\xbe\x80\xef\xbf\xbf\n"
    );
}

#[test]
fn truncation_reads_the_text_or_the_fai() {
    let dir = scratch("nf-truncate");
    let path = write_fasta(
        &dir,
        "a.fa",
        &[("c1", b"ACGTACGTAC"), ("c2", b"GGGG")],
        4,
        "\n",
    );
    // Text reader: the header lines, cut at whitespace under the option.
    assert_eq!(
        text(run_on(&path, &dir, &["LINE_LENGTH=6"]).unwrap()),
        ">c1 description\nACGTAC\nGTAC\n>c2 description\nGGGG\n"
    );
    // Reader A with the option and no .fai.
    let fai = indexed_fasta::fai_path(&path);
    let kept = std::fs::read(&fai).unwrap();
    std::fs::remove_file(&fai).unwrap();
    let cut = ">c1\nACGTAC\nGTAC\n>c2\nGGGG\n";
    let args = [
        "LINE_LENGTH=6",
        "TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE=true",
    ];
    assert_eq!(text(run_on(&path, &dir, &args).unwrap()), cut);
    // Indexed reader: the .fai's names and sequences.
    std::fs::write(&fai, kept).unwrap();
    assert_eq!(text(run_on(&path, &dir, &args).unwrap()), cut);
    // A .fai with one sequence fewer drops the second sequence; the text
    // reader would write both.
    let one = "c1\t10\t16\t4\t5\n";
    std::fs::write(&fai, one).unwrap();
    let dict = path.with_extension("dict");
    std::fs::write(&dict, "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:10\n").unwrap();
    assert_eq!(
        text(run_on(&path, &dir, &args).unwrap()),
        ">c1\nACGTAC\nGTAC\n"
    );
    // Without the option the text reader meets that one-entry .dict and
    // fails at the second sequence.
    std::fs::remove_file(dir.join("out.fa")).unwrap();
    let error = run_on(&path, &dir, &["LINE_LENGTH=6"]).unwrap_err();
    assert!(
        error.to_string().contains("NullPointerException"),
        "{error}"
    );
}

#[test]
fn a_dictionary_cuts_each_sequence_at_its_length() {
    let dir = scratch("nf-dict");
    let path = put(&dir, "a.fa", b">a\nACGTACGT\n>b\nGGGG\n");
    let dict = |sq: &[(&str, u32)]| {
        let mut text = String::from("@HD\tVN:1.6\n");
        for (name, length) in sq {
            text.push_str(&format!("@SQ\tSN:{name}\tLN:{length}\n"));
        }
        std::fs::write(dir.join("a.dict"), text).unwrap();
    };
    // Longer than the sequences: nothing changes.
    dict(&[("a", 20), ("b", 20)]);
    assert_eq!(
        text(run_on(&path, &dir, &[]).unwrap()),
        ">a\nACGTACGT\n>b\nGGGG\n"
    );
    // Shorter: the rest of the line is skipped and the next line is a
    // header, so the first sequence is cut.
    dict(&[("a", 3), ("b", 4)]);
    assert_eq!(
        text(run_on(&path, &dir, &[]).unwrap()),
        ">a\nACG\n>b\nGGGG\n"
    );
    // Shorter with more data behind it on the next line: a base starts a
    // sequence.
    let two = put(&dir, "b.fa", b">a\nACGT\nACGT\n");
    std::fs::copy(dir.join("a.dict"), dir.join("b.dict")).unwrap();
    dict(&[("a", 2), ("b", 4)]);
    std::fs::copy(dir.join("a.dict"), dir.join("b.dict")).unwrap();
    let error = run_on(&two, &dir, &[]).unwrap_err();
    assert!(
        error.to_string().contains("Expected > but saw chr(65)"),
        "{error}"
    );
    // Fewer entries than sequences.
    dict(&[("a", 8)]);
    std::fs::remove_file(dir.join("out.fa")).unwrap();
    let error = run_on(&path, &dir, &[]).unwrap_err();
    assert!(
        error.to_string().contains("NullPointerException"),
        "{error}"
    );
    assert!(!dir.join("out.fa").exists());
    // A dictionary with no @SQ line counts as none.
    dict(&[]);
    assert_eq!(
        text(run_on(&path, &dir, &[]).unwrap()),
        ">a\nACGTACGT\n>b\nGGGG\n"
    );
}

#[test]
fn messages_are_picards() {
    let dir = scratch("nf-messages");
    let input = put(&dir, "a.fa", b">a\nAC\n");
    let message = |input: &Path, output: &Path| {
        let argv = [
            format!("I={}", input.display()),
            format!("O={}", output.display()),
        ];
        TOOL.execute(&argv).unwrap_err().to_string()
    };
    assert!(
        message(&dir.join("none.fa"), &dir.join("o.fa"))
            .contains("Cannot read non-existent file: file://")
    );
    assert!(
        message(&dir, &dir.join("o.fa")).contains("Cannot read file because it is a directory")
    );
    assert!(message(&input, &dir).contains("Cannot write file because it is a directory"));
    assert!(
        message(&input, &dir.join("no").join("o.fa"))
            .contains("Neither file nor parent directory exist.")
    );
    assert!(message(&input, &input).contains("Input and output cannot be the same file."));
    let odd = put(&dir, "a.xyz", b">a\nAC\n");
    assert!(message(&odd, &dir.join("o.fa")).contains(&format!(
        "File is not a supported reference file type: {}",
        odd.display()
    )));
    let bad = put(&dir, "b.fa", b"AC\n");
    assert!(
        message(&bad, &dir.join("o.fa"))
            .contains("Expected > but saw chr(65) at start of sequence")
    );
    let blank = put(&dir, "c.fa", b">\nAC\n");
    assert!(message(&blank, &dir.join("o.fa")).contains("Missing sequence name in FASTA"));
    // Same file through a hard link: refused by device and inode.
    let link = dir.join("link.fa");
    std::fs::hard_link(&input, &link).unwrap();
    assert!(message(&input, &link).contains("is an input"));
}

#[test]
fn rows_hold_each_sequence() {
    let dir = scratch("nf-rows");
    let input = put(&dir, "a.fa", b">a x\nACG\n>b\n>c\nAC\n");
    let argv = [
        format!("I={}", input.display()),
        format!("O={}", dir.join("o.fa").display()),
    ];
    let (_, result) = TOOL.execute(&argv).unwrap();
    let rows = result.main.expect("rows").rows;
    assert_eq!(rows.len(), 3);
    assert_eq!(rows[1][1], Value::Int(0));
}
