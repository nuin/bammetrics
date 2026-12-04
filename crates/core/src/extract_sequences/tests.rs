use std::path::{Path, PathBuf};

use super::*;
use crate::indexed_fasta::testing::{scratch, write_fasta};

const C1: &[u8] = b"ACGTNNacgtRYKMGGTACCA";
const C2: &[u8] = b"TTTTGGGGCCCCAAAA";
const HEADER: &str = "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:21\n@SQ\tSN:c2\tLN:16\n";

fn setup(name: &str) -> (PathBuf, PathBuf) {
    let dir = scratch(name);
    let fasta = write_fasta(&dir, "a.fa", &[("c1", C1), ("c2", C2)], 10, "\n");
    (dir, fasta)
}

fn run(dir: &Path, fasta: &Path, list: &str, extra: &[&str]) -> Result<String> {
    let il = dir.join("l.interval_list");
    std::fs::write(&il, list).expect("list");
    let out = dir.join("out.fa");
    let mut argv = vec![
        format!("INTERVAL_LIST={}", il.display()),
        format!("R={}", fasta.display()),
        format!("O={}", out.display()),
    ];
    argv.extend(extra.iter().map(|s| (*s).to_owned()));
    TOOL.execute(&argv)?;
    Ok(String::from_utf8(std::fs::read(&out).expect("output")).expect("text"))
}

#[test]
fn intervals_are_written_in_file_order_as_picard_writes_them() {
    let (dir, fasta) = setup("extract-order");
    let list = format!(
        "{HEADER}c2\t5\t12\t-\trev\nc1\t1\t7\t+\tfwd\nc1\t1\t7\t+\tfwd\nc1\t8\t7\t+\tempty\n\
         c1\t21\t21\t-\t.\nc9\t1\t2\t+\tgone\nc1\t5\t14\t+\tname with spaces\n"
    );
    // GGGGCCCC reverse-complemented is GGGGCCCC; case and IUPAC survive.
    assert_eq!(
        run(&dir, &fasta, &list, &["LINE_LENGTH=4"]).expect("runs"),
        ">rev\nGGGG\nCCCC\n>fwd\nACGT\nNNa\n>fwd\nACGT\nNNa\n>empty\n\n>.\nT\n\
         >name with spaces\nNNac\ngtRY\nKM\n"
    );
}

#[test]
fn a_negative_strand_complements_acgt_only_and_keeps_case() {
    let (dir, fasta) = setup("extract-complement");
    let list = format!("{HEADER}c1\t5\t14\t-\tx\n");
    // NNacgtRYKM reversed is MKYRtgcaNN; complementing ACGT only gives MKYRacgtNN.
    assert_eq!(
        run(&dir, &fasta, &list, &["LINE_LENGTH=100"]).expect("runs"),
        ">x\nMKYRacgtNN\n"
    );
}

#[test]
fn line_length_wraps_at_its_absolute_value_and_zero_fails_at_the_second_base() {
    let (dir, fasta) = setup("extract-wrap");
    let list = format!("{HEADER}c2\t1\t16\t+\ta\nc1\t1\t1\t+\tb\n");
    let wide = run(&dir, &fasta, &list, &["LINE_LENGTH=16"]).expect("runs");
    assert_eq!(wide, ">a\nTTTTGGGGCCCCAAAA\n>b\nA\n");
    assert_eq!(
        run(&dir, &fasta, &list, &["LINE_LENGTH=-8"]).expect("runs"),
        ">a\nTTTTGGGG\nCCCCAAAA\n>b\nA\n"
    );
    assert_eq!(
        run(&dir, &fasta, &list, &["LINE_LENGTH=-2147483648"]).expect("runs"),
        wide
    );
    let failure = run(&dir, &fasta, &list, &["LINE_LENGTH=0"]).expect_err("fails");
    assert!(failure.to_string().contains("/ by zero"), "{failure}");
    let one = format!("{HEADER}c1\t1\t1\t+\ta\nc1\t2\t1\t+\tb\n");
    assert_eq!(
        run(&dir, &fasta, &one, &["LINE_LENGTH=0"]).expect("runs"),
        ">a\nA\n>b\n\n"
    );
}

#[test]
fn a_list_dictionary_that_differs_fails_before_the_output_is_made() {
    let (dir, fasta) = setup("extract-dictionary");
    let list = "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:21\nc1\t1\t3\t+\tx\n";
    let failure = run(&dir, &fasta, list, &[]).expect_err("fails").to_string();
    assert!(failure.contains("Sequence dictionary for ("), "{failure}");
    assert!(failure.contains("not the same size (1, 2)"), "{failure}");
    assert!(!dir.join("out.fa").exists());
}

#[test]
fn a_reference_without_a_dictionary_skips_the_comparison() {
    let (dir, fasta) = setup("extract-no-dict");
    std::fs::remove_file(dir.join("a.dict")).expect("dict");
    let list = "@HD\tVN:1.6\n@SQ\tSN:c2\tLN:16\nc2\t1\t4\t+\tx\n";
    assert_eq!(run(&dir, &fasta, list, &[]).expect("runs"), ">x\nTTTT\n");
    let missing = "@HD\tVN:1.6\n@SQ\tSN:zz\tLN:16\nzz\t1\t4\t+\tx\n";
    let failure = run(&dir, &fasta, missing, &[])
        .expect_err("fails")
        .to_string();
    assert!(
        failure.contains("Unable to find entry for contig: zz"),
        "{failure}"
    );
}

#[test]
fn an_interval_past_the_contig_fails_and_leaves_no_file() {
    let (dir, fasta) = setup("extract-past");
    let list = "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:0\n@SQ\tSN:c2\tLN:0\nc1\t20\t23\t+\tx\n";
    let failure = run(&dir, &fasta, list, &[]).expect_err("fails").to_string();
    assert!(
        failure.contains("Query asks for data past end of contig"),
        "{failure}"
    );
    assert!(!dir.join("out.fa").exists());
}

#[test]
fn an_unindexed_reference_fails_at_the_first_interval_only() {
    let (dir, fasta) = setup("extract-unindexed");
    std::fs::remove_file(indexed_fasta::fai_path(&fasta)).expect("fai");
    let empty = HEADER.to_owned();
    assert_eq!(run(&dir, &fasta, &empty, &[]).expect("runs"), "");
    let list = format!("{HEADER}c1\t1\t3\t+\tx\n");
    let failure = run(&dir, &fasta, &list, &[])
        .expect_err("fails")
        .to_string();
    assert!(
        failure.contains("Index does not appear to exist"),
        "{failure}"
    );
}

#[test]
fn bytes_above_0x7f_come_out_as_three_utf8_bytes() {
    let dir = scratch("extract-high");
    let fasta = write_fasta(&dir, "a.fa", &[("c1", b"AC\xe9T")], 10, "\n");
    let il = dir.join("l.interval_list");
    std::fs::write(
        &il,
        "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:4\nc1\t1\t4\t+\tna\u{ef}ve\n",
    )
    .expect("list");
    let out = dir.join("out.fa");
    TOOL.execute(&[
        format!("INTERVAL_LIST={}", il.display()),
        format!("R={}", fasta.display()),
        format!("O={}", out.display()),
    ])
    .expect("runs");
    assert_eq!(
        std::fs::read(&out).expect("output"),
        b">na\xc3\xafve\nAC\xef\xbf\xa9T\n"
    );
}

#[test]
fn the_output_may_not_be_an_input() {
    let (dir, fasta) = setup("extract-same");
    let il = dir.join("l.interval_list");
    std::fs::write(&il, format!("{HEADER}c1\t1\t3\t+\tx\n")).expect("list");
    let failure = TOOL
        .execute(&[
            format!("INTERVAL_LIST={}", il.display()),
            format!("R={}", fasta.display()),
            format!("O={}", il.display()),
        ])
        .expect_err("refused")
        .to_string();
    assert!(failure.contains("is an input"), "{failure}");
    assert!(
        std::fs::read_to_string(&il)
            .expect("list")
            .starts_with("@HD")
    );
}

#[test]
fn a_long_negative_interval_is_read_in_pieces() {
    let dir = scratch("extract-long");
    let n = indexed_fasta::CHUNK * 2 + 777;
    let bases: Vec<u8> = (0..n).map(|i| b"ACGTNacgtR"[i * 7 % 10]).collect();
    let fasta = write_fasta(&dir, "a.fa", &[("c1", &bases)], 60, "\n");
    let list = format!("@HD\tVN:1.6\n@SQ\tSN:c1\tLN:{n}\nc1\t1\t{n}\t-\tx\n");
    let got = run(&dir, &fasta, &list, &["LINE_LENGTH=100000"]).expect("runs");
    let want: String = crate::sequence::reverse_complement(&bases)
        .chunks(100_000)
        .map(|c| String::from_utf8(c.to_vec()).expect("ascii"))
        .collect::<Vec<_>>()
        .join("\n");
    assert_eq!(got, format!(">x\n{want}\n"));
}
