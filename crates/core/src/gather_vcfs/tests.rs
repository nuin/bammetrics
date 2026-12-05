use std::os::unix::fs::DirBuilderExt;

use super::*;
use crate::bgzf_copy::{EOF_BLOCK, write_blocks};

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-gather-vcfs-{name}-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::DirBuilder::new()
        .mode(0o700)
        .create(&dir)
        .expect("scratch dir");
    dir
}

const CONTIGS: &str = "##contig=<ID=c1,length=5000>\n##contig=<ID=c2,length=3000>\n";
const KEYS: &str = "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
                    ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n";

fn header(contigs: &str, extra: &str, samples: &[&str]) -> String {
    format!(
        "##fileformat=VCFv4.2\n{contigs}{KEYS}{extra}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\t\
         INFO\tFORMAT\t{}\n",
        samples.join("\t")
    )
}

fn record(contig: &str, pos: u32) -> String {
    format!("{contig}\t{pos}\t.\tA\tC\t30\tPASS\tDP=3\tGT\t0/1\n")
}

fn records(contig: &str, positions: &[u32]) -> String {
    positions.iter().map(|&p| record(contig, p)).collect()
}

/// A plain VCF of `text`.
fn plain(dir: &Path, name: &str, text: &str) -> PathBuf {
    let path = dir.join(name);
    std::fs::write(&path, text).expect("vcf");
    path
}

/// A BGZF VCF: the header in one block, the records in the next, as
/// bgzip writes small files, then the end-of-file block.
fn bgzf(dir: &Path, name: &str, head: &str, body: &str) -> PathBuf {
    let mut bytes = Vec::new();
    write_blocks(&mut bytes, head.as_bytes(), 5).expect("header block");
    write_blocks(&mut bytes, body.as_bytes(), 5).expect("record block");
    bytes.extend_from_slice(&EOF_BLOCK);
    let path = dir.join(name);
    std::fs::write(&path, bytes).expect("vcf.gz");
    path
}

fn run(args: &[String]) -> Result<ToolOutput> {
    let inv = TOOL.parse(args)?;
    (TOOL.run)(&inv)
}

fn args(inputs: &[&Path], output: &Path, more: &[&str]) -> Vec<String> {
    let mut args: Vec<String> = inputs
        .iter()
        .map(|i| format!("I={}", i.display()))
        .collect();
    args.push(format!("O={}", output.display()));
    args.extend(more.iter().map(|s| (*s).to_owned()));
    args
}

fn text_of(path: &Path) -> String {
    let bytes = std::fs::read(path).expect("read");
    if bytes.starts_with(&[0x1f, 0x8b]) {
        let mut text = String::new();
        std::io::Read::read_to_string(
            &mut crate::gzip::GzipReader::new(std::io::BufReader::new(&bytes[..])),
            &mut text,
        )
        .expect("inflate");
        text
    } else {
        String::from_utf8(bytes).expect("utf-8")
    }
}

fn body(text: &str) -> Vec<&str> {
    text.lines().filter(|l| !l.starts_with('#')).collect()
}

#[test]
fn names_are_block_compressed_as_htsjdk_tells_them() {
    for name in ["a.vcf.gz", "a.VCF.GZ", "a.bgz", "a.vcf.bgzf", "a.gzip"] {
        assert!(block_compressed_name(Path::new(name)), "{name}");
    }
    for name in ["a.vcf", "a.bcf", "a.gz.txt", "a"] {
        assert!(!block_compressed_name(Path::new(name)), "{name}");
    }
}

#[test]
fn lists_unroll_with_the_vcf_extensions() {
    let dir = scratch("unroll");
    let a = plain(&dir, "a.vcf", "");
    let list = plain(
        &dir,
        "inputs.list",
        &format!(
            "{}\n\n  {}  \n",
            dir.join("b.vcf.gz").display(),
            a.display()
        ),
    );
    let given = vec![
        dir.join("c.vcf.bgz").display().to_string(),
        list.display().to_string(),
    ];
    let (inputs, lists) =
        crate::gather_bam_files::unroll_with(&given, &EXTENSIONS).expect("unroll");
    assert_eq!(
        inputs,
        [dir.join("c.vcf.bgz"), dir.join("b.vcf.gz"), a.clone()]
    );
    assert_eq!(lists, [list]);
    std::fs::remove_dir_all(&dir).expect("scratch");
}

#[test]
fn plain_inputs_gather_under_the_first_header() {
    let dir = scratch("plain");
    let a = plain(
        &dir,
        "a.vcf",
        &(header(CONTIGS, "", &["S1"]) + &records("c1", &[5, 9])),
    );
    let b = plain(
        &dir,
        "b.vcf",
        &(header(CONTIGS, "", &["S1"]) + &records("c2", &[3])),
    );
    let out = dir.join("out.vcf");
    run(&args(&[&a, &b], &out, &["COMMENT=b", "COMMENT=a"])).expect("gather");
    let text = text_of(&out);
    let expected = records("c1", &[5, 9]) + &records("c2", &[3]);
    assert_eq!(body(&text), body(&expected));
    // One comment line: the first value given.
    let comments: Vec<&str> = text
        .lines()
        .filter(|l| l.starts_with("##GatherVcfs.comment"))
        .collect();
    assert_eq!(comments, ["##GatherVcfs.comment=b"]);
    // CREATE_INDEX defaults to true: the .idx of a plain VCF.
    assert!(dir.join("out.vcf.idx").exists());
    // A first header that holds the comment keeps it.
    let c = plain(
        &dir,
        "c.vcf",
        &(header(CONTIGS, "##GatherVcfs.comment=old\n", &["S1"]) + &records("c1", &[5])),
    );
    let again = dir.join("again.vcf.gz");
    run(&args(&[&c, &b], &again, &["COMMENT=new"])).expect("gather");
    let text = text_of(&again);
    assert!(text.contains("##GatherVcfs.comment=old\n"), "{text}");
    assert!(!text.contains("comment=new"), "{text}");
    assert!(dir.join("again.vcf.gz.tbi").exists());
    std::fs::remove_dir_all(&dir).expect("scratch");
}

#[test]
fn reorder_sorts_by_first_record_and_puts_empty_files_last() {
    let dir = scratch("reorder");
    let a = plain(
        &dir,
        "a.vcf",
        &(header(CONTIGS, "", &["S1"]) + &records("c1", &[5])),
    );
    let b = plain(
        &dir,
        "b.vcf",
        &(header(CONTIGS, "", &["S1"]) + &records("c2", &[3])),
    );
    let e = plain(&dir, "e.vcf", &header(CONTIGS, "", &["S1"]));
    let out = dir.join("out.vcf");
    assert!(run(&args(&[&b, &a], &out, &[])).is_err());
    assert!(!out.exists());
    run(&args(&[&e, &b, &a], &out, &["RI=true"])).expect("gather");
    let text = text_of(&out);
    let contigs: Vec<&str> = body(&text).iter().map(|l| &l[..2]).collect();
    assert_eq!(contigs, ["c1", "c2"]);
    std::fs::remove_dir_all(&dir).expect("scratch");
}

#[test]
fn checks_fail_as_picard_fails_and_keep_an_earlier_output() {
    let dir = scratch("checks");
    let a = plain(
        &dir,
        "a.vcf",
        &(header(CONTIGS, "", &["S1"]) + &records("c1", &[5, 9])),
    );
    let late = plain(
        &dir,
        "late.vcf",
        &(header(CONTIGS, "", &["S1"]) + &records("c1", &[7])),
    );
    let other = plain(
        &dir,
        "other.vcf",
        &(header(CONTIGS, "", &["S2"]) + &records("c2", &[3])),
    );
    let swapped = plain(
        &dir,
        "swapped.vcf",
        &(header(CONTIGS, "", &["S2", "S1"]) + &records("c2", &[3])),
    );
    let twin = plain(
        &dir,
        "twin.vcf",
        &(header(CONTIGS, "", &["S1", "S2"]) + &records("c2", &[3])),
    );
    let long = plain(
        &dir,
        "long.vcf",
        &(header(
            "##contig=<ID=c1,length=5000>\n##contig=<ID=c2,length=3001>\n",
            "",
            &["S1"],
        ) + &records("c2", &[3])),
    );
    let bare = plain(
        &dir,
        "bare.vcf",
        &(header("", "", &["S1"]) + &records("c1", &[5])),
    );
    let extra = plain(
        &dir,
        "extra.vcf",
        &(header(
            CONTIGS,
            "##INFO=<ID=XX,Number=1,Type=Integer,Description=\"x\">\n",
            &["S1"],
        ) + "c2\t3\t.\tA\tC\t30\tPASS\tDP=3;XX=1\tGT\t0/1\n"),
    );
    let out = dir.join("out.vcf");
    std::fs::write(&out, "earlier").expect("earlier");
    let cases: Vec<(Vec<&Path>, &[&str], &str)> = vec![
        // The last record of a.vcf is after the first of late.vcf.
        (vec![&a, &late], &[], "but last variant in earlier file"),
        (
            vec![&a, &a],
            &[],
            "is not after first record in previous file",
        ),
        (vec![&twin, &swapped], &[], "identical sample lists"),
        (vec![&a, &other], &[], "Samples unique to first file: [S1]"),
        (vec![&a, &long], &[], "SAM dictionaries are not the same"),
        (vec![&bare, &a], &[], "must contain ##contig lines"),
        (vec![&bare, &a], &["CREATE_INDEX=false"], "##contig"),
        (vec![&a, &extra], &[], "isn't defined in the VCFHeader"),
    ];
    for (inputs, more, expected) in cases {
        let error = run(&args(&inputs, &out, more))
            .expect_err("fails")
            .to_string();
        assert!(error.contains(expected), "{inputs:?}: {error}");
        assert_eq!(std::fs::read(&out).expect("kept"), b"earlier");
        assert!(!dir.join("out.vcf.idx").exists());
    }
    // First records out of order fail before the gather.
    let message = run(&args(&[&late, &a], &out, &[]))
        .expect_err("order")
        .to_string();
    assert!(
        message.contains("is not after first record in previous file"),
        "{message}"
    );
    // A missing length is 0 and matches any length.
    let nolength = plain(
        &dir,
        "nolength.vcf",
        &(header(
            "##contig=<ID=c1,length=5000>\n##contig=<ID=c2>\n",
            "",
            &["S1"],
        ) + &records("c2", &[3])),
    );
    run(&args(&[&a, &nolength], &out, &[])).expect("lengths of 0 match");
    std::fs::remove_dir_all(&dir).expect("scratch");
}

#[test]
fn outputs_that_name_an_input_or_a_bcf_are_refused() {
    let dir = scratch("refused");
    let a = plain(
        &dir,
        "a.vcf",
        &(header(CONTIGS, "", &["S1"]) + &records("c1", &[5])),
    );
    let before = std::fs::read(&a).expect("a");
    let error = run(&args(&[&a], &a, &[])).expect_err("input").to_string();
    assert!(error.contains("is an input"), "{error}");
    assert_eq!(std::fs::read(&a).expect("a"), before);
    // An empty file named `.bcf` is read as text (by its bytes) and fails.
    let bcf = plain(&dir, "b.bcf", "");
    assert!(run(&args(&[&a, &bcf], &dir.join("o.vcf"), &[])).is_err());
    assert!(!dir.join("o.vcf").exists());
    let error = run(&args(&[&a], &dir.join("o.txt"), &[]))
        .expect_err("txt")
        .to_string();
    assert!(error.contains("Output format type is not set"), "{error}");
    assert!(!dir.join("o.txt").exists());
    std::fs::remove_dir_all(&dir).expect("scratch");
}

#[test]
fn block_compressed_names_copy_blocks() {
    let dir = scratch("blocks");
    let head = header(CONTIGS, "", &["S1"]);
    let a = bgzf(&dir, "a.vcf.gz", &head, &records("c1", &[5, 9]));
    let e = bgzf(&dir, "e.vcf.gz", &head, "");
    let b = bgzf(&dir, "b.vcf.gz", &head, &records("c2", &[3]));
    let out = dir.join("out.vcf.gz");
    run(&args(&[&a, &e, &b], &out, &["COMMENT=ignored"])).expect("gather");
    let bytes = std::fs::read(&out).expect("out");
    let first = std::fs::read(&a).expect("a");
    // The first file whole but its terminator, then the data of the others,
    // one terminator; the header as written, no comment, no index.
    assert!(bytes.starts_with(&first[..first.len() - EOF_BLOCK.len()]));
    assert!(bytes.ends_with(&EOF_BLOCK));
    assert_eq!(
        text_of(&out),
        head.clone() + &records("c1", &[5, 9]) + &records("c2", &[3])
    );
    assert!(!dir.join("out.vcf.gz.tbi").exists());
    // Overlap is not checked: c1:7 after c1:9 gathers, where the
    // conventional gather fails.
    let late = bgzf(&dir, "late.vcf.gz", &head, &records("c1", &[7]));
    let overlap = dir.join("overlap.vcf.gz");
    run(&args(&[&a, &late], &overlap, &[])).expect("overlap");
    assert_eq!(body(&text_of(&overlap)).len(), 3);
    assert!(run(&args(&[&a, &late], &dir.join("overlap.vcf"), &[])).is_err());
    // A cut input fails and leaves no output.
    let cut = dir.join("cut.vcf.gz");
    let bytes = std::fs::read(&b).expect("b");
    std::fs::write(&cut, &bytes[..bytes.len() - 10]).expect("cut");
    let failed = dir.join("failed.vcf.gz");
    let error = run(&args(&[&a, &cut], &failed, &[]))
        .expect_err("cut")
        .to_string();
    assert!(error.contains("valid GZIP block"), "{error}");
    assert!(!failed.exists());
    // A plain input with a .vcf.gz output gathers record by record, with
    // a .tbi.
    let p = plain(&dir, "p.vcf", &(head.clone() + &records("c2", &[3])));
    let mixed = dir.join("mixed.vcf.gz");
    run(&args(&[&a, &p], &mixed, &[])).expect("mixed");
    assert!(dir.join("mixed.vcf.gz.tbi").exists());
    std::fs::remove_dir_all(&dir).expect("scratch");
}
