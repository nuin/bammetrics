//! CRAM through the validator against Picard 3.5.0's reports of the W31
//! corpus (`tests/data/validate_sam/w31`, `expected/`), and the CRAM forms the
//! corpus holds no Picard run for: CRAM 2.1 (a departure), a header that
//! repeats an `@RG` ID, another file definition version, the index sniff.

use std::path::{Path, PathBuf};

use super::super::run_cli;
use super::super::tests::{assert_corpus, corpus};
use super::{CramIndex, check_crai, find_index, open_index};

fn run(args: &[String]) -> (i32, String, String) {
    let mut stdout = Vec::new();
    let mut stderr = Vec::new();
    let status = run_cli(args, &mut stdout, &mut stderr, "validate_sam: ");
    (
        status,
        String::from_utf8(stdout).expect("UTF-8 output"),
        String::from_utf8(stderr).expect("UTF-8 errors"),
    )
}

fn arg(key: &str, path: &Path) -> String {
    format!("{key}={}", path.display())
}

fn w31(case: &str) -> PathBuf {
    corpus().join("w31").join(case)
}

/// A scratch directory of its own, removed when dropped.
struct Scratch(PathBuf);

impl Scratch {
    fn new(test: &str) -> Self {
        let dir = std::env::temp_dir().join(format!(
            "bammetrics-validate-sam-cram-{}-{test}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("scratch directory");
        Scratch(dir)
    }

    fn file(&self, name: &str, bytes: &[u8]) -> PathBuf {
        let path = self.0.join(name);
        std::fs::write(&path, bytes).expect("scratch file");
        path
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

#[test]
fn clean_cases() {
    assert_corpus(&[
        "c_ok",
        "c_31",
        "c_named_bam",
        "c_unmapped_mapq",
        "c_unpaired_mate",
        "c_crai_ok",
        "c_crai_cut",
        "c_ok@vi_false",
    ]);
}

#[test]
fn reachable_rules() {
    assert_corpus(&[
        "c_rg_notfound",
        "c_rg_missing",
        "c_no_rg_header",
        "c_tag_large",
        "c_cg",
        "c_e2_len",
        "c_qual_star",
        "c_mate_start",
        "c_mate_start_detached",
        "c_nm",
        "c_nm_store",
        "c_nm@bis",
    ]);
}

#[test]
fn nm_restore_condition() {
    // No reference bases in the slice (`no_ref=1`): the record without NM
    // keeps none, with and without R. Embedded bases: NM restored, so no
    // MISSING_TAG_NM even without R.
    assert_corpus(&[
        "c_nm_no_ref",
        "c_nm_no_ref@noref",
        "c_nm_embed_ref",
        "c_nm_embed_ref@noref",
    ]);
}

#[test]
fn header_codec_no_file_slot() {
    assert_corpus(&["c_header_err"]);
}

#[test]
fn crashes() {
    assert_corpus(&[
        "c_ok@noref",
        "c_md5",
        "c_cut",
        "c_flip",
        "c_no_eof",
        "c_order",
        "c_order@smv",
    ]);
}

#[test]
fn index_at_open() {
    assert_corpus(&[
        "c_ok_crai_bad",
        "c_xcrai_bad",
        "c_bai_beside",
        "c_crai_gz_garbage",
    ]);
}

#[test]
fn cram_21_refused() {
    // R39, owner question 1: htsjdk reads CRAM 2.1, noodles does not.
    let input = w31("c_21").join("x.cram");
    let reference = corpus().join("w31/ref.fa");
    let report = Scratch::new("cram_21");
    let output = report.0.join("r.txt");
    let (status, out, err) = run(&[arg("I", &input), arg("R", &reference), arg("O", &output)]);
    assert_eq!((status, out.as_str()), (1, ""), "{err}");
    assert_eq!(
        err,
        format!(
            "validate_sam: ValidateSamFile reads CRAM 3.0 and 3.1: {} is CRAM 2.1\n",
            input.display()
        )
    );
    assert!(!output.exists());
}

#[test]
fn other_version_crashes() {
    // CramIO: `CRAM version 4.0 is not supported`, at open: exit -1, empty.
    let scratch = Scratch::new("version");
    for (name, bytes) in [
        ("v40.cram", &b"CRAM\x04\x00rest"[..]),
        ("v32.cram", b"CRAM\x03\x02rest"),
        ("v10.cram", b"CRAM\x01\x00rest"),
    ] {
        let cram = scratch.file(name, bytes);
        let (status, out, err) = run(&[arg("I", &cram)]);
        assert_eq!((status, out.as_str()), (255, ""), "{name}");
        assert!(err.contains("is not supported"), "{name}: {err}");
    }
}

/// The CRAM of `c_ok` with its header text replaced by `text`, written by
/// the noodles writer pieces `cram.rs` tests use.
fn cram_with_header(text: &str) -> Vec<u8> {
    use noodles::cram::io::writer::raw;
    let mut bytes = Vec::new();
    raw::write_file_definition(&mut bytes, &raw::Options::gzip(5)).expect("definition");
    raw::write_header_text(&mut bytes, text.as_bytes()).expect("header");
    raw::write_eof(&mut bytes).expect("eof");
    bytes
}

#[test]
fn duplicate_rg_refused() {
    // R39, owner question 2: a repeated `@RG` ID cannot sit in the decoder's
    // header; htsjdk keeps both lines.
    let scratch = Scratch::new("dup_rg");
    let cram = scratch.file(
        "x.cram",
        &cram_with_header(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n\
             @RG\tID:rg1\tSM:a\n@RG\tID:rg1\tSM:b\n",
        ),
    );
    let (status, out, err) = run(&[arg("I", &cram)]);
    assert_eq!((status, out.as_str()), (1, ""), "{err}");
    assert_eq!(
        err,
        "validate_sam: ValidateSamFile cannot decode a CRAM whose header repeats @RG ID rg1\n"
    );
}

#[test]
fn header_only_cram_is_validated() {
    // No container after the header: the header rules, then `No errors
    // found` or the read group line.
    let scratch = Scratch::new("header_only");
    let cram = scratch.file(
        "x.cram",
        &cram_with_header("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n"),
    );
    let (status, out, err) = run(&[arg("I", &cram)]);
    assert_eq!(
        (status, out.as_str()),
        (3, "ERROR::MISSING_READ_GROUP:Read groups is empty\n"),
        "{err}"
    );
}

#[test]
fn index_lookup_follows_sam_files() {
    // `SamFiles.lookForIndex`: `x.crai`, `x.cram.crai`, then `x.cram.bai`,
    // `x.cram.csi`; a CRAM named `.bam` looks for the BAM names.
    let scratch = Scratch::new("lookup");
    let cram = scratch.file("x.cram", b"CRAM");
    assert_eq!(find_index(&cram), None);
    let csi = scratch.file("x.cram.csi", b"");
    assert_eq!(find_index(&cram), Some(csi));
    let bai = scratch.file("x.cram.bai", b"");
    assert_eq!(find_index(&cram), Some(bai));
    let long = scratch.file("x.cram.crai", b"");
    assert_eq!(find_index(&cram), Some(long));
    let short = scratch.file("x.crai", b"");
    assert_eq!(find_index(&cram), Some(short));
    let named_bam = scratch.file("y.bam", b"CRAM");
    let ybai = scratch.file("y.bai", b"");
    assert_eq!(find_index(&named_bam), Some(ybai));
    let sam = scratch.file("z.sam", b"@HD\n");
    scratch.file("z.bai", b"");
    assert_eq!(find_index(&sam), None);
    let zcsi = scratch.file("z.sam.csi", b"");
    assert_eq!(find_index(&sam), Some(zcsi));
}

#[test]
fn index_sniffed_by_its_bytes() {
    let scratch = Scratch::new("sniff");
    let cram = scratch.file("x.cram", b"CRAM");
    let sequences = [("chr1".to_owned(), 60_000)];
    let open = |bytes: &[u8]| {
        std::fs::write(scratch.0.join("x.cram.bai"), bytes).expect("index");
        open_index(&cram, &sequences)
    };
    // No index.
    assert!(matches!(open_index(&cram, &sequences), Ok(CramIndex::None)));
    // `BAI\1` and a reference count: kept, its body never read.
    assert!(matches!(open(b"BAI\x01\x05\0\0\0"), Ok(CramIndex::Bai)));
    // Fewer than 8 bytes: `getNumberOfReferences` reads past the end.
    assert!(open(b"BAI\x01\x05").is_err());
    // A count below -1: `new long[n + 1]`.
    assert!(open(b"BAI\x01\xfe\xff\xff\xff").is_err());
    // A raw `CSI\1`: `verifyIndexMagicNumber` wants the BAI magic.
    let err = open(b"CSI\x01\0\0\0\0").expect_err("raw CSI");
    assert!(
        err.message.contains("Invalid file header in BAM index"),
        "{}",
        err.message
    );
    // Anything else.
    let err = open(b"garbage").expect_err("garbage");
    assert_eq!(err.message, "CRAM index must be a BAI or CRAI stream");
    // gzip text: a CRAI.
    let mut gz = Vec::new();
    crate::bgzf_copy::write_blocks(&mut gz, b"0\t1\t100\t495\t170\t294\n", 6).expect("gzip");
    assert!(matches!(open(&gz), Ok(CramIndex::Crai(entries)) if entries.len() == 1));
}

#[test]
fn crai_conversion_refusals() {
    let sequences = [("chr1".to_owned(), 60_000), ("chr2".to_owned(), 60_000)];
    let check = |text: &str| check_crai(text, &sequences).err();
    assert_eq!(check("0\t1\t59900\t495\t170\t294\n"), None);
    assert_eq!(check(""), None);
    assert_eq!(
        check("0\t1\tx\ny\n").as_deref(),
        Some("Malformed CRAI index entry: expecting 6 columns but got 3")
    );
    // Java's split drops trailing empty fields.
    assert_eq!(
        check("0\t1\t2\t3\t4\t5\t\t\n").as_deref(),
        None,
        "trailing tabs"
    );
    assert!(check("0\t1\t2\t3\t4\tfive\n").unwrap().contains("five"));
    assert_eq!(
        check("-2\t0\t0\t1\t2\t3\n").as_deref(),
        Some("Attempt to create BAI entry from a multi ref context")
    );
    assert_eq!(
        check("-3\t0\t0\t1\t2\t3\n").as_deref(),
        Some("Invalid reference sequence ID: -3")
    );
    // Unmapped slices: start 0 or -1, span 0 or 1, else refused.
    assert_eq!(check("-1\t0\t0\t1\t2\t3\n"), None);
    assert_eq!(check("-1\t-1\t1\t1\t2\t3\n"), None);
    assert_eq!(
        check("-1\t5\t0\t1\t2\t3\n").as_deref(),
        Some(
            "Attempt to create a bai entry for an unmapped slice with unexpected alignment \
             start (5) or span (0) values"
        )
    );
    // A bin past the contig's bins, a linear window past the array.
    assert!(check("0\t70000000\t10\t1\t2\t3\n").is_some());
    assert!(check("5\t600000000\t10\t1\t2\t3\n").is_some());
    assert_eq!(check("5\t1\t10\t1\t2\t3\n"), None);
}

#[test]
fn a_cut_crai_loses_the_read_that_throws() {
    // The 16 characters zlib gives for half of `c_crai_ok`'s CRAI never
    // reach the `Scanner`: its first read asks for 1024.
    assert_eq!(super::scanner_read("0\t1\t59900\t495\t17"), "");
    // 1500 characters: the first read of 1024 arrives, its last line cut;
    // the next asks for 1020 and throws.
    let text = "123456789\n".repeat(150);
    assert_eq!(super::scanner_read(&text), &text[..1024]);
    // A line longer than the buffer doubles it (1024, 2048, 4096); once the
    // first line is consumed the buffer is compacted and the 3001 characters
    // of room arrive; the next read, 4096, throws.
    let long = format!("{}\n{}", "x".repeat(3000), "y".repeat(5000));
    assert_eq!(super::scanner_read(&long).len(), 7097);
}

#[test]
fn a_cut_crai_counts_characters_not_bytes() {
    // Two-byte characters: the first read of 1024 characters ends at the
    // byte offset of character 1024, a carriage return before a line feed
    // ends one line.
    let text = "1234567\u{e9}\r\n".repeat(150);
    let cut = text.char_indices().nth(1024).expect("char").0;
    assert_eq!(super::scanner_read(&text), &text[..cut]);
}

#[test]
fn a_crai_past_the_cap_crashes_at_open() {
    let mut gz = Vec::new();
    crate::bgzf_copy::write_blocks(&mut gz, &[b'0'; 5000], 6).expect("gzip");
    let read = |cap| super::read_crai_capped(gz.clone(), std::io::empty(), cap);
    // A bomb past the cap: the open throws (exit 255), nothing more is held.
    let err = read(4999).expect_err("past the cap");
    assert_eq!(
        err.message,
        "the CRAI index is longer than 4999 bytes inflated"
    );
    assert!(!err.in_loop);
    // At the cap: read whole.
    assert_eq!(read(5000).expect("at the cap").len(), 5000);
    // The real cap is the BAM index's.
    assert_eq!(super::super::super::bai::MAX_INDEX_BYTES, 1 << 30);
}
