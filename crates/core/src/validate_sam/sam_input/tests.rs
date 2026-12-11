//! SAM text through the validator against Picard 3.5.0's reports of the
//! corpus (`tests/data/validate_sam/expected`), and the input forms the corpus
//! has no Picard run for: BGZF without its end-of-file block, an index beside
//! gzip SAM text.

use std::path::Path;

use super::super::run_cli;
use super::super::tests::{assert_corpus, corpus};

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

fn input(path: &Path) -> String {
    format!("I={}", path.display())
}

/// A scratch directory of its own, removed when dropped.
struct Scratch(std::path::PathBuf);

impl Scratch {
    fn new(test: &str) -> Self {
        let dir = std::env::temp_dir().join(format!(
            "bammetrics-validate-sam-text-{}-{test}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("scratch directory");
        Scratch(dir)
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

#[test]
fn sam_text_only_sites() {
    // The five SAM-text-only sites of W29 (spec-rules 3.10).
    assert_corpus(&[
        "s_mapq_300",
        "s_unknown_rname",
        "s_unknown_rname_second",
        "s_unknown_mate_rname",
        "s_qual_short",
    ]);
}

#[test]
fn fatal_parse_lines_count_without_read_ahead() {
    // `SAMFormatException on record 01`, `21`, `11`; a bad FLAG reads as a
    // flag with no throw.
    assert_corpus(&[
        "s_not_enough_fields_first",
        "s_not_enough_fields_third",
        "s_bad_pos",
        "s_bad_flag",
    ]);
}

#[test]
fn clean_sam_text() {
    // CRLF line ends, no record, a repeated tag (`setAttribute` replaces),
    // a tag of type `q` and an `i` below the `int` range dropped silently.
    assert_corpus(&[
        "s_clean",
        "s_crlf",
        "s_header_only",
        "s_dup_tag",
        "s_bad_tag",
        "s_tag_too_small",
    ]);
}

#[test]
fn header_errors_have_no_file_slot() {
    assert_corpus(&[
        "s_header_errors",
        "s_header_line_numbers",
        "s_header_after_co_errors",
    ]);
    let sam = corpus().join("s_header_errors.sam");
    let (_, out, _) = run(&[input(&sam)]);
    assert!(
        out.starts_with("ERROR::HEADER_TAG_NON_CONFORMING_VALUE:Error parsing"),
        "{out}"
    );
    assert!(!out.contains("File "), "{out}");
}

#[test]
fn dup_pg_crashes_at_open() {
    assert_corpus(&["s_dup_pg"]);
    let (status, out, err) = run(&[input(&corpus().join("s_dup_pg.sam"))]);
    assert_eq!((status, out.as_str()), (255, ""));
    assert!(err.contains("Program record with group id"), "{err}");
}

#[test]
fn record_rules_on_sam_text() {
    assert_corpus(&[
        "s_order_coord",
        "s_order_coord2",
        "s_order_qname",
        "s_e2_u2",
        "s_cg_z",
        "s_cg_b",
        "s_tag_too_large",
        "s_empty_dict_mapped",
        "s_rg_not_found",
        "s_no_nm",
        "s_nm_float",
    ]);
}

#[test]
fn gzip_and_bgzf_same_lines() {
    // The two compressed forms of `s_header_errors`: the same report, and
    // neither has a termination line (gzip is not block compressed, the
    // BGZF one ends in its end-of-file block).
    let plain = run(&[input(&corpus().join("s_header_errors.sam"))]);
    for name in ["s_gz_header_errors.sam.gz", "s_bgzf_header_errors.sam.gz"] {
        let (status, out, _) = run(&[input(&corpus().join(name))]);
        assert_eq!(
            (status, out.as_str()),
            (plain.0, plain.1.as_str()),
            "{name}"
        );
    }
}

#[test]
fn bgzf_sam_missing_eof() {
    let scratch = Scratch::new("bgzf_eof");
    let text = std::fs::read(corpus().join("s_clean.sam")).expect("SAM");
    let mut blocks = Vec::new();
    crate::bgzf_copy::write_blocks(&mut blocks, &text, 6).expect("blocks");
    let sam = scratch.0.join("clean.sam.gz");
    std::fs::write(&sam, &blocks).expect("BGZF SAM");
    let (status, out, _) = run(&[input(&sam)]);
    assert_eq!(status, 1, "{out}");
    let uri = crate::create_sequence_dictionary::file_uri(&sam).expect("URI");
    assert_eq!(
        out,
        format!(
            "WARNING::BAM_FILE_MISSING_TERMINATOR_BLOCK:Read name {uri}, Older BAM file -- \
             does not have terminator block\n"
        )
    );
    blocks.extend_from_slice(&crate::bgzf_copy::EOF_BLOCK);
    std::fs::write(&sam, &blocks).expect("BGZF SAM");
    let (status, out, _) = run(&[input(&sam)]);
    assert_eq!((status, out.as_str()), (0, "No errors found\n"));
}

#[test]
fn sam_index_at_open() {
    // R43: `x.sam.bai` or `x.sam.csi` beside plain SAM text is Picard's
    // `Cannot use index file with textual SAM file` at open; `x.bai` is not
    // looked up.
    assert_corpus(&["s_sambai", "s_samcsi", "s_with_bai", "s_xbai"]);
    let (_, _, err) = run(&[input(&corpus().join("w31/s_sambai/x.sam"))]);
    assert_eq!(
        err,
        "validate_sam: Cannot use index file with textual SAM file\n"
    );
}

#[test]
fn gzip_sam_no_lookup() {
    // gzip and BGZF SAM text open before the index test: an index beside
    // them changes nothing.
    let scratch = Scratch::new("gzip_index");
    let text = b"@HD\tVN:1.6\n@RG\tID:a\tSM:s\tPL:ILLUMINA\n";
    let mut bgzf = Vec::new();
    crate::bgzf_copy::write_blocks(&mut bgzf, text, 6).expect("blocks");
    bgzf.extend_from_slice(&crate::bgzf_copy::EOF_BLOCK);
    let sam = scratch.0.join("x.sam.gz");
    std::fs::write(&sam, &bgzf).expect("BGZF SAM");
    std::fs::write(scratch.0.join("x.sam.gz.bai"), b"garbage").expect("index");
    std::fs::write(scratch.0.join("x.sam.gz.csi"), b"garbage").expect("index");
    let (status, out, err) = run(&[input(&sam)]);
    assert_eq!((status, out.as_str()), (0, "No errors found\n"), "{err}");
    let plain = scratch.0.join("y.sam");
    std::fs::write(&plain, text).expect("SAM");
    let (status, out, _) = run(&[input(&plain)]);
    assert_eq!((status, out.as_str()), (0, "No errors found\n"));
    std::fs::write(scratch.0.join("y.sam.csi"), b"").expect("index");
    let (status, out, _) = run(&[input(&plain)]);
    assert_eq!((status, out.as_str()), (255, ""));
}

#[test]
fn a_cut_gzip_member_ends_with_no_line() {
    // The read of the line after a record fails: no `SAMFormatException`
    // line, exit -1 (Picard's outcome is Task 5's run).
    let (status, out, err) = run(&[input(&corpus().join("s_gz_truncated.sam.gz"))]);
    assert_eq!(status, 255, "{err}");
    assert!(!out.contains("SAMFormatException"), "{out}");
    assert!(err.contains("Unexpected end of"), "{err}");
}
