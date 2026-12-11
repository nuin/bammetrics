use super::*;
use crate::sam_error_metrics::TOOL;
use crate::sam_error_metrics::directive::{DEFAULTS, default_suffixes, parse, parse_all};
use crate::sam_error_metrics::stratify::gc_hundredths;

/// A SAM line with the given bases: MAPQ 60, TLEN 0, qualities `?`.
fn with_seq(
    name: &str,
    flag: u16,
    pos: usize,
    cigar: &str,
    seq: &str,
    mate: (&str, usize),
    tags: &str,
) -> String {
    let mut text = format!(
        "{name}\t{flag}\tc1\t{pos}\t60\t{cigar}\t{}\t{}\t0\t{seq}\t{}",
        mate.0,
        mate.1,
        "?".repeat(seq.len())
    );
    if !tags.is_empty() {
        text.push('\t');
        text.push_str(tags);
    }
    text
}

/// `walk_in` with a reference c1 of the caller's and the context edited.
fn walk_with<A: Aggregate>(
    name: &str,
    c1: Option<&[u8]>,
    lines: &[String],
    aggregations: Vec<A>,
    edit: impl FnOnce(&mut Context),
) -> Result<Vec<A>> {
    let (_dir, fasta) = reference(name, c1);
    let (header, records) = records_in(HEADER_RG, lines);
    let reference = Reference::open(&fasta, &header)?;
    let mut cx = context(&header);
    edit(&mut cx);
    let sink = ErrorSink::new(aggregations, walk_settings(), VcfSkip::None, cx);
    let mut engine = Engine::new(Classic, sink, reference, &header, None, settings(20));
    for record in &records {
        engine.accept(record)?;
    }
    Ok(engine.finish()?.sink.aggregations)
}

fn keys_with(
    name: &str,
    c1: Option<&[u8]>,
    lines: &[String],
    stratifiers: &[Stratifier],
    edit: impl FnOnce(&mut Context),
) -> Vec<(i64, i32, EntryKind, String)> {
    let keys = Keys {
        fold: Fold(stratifiers.to_vec()),
        seen: Vec::new(),
    };
    walk_with(name, c1, lines, vec![keys], edit)
        .expect("walk")
        .remove(0)
        .seen
}

fn one(name: &str, lines: &[String], stratifier: Stratifier) -> Vec<String> {
    texts(&keys(name, lines, &[stratifier]))
        .into_iter()
        .map(str::to_owned)
        .collect()
}

/// The reference of the tests with `N` at position 12 (1-based).
fn n_at_12() -> Vec<u8> {
    let mut bases = contig_bases();
    bases[11] = b'N';
    bases
}

#[test]
fn gc_rounding() {
    let mut bases = vec![b'A'; 200];
    bases[..57].fill(b'C');
    // 57 / 200 * 100 is 28.499999999999996 in `double`.
    assert_eq!(gc_hundredths(&bases), 28);
    let mut one_of = vec![b'A'; 200];
    one_of[0] = b'g';
    assert_eq!(gc_hundredths(&one_of), 1);
    assert_eq!(gc_hundredths(&[]), 0);
    assert_eq!(gc_hundredths(b"GGCCN"), 80);
    assert_eq!(Key::Gc(28).to_string(), "0.28");
    assert_eq!(Key::Gc(1).to_string(), "0.01");
    assert_eq!(Key::Gc(0).to_string(), "0.0");
    assert_eq!(Key::Gc(100).to_string(), "1.0");
    let seen = one(
        "gc-walk",
        &[with_seq("g", 0, 10, "5M", "GGCCA", ("*", 0), "")],
        Stratifier::GcContent,
    );
    assert_eq!(seen, ["0.8"; 5]);
}

#[test]
fn read_base_reverse() {
    let forward = one(
        "rb-f",
        &[with_seq("f", 0, 10, "5M", "ACGTA", ("*", 0), "")],
        Stratifier::ReadBase,
    );
    assert_eq!(forward, ["A", "C", "G", "T", "A"]);
    let reverse = one(
        "rb-r",
        &[with_seq("r", 16, 10, "5M", "ACGTN", ("*", 0), "")],
        Stratifier::ReadBase,
    );
    // Complemented in place; `N` stays.
    assert_eq!(reverse, ["T", "G", "C", "A", "N"]);
    // A deletion at offset -1 has no read base.
    let lead = keys(
        "rb-del",
        &[tagged("d", 0, 10, "3D5M", "")],
        &[Stratifier::ReadBase],
    );
    assert!(
        lead.iter()
            .filter(|s| s.2 == EntryKind::Deletion)
            .all(|s| s.3 == "null")
    );
}

#[test]
fn read_direction_text() {
    let seen = one(
        "dir",
        &[tagged("f", 0, 10, "1M", ""), tagged("r", 16, 20, "1M", "")],
        Stratifier::ReadDirection,
    );
    assert_eq!(seen, ["+", "-"]);
}

#[test]
fn pair_orientation_four() {
    let mate = ("=", 200);
    let lines = [
        // First of pair, read +, mate -.
        full("a", 97, 10, 60, "1M", mate, 0, ""),
        // First -, mate +.
        full("b", 81, 11, 60, "1M", mate, 0, ""),
        // Both -.
        full("c", 113, 12, 60, "1M", mate, 0, ""),
        // Both +.
        full("d", 65, 13, 60, "1M", mate, 0, ""),
        // Second of pair, read -, mate +: the first is the mate.
        full("e", 145, 14, 60, "1M", mate, 0, ""),
        // Unpaired; mate unmapped.
        full("f", 0, 15, 60, "1M", ("*", 0), 0, ""),
        full("g", 73, 16, 60, "1M", mate, 0, ""),
    ];
    let seen = one("orient", &lines, Stratifier::PairOrientation);
    assert_eq!(
        seen,
        ["F1R2", "F2R1", "F1F2", "R1R2", "F1R2", "null", "null"]
    );
    let aggregation = Stratified::new(ErrorType::Error, Fold(vec![Stratifier::PairOrientation]));
    let done = walk_in("orient-rows", &lines, vec![aggregation]).expect("walk");
    let rows: Vec<String> = done[0].strata.keys().map(ToString::to_string).collect();
    assert_eq!(rows, ["F1R2", "F2R1", "F1F2", "R1R2"]);
}

#[test]
fn dinucs_null_outside() {
    // Reference at 10..14: C G T T G.
    let forward = [with_seq("f", 0, 10, "5M", "ACGTA", ("*", 0), "")];
    assert_eq!(
        one("pre-f", &forward, Stratifier::PreDinuc),
        ["null", "A,G", "C,T", "G,T", "T,G"]
    );
    assert_eq!(
        one("post-f", &forward, Stratifier::PostDinuc),
        ["C,C", "G,G", "T,T", "T,A", "null"]
    );
    let reverse = [with_seq("r", 16, 10, "5M", "ACGTA", ("*", 0), "")];
    let pre = one("pre-r", &reverse, Stratifier::PreDinuc);
    assert_eq!(pre[0], "G,G");
    assert_eq!(pre[4], "null");
    let post = one("post-r", &reverse, Stratifier::PostDinuc);
    assert_eq!(post[0], "null");
    assert_eq!(post[4], "C,A");
}

#[test]
fn homopolymer_length_both_strands() {
    let forward = one(
        "hp-f",
        &[with_seq("f", 0, 10, "5M", "AAACC", ("*", 0), "")],
        Stratifier::HomopolymerLength,
    );
    assert_eq!(forward, ["0", "1", "2", "3", "1"]);
    let reverse = one(
        "hp-r",
        &[with_seq("r", 16, 10, "5M", "AAACC", ("*", 0), "")],
        Stratifier::HomopolymerLength,
    );
    assert_eq!(reverse, ["2", "1", "2", "1", "0"]);
}

#[test]
fn homopolymer_null_at_first_base() {
    let n = n_at_12();
    let lines = [with_seq("f", 0, 10, "5M", "AAACC", ("*", 0), "")];
    // The no-call reference base at 12 (offset 2) is null first.
    let length = keys_with(
        "hp-n",
        Some(&n),
        &lines,
        &[Stratifier::HomopolymerLength],
        |_| {},
    );
    assert_eq!(texts(&length), ["0", "1", "null", "3", "1"]);
    // Length 0 at the first base is a key, but its PRE_DINUC is null.
    let pair = one("hp-pair", &lines, Stratifier::Homopolymer);
    assert_eq!(pair, ["null", "1,A,G", "2,A,T", "3,A,T", "1,C,G"]);
}

#[test]
fn binned_homopolymer_lh0() {
    let lines = [with_seq("f", 0, 10, "5M", "AAACC", ("*", 0), "")];
    let at = |lh: i32| {
        texts(&keys_with(
            &format!("bhp-{lh}"),
            None,
            &lines,
            &[Stratifier::BinnedHomopolymer],
            |cx| cx.long_homopolymer = lh,
        ))
        .into_iter()
        .map(str::to_owned)
        .collect::<Vec<_>>()
    };
    assert_eq!(
        at(6),
        [
            "null",
            "SHORT_HOMOPOLYMER,A,G",
            "SHORT_HOMOPOLYMER,A,T",
            "SHORT_HOMOPOLYMER,A,T",
            "SHORT_HOMOPOLYMER,C,G"
        ]
    );
    assert_eq!(at(2)[3], "LONG_HOMOPOLYMER,A,T");
    assert_eq!(at(2)[1], "SHORT_HOMOPOLYMER,A,G");
    assert!(
        at(0)
            .iter()
            .skip(1)
            .all(|k| k.starts_with("LONG_HOMOPOLYMER,"))
    );
}

/// One 1-base read per name, at increasing positions.
fn named(names: &[&str]) -> Vec<String> {
    names
        .iter()
        .enumerate()
        .map(|(i, name)| tagged(name, 0, 10 + i, "1M", ""))
        .collect()
}

const NAMES: [&str; 7] = [
    "M1:7:FC:1:1101:15000:7500",
    "FC:2:2202:30000:5000",
    "a:b:1:2",
    "a:b:c:d:70000:1215752000:-5000",
    "a:b:c:d:1:2147483648:0",
    ":B:1:2:3",
    "p005469",
];

fn flowcell(name: &str, stratifier: Stratifier, bin: i32) -> Vec<String> {
    texts(&keys_with(
        name,
        None,
        &named(&NAMES),
        &[stratifier],
        |cx| cx.location_bin_size = bin,
    ))
    .into_iter()
    .map(str::to_owned)
    .collect()
}

#[test]
fn flowcell_parse() {
    assert_eq!(
        flowcell("tile", Stratifier::FlowcellTile, 2500),
        ["1101", "2202", "-1", "4464", "1", "-1", "-1"]
    );
    assert_eq!(
        flowcell("x", Stratifier::FlowcellX, 2500),
        ["6", "12", "0", "486300", "-858993", "0", "0"]
    );
    assert_eq!(
        flowcell("y", Stratifier::FlowcellY, 2500),
        ["3", "2", "0", "-2", "0", "0", "0"]
    );
}

#[test]
fn flowcell_bin_division() {
    assert_eq!(
        flowcell("x7", Stratifier::FlowcellX, 7),
        ["2142", "4285", "0", "173678857", "-306783378", "0", "0"]
    );
    assert_eq!(
        flowcell("y-1000", Stratifier::FlowcellY, -1000),
        ["-7", "-5", "0", "5", "0", "0", "0"]
    );
    // `MIN_VALUE / -1` stays `MIN_VALUE`.
    assert_eq!(flowcell("x-1", Stratifier::FlowcellX, -1)[4], "-2147483648");
}

#[test]
fn flowcell_zero_bin_fails_only_when_reached() {
    assert_eq!(flowcell("tile0", Stratifier::FlowcellTile, 0)[0], "1101");
    for stratifier in [Stratifier::FlowcellX, Stratifier::FlowcellY] {
        let seen = flowcell("zero", stratifier, 0);
        assert!(
            seen.iter()
                .all(|k| k == "java.lang.ArithmeticException: / by zero"),
            "{seen:?}"
        );
    }
}

#[test]
fn binned_cycle_fifth_is_lower_bin() {
    let quintiles =
        |q: &[u8]| -> Vec<String> { q.iter().map(|n| format!("QUINTILE_{n}")).collect() };
    let forward = one(
        "bc-f",
        &[tagged("f", 0, 10, "10M", "")],
        Stratifier::BinnedCycle,
    );
    assert_eq!(forward, quintiles(&[1, 1, 2, 2, 3, 3, 4, 4, 5, 5]));
    let reverse = one(
        "bc-r",
        &[tagged("r", 16, 10, "10M", "")],
        Stratifier::BinnedCycle,
    );
    assert_eq!(reverse, quintiles(&[5, 5, 4, 4, 3, 3, 2, 2, 1, 1]));
    // A forward deletion at offset -1 is cycle 0: the first quintile.
    let lead = keys(
        "bc-fdel",
        &[tagged("d", 0, 10, "3D20M", "")],
        &[Stratifier::BinnedCycle],
    );
    assert!(
        lead.iter()
            .filter(|s| s.2 == EntryKind::Deletion)
            .all(|s| s.3 == "QUINTILE_1")
    );
}

#[test]
fn binned_cycle_reverse_leading_deletion_fails() {
    let error = failure(
        "bc-rdel",
        &[tagged("r", 16, 10, "3D20M", "")],
        &[Stratifier::BinnedCycle],
    );
    assert!(
        error.contains(
            "java.lang.IllegalArgumentException: Value for CycleBin must be between 0 and 1 \
             (inclusive), found: 1.05000"
        ),
        "{error}"
    );
}

#[test]
fn soft_clips_sum() {
    let seen = one(
        "soft",
        &[tagged("s", 0, 10, "2S5M3S", "")],
        Stratifier::SoftClips,
    );
    assert_eq!(seen, ["5"; 5]);
}

#[test]
fn contexts_null_text() {
    let n = n_at_12();
    let lines = [with_seq("f", 0, 10, "5M", "AAACC", ("*", 0), "")];
    let one_base = keys_with(
        "ctx1",
        Some(&n),
        &lines,
        &[Stratifier::OneBasePaddedContext],
        |_| {},
    );
    assert_eq!(texts(&one_base), ["null", "AGA", "AnullC", "ATC", "null"]);
    let two_base = keys_with(
        "ctx2",
        Some(&n),
        &lines,
        &[Stratifier::TwoBasePaddedContext],
        |_| {},
    );
    assert_eq!(
        texts(&two_base),
        ["null", "null", "AAnullCC", "null", "null"]
    );
}

#[test]
fn contexts_outside_read_null() {
    // Reverse: the read bases come from the far end, complemented; the
    // reference base too.
    let seen = one(
        "ctx-r",
        &[with_seq("r", 16, 10, "5M", "AAACC", ("*", 0), "")],
        Stratifier::OneBasePaddedContext,
    );
    // Reference at 10..14: C G T T G.
    assert_eq!(seen, ["null", "TCT", "GAT", "GAT", "null"]);
    // A deletion at offset -1 reaches outside the read.
    let lead = keys(
        "ctx-del",
        &[tagged("d", 0, 10, "3D5M", "")],
        &[Stratifier::OneBasePaddedContext],
    );
    assert!(
        lead.iter()
            .filter(|s| s.2 == EntryKind::Deletion)
            .all(|s| s.3 == "null")
    );
}

#[test]
fn indels_in_read_sums() {
    let lines = [tagged("i", 0, 10, "3M2I3M1D2M", "")];
    assert!(
        one("ins", &lines, Stratifier::InsertionsInRead)
            .iter()
            .all(|k| k == "2")
    );
    assert!(
        one("del", &lines, Stratifier::DeletionsInRead)
            .iter()
            .all(|k| k == "1")
    );
    assert!(
        one("indel", &lines, Stratifier::IndelsInRead)
            .iter()
            .all(|k| k == "3")
    );
    // `N` is no deletion.
    let skip = [tagged("n", 0, 10, "3M5N3M", "")];
    assert!(
        one("del-n", &skip, Stratifier::DeletionsInRead)
            .iter()
            .all(|k| k == "0")
    );
    let ns = one(
        "ns",
        &[with_seq("n", 0, 10, "5M", "ANNCA", ("*", 0), "")],
        Stratifier::NsInRead,
    );
    assert!(ns.iter().all(|k| k == "2"), "{ns:?}");
}

#[test]
fn indel_length_hard_clip_fails() {
    let seen = keys(
        "len",
        &[tagged("i", 0, 10, "5M2I5M3D5M", "")],
        &[Stratifier::IndelLength],
    );
    for (_, _, kind, text) in &seen {
        let expected = match kind {
            EntryKind::Match => "0",
            EntryKind::Insertion => "2",
            EntryKind::Deletion => "3",
        };
        assert_eq!(text, expected, "{kind:?}");
    }
    assert!(seen.iter().any(|s| s.2 == EntryKind::Insertion));
    let error = failure(
        "len-hard",
        &[tagged("h", 0, 10, "5H3D20M", "")],
        &[Stratifier::IndelLength],
    );
    assert!(
        error.contains(
            "java.lang.IllegalStateException: Wrong CIGAR operator for the given position."
        ),
        "{error}"
    );
}

fn enum_key(names: &[&'static str], ordinal: usize) -> Key {
    Key::Enum {
        ordinal: ordinal as u8,
        name: names[ordinal],
    }
}

fn sorted(mut keys: Vec<Key>) -> String {
    keys.reverse();
    keys.sort();
    let texts: Vec<String> = keys.iter().map(ToString::to_string).collect();
    texts.join(" ")
}

/// Orders Picard 3.5.0 printed in probes `strata_all_s` and `pairs_prop`.
#[test]
fn key_order_pins_w33_probe() {
    let ints = |v: &[i32]| v.iter().rev().map(|&i| Key::Int(i)).collect::<Vec<_>>();
    assert_eq!(
        sorted(ints(&[4464, -1, 2202, -3, 1101])),
        "-3 -1 1101 2202 4464"
    );
    assert_eq!(sorted(ints(&[486300, 6, -1, 12, 0])), "-1 0 6 12 486300");
    assert_eq!(
        sorted(ints(&[400, 0, 180, i32::MIN, 90, 140])),
        "-2147483648 0 90 140 180 400"
    );
    assert_eq!(sorted(ints(&[255, 25, 60])), "25 60 255");
    let groups = vec![
        Key::latin1("rgÄ".as_bytes()),
        Key::latin1(b"rgB"),
        Key::latin1(b"rgA"),
    ];
    assert_eq!(sorted(groups), "rgA rgB rgÃ\u{84}");
    let consensus = [
        "SIMPLEX_SINGLETON",
        "SIMPLEX_CONSENSUS",
        "DUPLEX_SINGLETON",
        "DUPLEX_CONSENSUS",
        "UNKNOWN",
    ];
    assert_eq!(
        sorted((0..5).rev().map(|i| enum_key(&consensus, i)).collect()),
        consensus.join(" ")
    );
    let proper = ["PROPER", "IMPROPER", "CHIMERIC", "DISCORDANT", "UNKNOWN"];
    assert_eq!(
        sorted((0..5).rev().map(|i| enum_key(&proper, i)).collect()),
        proper.join(" ")
    );
    assert_eq!(
        sorted(vec![enum_key(&["+", "-"], 1), enum_key(&["+", "-"], 0)]),
        "+ -"
    );
    let gc = sorted((0..=100).rev().map(Key::Gc).collect());
    assert!(gc.starts_with("0.0 0.01 0.02"), "{gc}");
    assert!(gc.ends_with("0.99 1.0"), "{gc}");
    // Contexts and nested pairs: by UTF-16 unit, then the right side.
    let text = |t: &str| Key::Text(t.encode_utf16().collect());
    assert_eq!(
        sorted(vec![
            text("TnullA"),
            text("ACG"),
            text("AAC"),
            text("Anull")
        ]),
        "AAC ACG Anull TnullA"
    );
    let hp = |n: i32, a: u8, b: u8| {
        Key::Pair(
            Box::new(Key::Int(n)),
            Box::new(Key::Pair(
                Box::new(Key::Char(u16::from(a))),
                Box::new(Key::Char(u16::from(b))),
            )),
        )
    };
    assert_eq!(
        sorted(vec![
            hp(10, b'A', b'C'),
            hp(2, b'T', b'A'),
            hp(2, b'A', b'G')
        ]),
        "2,A,G 2,T,A 10,A,C"
    );
}

/// A coordinate-sorted BAM of SAM `lines` under `header`, with the test
/// reference.
fn bam_with(name: &str, header: &str, lines: &[String]) -> (PathBuf, PathBuf, PathBuf) {
    let (dir, fasta) = reference(name, None);
    let mut text = header.to_owned();
    for l in lines {
        text.push_str(l);
        text.push('\n');
    }
    let mut reader = sam::io::Reader::new(text.as_bytes());
    let header = reader.read_header().expect("header");
    let path = dir.join("in.bam");
    let mut writer = bam::io::Writer::new(std::fs::File::create(&path).expect("BAM"));
    writer.write_header(&header).expect("header");
    for record in reader.record_bufs(&header) {
        writer
            .write_alignment_record(&header, &record.expect("record"))
            .expect("encode");
    }
    writer.try_finish().expect("finish");
    (dir, fasta, path)
}

fn tool_args(bam: &Path, fasta: &Path, out: &Path, extra: &[&str]) -> Vec<String> {
    let mut args = vec![
        format!("I={}", bam.display()),
        format!("R={}", fasta.display()),
        format!("O={}", out.display()),
    ];
    args.extend(extra.iter().map(|s| (*s).to_owned()));
    args
}

fn written_names(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(dir)
        .expect("dir")
        .map(|e| e.expect("entry").file_name().to_string_lossy().into_owned())
        .filter(|n| n.starts_with("x."))
        .collect();
    names.sort();
    names
}

#[test]
fn file_extension_names() {
    for (extension, ending) in [(".txt", ".txt"), ("txt", "txt"), (".", "."), ("", "")] {
        let (dir, fasta, bam) = bam_with(
            &format!("ext{}", extension.len()),
            HEADER_RG,
            &[tagged("a", 0, 10, "5M", "")],
        );
        let args = tool_args(
            &bam,
            &fasta,
            &dir.join("x"),
            &[
                "ERROR_METRICS=null",
                "ERROR_METRICS=ERROR",
                "ERROR_METRICS=INDEL_ERROR:READ_BASE",
                &format!("FILE_EXTENSION={extension}"),
            ],
        );
        assert_eq!(TOOL.run_cli(&args).expect("run"), 0);
        assert_eq!(
            written_names(&dir),
            [
                format!("x.error_by_all{ending}"),
                format!("x.indel_error_by_read_base{ending}")
            ]
        );
    }
}

#[test]
fn file_extension_check_missing_parent() {
    let (dir, fasta, bam) = bam_with("ext-parent", HEADER_RG, &[tagged("a", 0, 10, "5M", "")]);
    let args = tool_args(
        &bam,
        &fasta,
        &dir.join("missing").join("x"),
        &["ERROR_METRICS=null", "ERROR_METRICS=ERROR"],
    );
    let error = TOOL.run_cli(&args).expect_err("no parent").to_string();
    let expected = format!(
        "Cannot write file: {}. Neither file nor parent directory exist.",
        dir.join("missing").join("x.error_by_all").display()
    );
    assert!(error.contains(&expected), "{error}");
    // `EXT=/x`: the written path's parent is `x.error_by_all`.
    let args = tool_args(
        &bam,
        &fasta,
        &dir.join("x"),
        &["ERROR_METRICS=null", "ERROR_METRICS=ERROR", "EXT=/x"],
    );
    let error = TOOL.run_cli(&args).expect_err("slash").to_string();
    let expected = format!(
        "Cannot write file: {}/x. Neither file nor parent directory exist.",
        dir.join("x.error_by_all").display()
    );
    assert!(error.contains(&expected), "{error}");
    assert!(written_names(&dir).is_empty());
}

#[test]
fn defaults_are_26_files() {
    let suffixes = default_suffixes();
    assert_eq!(suffixes.len(), 26);
    assert_eq!(suffixes[0], ".error_by_all");
    assert_eq!(suffixes[25], ".indel_error_by_all");
    assert!(suffixes.contains(&".error_by_read_ordinality_and_pre_dinuc".to_owned()));
    let mate = ("=", 100);
    let (dir, fasta, bam) = bam_with(
        "defaults",
        HEADER_RG,
        &[
            full("p", 99, 10, 60, "5M", mate, 95, "RG:Z:rgA"),
            full("q", 0, 20, 60, "3M1I3M", ("*", 0), 0, "RG:Z:rgB\tNM:i:1"),
            full("p", 147, 100, 60, "5M", ("=", 10), -95, "RG:Z:rgA"),
        ],
    );
    let args = tool_args(&bam, &fasta, &dir.join("x"), &[]);
    assert_eq!(TOOL.run_cli(&args).expect("defaults"), 0);
    let mut expected: Vec<String> = suffixes.iter().map(|s| format!("x{s}")).collect();
    expected.sort();
    assert_eq!(written_names(&dir), expected);
    let group = std::fs::read_to_string(dir.join("x.error_by_read_group")).expect("read group");
    assert!(
        group.contains("\trgA\t") && group.contains("\trgB\t"),
        "{group}"
    );
}

#[test]
fn no_w33_refusal_left() {
    const PICARD: [(&str, &str); 32] = [
        ("ALL", "all"),
        ("GC_CONTENT", "gc"),
        ("READ_ORDINALITY", "read_ordinality"),
        ("READ_BASE", "read_base"),
        ("READ_DIRECTION", "read_direction"),
        ("PAIR_ORIENTATION", "pair_orientation"),
        ("PAIR_PROPERNESS", "pair_proper"),
        ("REFERENCE_BASE", "ref_base"),
        ("PRE_DINUC", "pre_dinuc"),
        ("POST_DINUC", "post_dinuc"),
        ("HOMOPOLYMER_LENGTH", "homopolymer_length"),
        ("HOMOPOLYMER", "homopolymer_and_following_ref_base"),
        (
            "BINNED_HOMOPOLYMER",
            "binned_length_homopolymer_and_following_ref_base",
        ),
        ("FLOWCELL_TILE", "tile"),
        ("FLOWCELL_Y", "y"),
        ("FLOWCELL_X", "x"),
        ("READ_GROUP", "read_group"),
        ("CYCLE", "cycle"),
        ("BINNED_CYCLE", "binned_cycle"),
        ("SOFT_CLIPS", "softclipped_bases"),
        ("INSERT_LENGTH", "insert_length"),
        ("BASE_QUALITY", "base_quality"),
        ("MAPPING_QUALITY", "mapping_quality"),
        ("MISMATCHES_IN_READ", "mismatches_in_read"),
        ("ONE_BASE_PADDED_CONTEXT", "one_base_padded_context"),
        ("TWO_BASE_PADDED_CONTEXT", "two_base_padded_context"),
        ("CONSENSUS", "consensus"),
        ("NS_IN_READ", "ns_in_read"),
        ("INSERTIONS_IN_READ", "cigar_elements_I_in_read"),
        ("DELETIONS_IN_READ", "cigar_elements_D_in_read"),
        ("INDELS_IN_READ", "indels_in_read"),
        ("INDEL_LENGTH", "indel_length"),
    ];
    let texts: Vec<String> = PICARD.iter().map(|(n, _)| format!("ERROR:{n}")).collect();
    let directives = parse_all(&texts).expect("every stratifier parses");
    for ((name, suffix), directive) in PICARD.iter().zip(&directives) {
        assert_eq!(directive.suffix(), format!("error_by_{suffix}"), "{name}");
    }
    let all = format!("ERROR:{}", PICARD.map(|(n, _)| n).join(":"));
    assert_eq!(parse(&all).expect("33 terms").fold.0.len(), 32);
    assert_eq!(parse_all(&DEFAULTS).expect("defaults").len(), 26);
}
