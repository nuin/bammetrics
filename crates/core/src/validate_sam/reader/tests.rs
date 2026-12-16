use std::path::{Path, PathBuf};

use super::*;
use crate::validate_sam::testing::{Breaker, Fields, RawBam, reg2bin, tag_z};

/// The core's unit-test binary allocates through `Largest`, which records the
/// largest single allocation each thread asks for while `Largest::watch` runs.
#[global_allocator]
static ALLOCATOR: Largest = Largest;

pub(crate) struct Largest;

std::thread_local! {
    static WATCHING: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    static LARGEST: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

impl Largest {
    fn note(size: usize) {
        if WATCHING.try_with(std::cell::Cell::get).unwrap_or(false) {
            let _ = LARGEST.try_with(|largest| largest.set(largest.get().max(size)));
        }
    }

    /// `run`'s result and the largest single allocation made on this thread during it.
    pub(crate) fn watch<T>(run: impl FnOnce() -> T) -> (T, usize) {
        LARGEST.with(|largest| largest.set(0));
        WATCHING.with(|watching| watching.set(true));
        let out = run();
        WATCHING.with(|watching| watching.set(false));
        (out, LARGEST.with(std::cell::Cell::get))
    }
}

// SAFETY: every call goes to `System` unchanged; `note` touches only const
// thread-locals, which neither allocate nor register a destructor.
unsafe impl std::alloc::GlobalAlloc for Largest {
    unsafe fn alloc(&self, layout: std::alloc::Layout) -> *mut u8 {
        Self::note(layout.size());
        unsafe { std::alloc::System.alloc(layout) }
    }

    unsafe fn alloc_zeroed(&self, layout: std::alloc::Layout) -> *mut u8 {
        Self::note(layout.size());
        unsafe { std::alloc::System.alloc_zeroed(layout) }
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: std::alloc::Layout) {
        unsafe { std::alloc::System.dealloc(ptr, layout) }
    }

    unsafe fn realloc(&self, ptr: *mut u8, layout: std::alloc::Layout, new_size: usize) -> *mut u8 {
        Self::note(new_size);
        unsafe { std::alloc::System.realloc(ptr, layout, new_size) }
    }
}

const HEADER: &str =
    "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:rg1\tSM:s\tPL:ILLUMINA\n";
const REFS: [(&str, u32); 1] = [("chr1", 1000)];

/// A scratch directory of its own per test, removed when dropped.
struct Scratch(PathBuf);

impl Scratch {
    fn new(test: &str) -> Self {
        let dir =
            std::env::temp_dir().join(format!("bammetrics-lenient-{}-{test}", std::process::id()));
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

fn base() -> RawBam {
    RawBam::new(HEADER, &REFS)
}

fn named(name: &str) -> Fields {
    Fields::mapped(name)
}

/// A `block_size` and that many bytes, as `raw_record` writes them.
fn raw_record(block_size: i32, body: &[u8]) -> Vec<u8> {
    let mut out = block_size.to_le_bytes().to_vec();
    out.extend_from_slice(body);
    out
}

/// What the reader hands on for `bam`, up to and including the event that ends it.
fn events_of(test: &str, bam: &RawBam) -> Vec<Event> {
    let scratch = Scratch::new(test);
    let path = scratch.file("in.bam", &bam.bytes());
    events_at(&path)
}

fn events_at(path: &Path) -> Vec<Event> {
    let (mut reader, _) = Reader::open(path).expect("opened");
    let mut out = Vec::new();
    loop {
        let event = reader.next_event();
        let last = !matches!(event, Event::Record(_));
        out.push(event);
        if last {
            assert_eq!(reader.next_event(), Event::End, "the reader stays ended");
            return out;
        }
    }
}

fn names(events: &[Event]) -> Vec<String> {
    events
        .iter()
        .map(|e| match e {
            Event::Record(r) => String::from_utf8_lossy(r.name().expect("a name")).into_owned(),
            Event::End => "End".to_owned(),
            Event::Truncated => "Truncated".to_owned(),
            Event::FormatError(c) => format!("FormatError: {}", c.message),
            Event::Fatal(c) => format!("Fatal: {}", c.message),
        })
        .collect()
}

/// The only record of a BAM holding `fields`.
fn one(test: &str, fields: Fields) -> LenientRecord {
    match events_of(test, &base().record(fields)).remove(0) {
        Event::Record(record) => record,
        other => panic!("no record: {other:?}"),
    }
}

fn fixture(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data/validate_sam")
        .join(format!("{name}.bam"))
}

fn crash(message: &str, in_loop: bool) -> Crash {
    Crash {
        message: message.to_owned(),
        in_loop,
        swallowable: false,
    }
}

#[test]
fn clean_records_in_order() {
    let bam = base()
        .record(named("a"))
        .record(named("b"))
        .break_block()
        .record(named("c"));
    let scratch = Scratch::new("clean");
    let path = scratch.file("in.bam", &bam.bytes());
    let (mut reader, opened) = Reader::open(&path).expect("opened");
    assert_eq!(opened.sort_order, crate::interval_ops::SortOrder::Unsorted);
    assert_eq!(opened.dictionary.names, ["chr1"]);
    assert_eq!(opened.dictionary.lengths, [1000]);
    let mut seen = Vec::new();
    loop {
        match reader.next_event() {
            Event::Record(r) => {
                assert_eq!(reader.count(), seen.len() as u64 + 1);
                assert_eq!((r.ref_id(), r.pos(), r.flag(), r.mapq()), (0, 99, 0, 60));
                assert_eq!((r.l_seq(), r.bases_len(), r.n_cigar_op()), (10, 10, 1));
                assert_eq!((r.mate_ref_id(), r.mate_pos(), r.tlen()), (-1, -1, 0));
                assert_eq!(r.bin(), reg2bin(99, 109));
                assert_eq!(
                    r.cigar().expect("a CIGAR"),
                    [CigarElement {
                        len: 10,
                        op: CigarOp::M
                    }]
                );
                assert_eq!(
                    r.bases().expect("bases").as_deref(),
                    Some(&b"ACGTACGTAC"[..])
                );
                assert_eq!(r.qualities().expect("qualities"), Some(&[30u8; 10][..]));
                let tags = r.tags().expect("tags");
                assert_eq!(
                    tags,
                    // By the signed 16-bit tag value: `RG` is 0x4752, `NM` 0x4D4E.
                    [
                        Tag {
                            name: *b"RG",
                            value: TagValue::Text(b"rg1")
                        },
                        Tag {
                            name: *b"NM",
                            value: TagValue::Int(0)
                        },
                    ]
                );
                seen.push(String::from_utf8(r.name().expect("a name").to_vec()).expect("text"));
            }
            other => {
                assert_eq!(other, Event::End);
                break;
            }
        }
    }
    assert_eq!(seen, ["a", "b", "c"]);
}

#[test]
fn crc_bad_block_zero_accepted() {
    let bam = base()
        .record(named("a"))
        .record(named("b"))
        .breaker(Breaker::BadCrc(0));
    assert_eq!(names(&events_of("crc0", &bam)), ["a", "b", "End"]);
}

#[test]
fn crc_bad_later_block_fatal() {
    // A `SAMFormatException`: Picard prints `SAMFormatException on record 11`
    // (one record validated), so this is a format error, not a silent crash.
    let bam = base()
        .break_block()
        .record(named("a"))
        .record(named("b"))
        .break_block()
        .record(named("c"))
        .breaker(Breaker::BadCrc(2));
    let events = events_of("crc2", &bam);
    assert_eq!(names(&events), ["a", "FormatError: CRC mismatch"]);
    assert_eq!(events[1], Event::FormatError(crash("CRC mismatch", true)));
}

#[test]
fn isize_mismatch_fatal() {
    let bam = base()
        .break_block()
        .record(named("a"))
        .break_block()
        .record(named("b"))
        .breaker(Breaker::BadIsize(2));
    assert_eq!(
        names(&events_of("isize", &bam)),
        ["FormatError: Did not inflate expected amount"]
    );
}

#[test]
fn bad_deflate_fatal() {
    let bam = base()
        .break_block()
        .record(named("a"))
        .break_block()
        .record(named("b"))
        .breaker(Breaker::BadDeflate(2));
    let events = events_of("deflate", &bam);
    assert_eq!(events.len(), 1);
    match &events[0] {
        Event::Fatal(c) => {
            assert!(!c.in_loop);
            assert!(
                c.message.starts_with("java.util.zip.DataFormatException: "),
                "{}",
                c.message
            );
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn cut_last_block_truncated() {
    let bam = base()
        .break_block()
        .record(named("a"))
        .record(named("b"))
        .break_block()
        .record(named("c"))
        .breaker(Breaker::CutLastBlock(12))
        .breaker(Breaker::NoEof);
    assert_eq!(names(&events_of("cut", &bam)), ["a", "Truncated"]);
}

#[test]
fn cut_block_then_eof_truncated() {
    // The block keeps fewer bytes than the EOF block behind it fills in.
    let mut big = named("c");
    let mut state = 12345u32;
    let noise: String = (0..400)
        .map(|_| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12345);
            char::from(b'a' + (state >> 16) as u8 % 26)
        })
        .collect();
    big.tags.extend(tag_z("XZ", &noise));
    let bam = base()
        .break_block()
        .record(named("a"))
        .record(named("b"))
        .break_block()
        .record(big)
        .breaker(Breaker::CutLastBlock(60));
    assert_eq!(names(&events_of("cut_eof", &bam)), ["a", "Truncated"]);
}

#[test]
fn header_cut_fatal() {
    let bam = base()
        .record(named("a"))
        .breaker(Breaker::CutLastBlock(10))
        .breaker(Breaker::NoEof);
    let scratch = Scratch::new("header_cut");
    let path = scratch.file("in.bam", &bam.bytes());
    match Reader::open(&path) {
        Err(OpenFailure::Crash(c)) => {
            assert!(!c.in_loop);
            assert!(
                c.message.starts_with("Premature end of file: "),
                "{}",
                c.message
            );
        }
        other => panic!("{:?}", other.map(|(_, o)| o.sort_order)),
    }
}

#[test]
fn block_size_small_format_error() {
    let bam = base().record(named("a")).raw(raw_record(20, &[0; 20]));
    let scratch = Scratch::new("bs20");
    let path = scratch.file("in.bam", &bam.bytes());
    let (mut reader, _) = Reader::open(&path).expect("opened");
    assert_eq!(
        reader.next_event(),
        Event::FormatError(crash("Invalid record length: 20", true))
    );
    assert_eq!(
        reader.count(),
        0,
        "Picard prints `SAMFormatException on record 01`"
    );
}

#[test]
fn block_size_negative_format_error() {
    let bam = base()
        .record(named("a"))
        .record(named("b"))
        .raw(raw_record(-5, &[0; 40]));
    assert_eq!(
        names(&events_of("bs_neg", &bam)),
        ["a", "FormatError: Invalid record length: -5"]
    );
}

#[test]
fn block_size_past_data_premature_eof() {
    let scratch = Scratch::new("bs_big");
    let mut body = named("b").bytes()[4..].to_vec();
    body.truncate(40);
    let bam = base()
        .record(named("a"))
        .raw(raw_record(0x7FFF_FF00, &body));
    let path = scratch.file("in.bam", &bam.bytes());
    let file = std::path::absolute(&path).expect("absolute");
    let (events, largest) = Largest::watch(|| events_at(&path));
    assert!(
        largest <= READ_STEP,
        "a block_size of 0x7FFFFF00 over 40 bytes allocated {largest} bytes at once, \
         over the {READ_STEP}-byte read step"
    );
    assert_eq!(
        events,
        [Event::Fatal(crash(
            &format!(
                "Premature EOF. Expected {} but only received 8; BinaryCodec in readmode; file: {}",
                0x7FFF_FF00 - 32,
                file.display()
            ),
            false
        ))]
    );
    // A record cut inside its fixed fields names the field's width.
    let short = base().record(named("a")).raw(raw_record(60, &body[..14]));
    let path = scratch.file("short.bam", &short.bytes());
    assert_eq!(
        events_at(&path),
        [Event::Fatal(crash(
            &format!(
                "Premature EOF. Expected 2 but only received 0; BinaryCodec in readmode; file: {}",
                file.with_file_name("short.bam").display()
            ),
            false
        ))]
    );
}

#[test]
fn ref_id_outside_dictionary() {
    let bad_ref = Fields {
        ref_id: 5,
        ..named("a")
    };
    assert_eq!(
        events_of("ref5", &base().record(bad_ref)),
        [Event::Fatal(crash(
            "Reference name for '5' not found in sequence dictionary.",
            false
        ))]
    );
    let bad_mate = Fields {
        mate_ref_id: -2,
        ..named("b")
    };
    assert_eq!(
        names(&events_of(
            "mate_ref",
            &base().record(named("a")).record(bad_mate)
        )),
        ["Fatal: Reference name for '-2' not found in sequence dictionary."]
    );
}

#[test]
fn read_ahead_loses_previous() {
    let broken = Fields {
        flag: 0x2,
        ..named("a")
    };
    let short = Fields {
        block_size_delta: 40,
        ..named("b")
    };
    let events = events_of("ahead", &base().record(broken).record(short));
    assert_eq!(events.len(), 1, "record 1 is never handed on: {events:?}");
    // The body after the fixed fields is 32 bytes; `block_size` claims 40 more
    // (Picard's numbers for `flag_bad_then_short`).
    assert!(
        matches!(&events[0], Event::Fatal(c) if c.message.starts_with("Premature EOF. Expected 72 but only received 32; ")),
        "{events:?}"
    );
}

#[test]
fn record_one_crash_not_in_loop() {
    let bam = base().raw(raw_record(20, &[0; 20]));
    assert_eq!(
        events_of("first", &bam),
        [Event::Fatal(crash("Invalid record length: 20", false))]
    );
}

#[test]
fn cigar_op_nine_lazy() {
    let record = one(
        "op9",
        Fields {
            cigar: vec![10 << 4 | 9],
            ..named("a")
        },
    );
    assert_eq!(
        record.cigar(),
        Err(crash("Unrecognized CigarOperator: 9", false))
    );
    assert_eq!(record.name().expect("a name"), b"a");
    assert!(record.tags().is_ok(), "the tags decode on their own");
}

#[test]
fn unknown_tag_type_lazy() {
    let mut fields = named("a");
    fields.tags.extend_from_slice(b"XXq\x01");
    let record = one("tagq", fields);
    assert_eq!(record.tags(), Err(crash("Unrecognized tag type: q", true)));
    let mut fields = named("b");
    fields.tags.extend_from_slice(b"XBBx\x01\0\0\0\0");
    let record = one("tagbx", fields);
    assert_eq!(
        record.tags(),
        Err(crash("Unrecognized tag array type: x", true))
    );
    let mut fields = named("c");
    fields.tags.extend_from_slice(b"XZZabc");
    let record = one("tagz", fields);
    assert_eq!(
        record.tags(),
        Err(crash(
            "Null-terminated string tag value is not null terminated.",
            true
        ))
    );
    assert!(record.cigar().is_ok());
}

#[test]
fn name_past_body_lazy() {
    let record = one(
        "name_long",
        Fields {
            l_read_name: Some(200),
            ..named("a")
        },
    );
    let rest = record.body().len() - 32;
    assert_eq!(
        record.name(),
        Err(crash(
            &format!("Range [0, 0 + 199) out of bounds for length {rest}"),
            false
        ))
    );
    assert_eq!(
        record.qualities(),
        Err(crash(
            &format!(
                "arraycopy: last source index {} out of bounds for byte[{rest}]",
                200 + 4 + 5 + 10
            ),
            false
        ))
    );
}

#[test]
fn qualities_star_first_ff() {
    let mut qual = vec![0xFF];
    qual.extend([30; 9]);
    let record = one("ff", Fields { qual, ..named("a") });
    assert_eq!(record.qualities(), Ok(None));
    let mut qual = vec![30; 9];
    qual.push(0xFF);
    let record = one("ff_last", Fields { qual, ..named("b") });
    assert_eq!(
        record.qualities().expect("qualities").map(<[u8]>::len),
        Some(10)
    );
}

#[test]
fn qualities_star_lseq_zero() {
    let record = one(
        "lseq0",
        Fields {
            seq: Vec::new(),
            qual: Vec::new(),
            ..named("a")
        },
    );
    assert_eq!(record.qualities(), Ok(None));
    assert_eq!(record.bases(), Ok(None));
    assert_eq!(record.bases_len(), 0);
}

#[test]
fn name_length_zero_matches_probe() {
    // T1 ran both through Picard: `Range [0, 0 + -1) out of bounds for length 7` and `30`.
    for (case, length) in [
        ("name_length_zero_tag_after", 7),
        ("name_length_zero_cigar_after", 30),
    ] {
        let events = events_at(&fixture(case));
        let Event::Record(record) = &events[0] else {
            panic!("{case}: {events:?}");
        };
        assert_eq!(record.l_read_name(), 0);
        assert_eq!(
            record.name(),
            Err(crash(
                &format!("Range [0, 0 + -1) out of bounds for length {length}"),
                false
            )),
            "{case}"
        );
    }
}

#[test]
fn no_eof_terminator() {
    let scratch = Scratch::new("no_eof");
    let path = scratch.file(
        "in.bam",
        &base().record(named("a")).breaker(Breaker::NoEof).bytes(),
    );
    assert_eq!(
        termination(&path).expect("read"),
        Termination::MissingTerminator {
            uri: file_uri(&path).expect("a URI")
        }
    );
    let whole = scratch.file("whole.bam", &base().record(named("a")).bytes());
    assert_eq!(termination(&whole).expect("read"), Termination::Healthy);
    let text = scratch.file("text.sam", HEADER.as_bytes());
    assert_eq!(termination(&text).expect("read"), Termination::Healthy);
}

#[test]
fn defective_terminator() {
    let scratch = Scratch::new("defective");
    let bam = base()
        .record(named("a"))
        .breaker(Breaker::CutLastBlock(3))
        .breaker(Breaker::NoEof);
    let path = scratch.file("in.bam", &bam.bytes());
    assert_eq!(
        termination(&path).expect("read"),
        Termination::Defective {
            uri: file_uri(&path).expect("a URI")
        }
    );
}

#[test]
fn uri_percent_encoded() {
    let scratch = Scratch::new("uri");
    let path = scratch.file(
        "a b\u{e9}.bam",
        &base().record(named("a")).breaker(Breaker::NoEof).bytes(),
    );
    let Termination::MissingTerminator { uri } = termination(&path).expect("read") else {
        panic!("no terminator expected");
    };
    assert!(uri.starts_with("file:///"), "{uri}");
    assert!(uri.ends_with("/a%20b%C3%A9.bam"), "{uri}");
}

#[test]
/// The BAM reader refuses what holds no BAM; `validate` routes SAM text to
/// `sam_input` before it (R24).
fn sam_and_cram_refused() {
    let scratch = Scratch::new("kinds");
    let refused = |path: &Path| match Reader::open(path) {
        Err(OpenFailure::Refused(text)) => text,
        other => panic!("{}: {:?}", path.display(), other.map(|(_, o)| o.sort_order)),
    };
    let sam = scratch.file("in.sam", HEADER.as_bytes());
    assert_eq!(refused(&sam), KIND_REFUSAL);
    let cram = scratch.file("in.cram", b"CRAM\x03\x00rest of a CRAM file");
    assert_eq!(refused(&cram), KIND_REFUSAL);
    let empty = scratch.file("empty.bam", b"");
    assert_eq!(refused(&empty), KIND_REFUSAL);
    // SAM text in BGZF blocks: no BAM magic once inflated.
    let mut bgzf_sam = Vec::new();
    crate::bgzf_copy::write_blocks(&mut bgzf_sam, HEADER.as_bytes(), 6).expect("blocks");
    let bgzf_sam = scratch.file("in.sam.gz", &bgzf_sam);
    assert_eq!(refused(&bgzf_sam), KIND_REFUSAL);
    assert_eq!(
        KIND_REFUSAL,
        "ValidateSamFile reads BAM, CRAM and SAM text, and the input is none of them"
    );
    match Reader::open(&scratch.0.join("missing.bam")) {
        Err(OpenFailure::Crash(c)) => {
            assert!(
                c.message
                    .starts_with("Cannot read non-existent file: file:///"),
                "{}",
                c.message
            );
        }
        other => panic!("{:?}", other.map(|(_, o)| o.sort_order)),
    }
}

#[test]
fn header_decoded_as_htsjdk_decodes_it() {
    let scratch = Scratch::new("header_codec");
    // `@SQ` without `LN` is a codec error and the line is dropped: the
    // binary reference becomes the header's dictionary.
    let bam = RawBam::new("@HD\tVN:1.6\n@SQ\tSN:chr1\n", &REFS).record(named("a"));
    let path = scratch.file("in.bam", &bam.bytes());
    match Reader::open(&path) {
        Ok((_, opened)) => {
            assert_eq!(opened.header.codec.len(), 1);
            assert_eq!(opened.header.codec[0].reason(), "@SQ line missing LN tag");
            assert_eq!(opened.header.header.sequences.len(), 1);
            assert_eq!(opened.header.header.sequences[0].name, "chr1");
        }
        Err(other) => panic!("{other:?}"),
    }
    // A text dictionary that is not the binary one is htsjdk's own failure.
    let bam = RawBam::new(HEADER, &[("chr2", 1000)]).record(named("a"));
    let path = scratch.file("mismatch.bam", &bam.bytes());
    match Reader::open(&path) {
        Err(OpenFailure::Crash(c)) => {
            assert!(!c.in_loop, "at open, outside the validator's try");
            assert!(
                c.message
                    .starts_with("For sequence 0, text and binary have different names in file "),
                "{}",
                c.message
            );
        }
        other => panic!("{:?}", other.map(|(_, o)| o.sort_order)),
    }
}

/// The committed crash and termination fixtures, against what Picard
/// printed for them (`expected/`): the event that ends each, and the count
/// behind a `SAMFormatException on record <count>1` line.
#[test]
fn committed_fixtures_end_as_picard_ends() {
    let format = |count: u64, message: &str| (Some(count), format!("FormatError: {message}"));
    let cases: Vec<(&str, (Option<u64>, String))> = vec![
        ("x_bad_crc", format(2, "CRC mismatch")),
        (
            "x_truncated_middle_block",
            format(2, "Did not inflate expected amount"),
        ),
        (
            "x_block_size_after_one",
            format(0, "Invalid record length: 20"),
        ),
        (
            "x_block_size_after_three",
            format(2, "Invalid record length: 20"),
        ),
        ("x_truncated_last_block", (None, "Truncated".to_owned())),
        (
            "block_size_too_small",
            (None, "Fatal: Invalid record length: 20".to_owned()),
        ),
        (
            "ref_id_out_of_range",
            (
                None,
                "Fatal: Reference name for '5' not found in sequence dictionary.".to_owned(),
            ),
        ),
        (
            "ref_id_out_of_range_second",
            (
                None,
                "Fatal: Reference name for '5' not found in sequence dictionary.".to_owned(),
            ),
        ),
        (
            "mate_ref_id_out_of_range",
            (
                None,
                "Fatal: Reference name for '5' not found in sequence dictionary.".to_owned(),
            ),
        ),
    ];
    for (case, (count, last)) in cases {
        let path = fixture(case);
        let (mut reader, _) = Reader::open(&path).expect(case);
        let mut events = Vec::new();
        loop {
            let event = reader.next_event();
            let end = !matches!(event, Event::Record(_));
            events.push(event);
            if end {
                break;
            }
        }
        let shown = names(&events);
        assert_eq!(shown.last().expect("an event"), &last, "{case}: {shown:?}");
        if let Some(count) = count {
            assert_eq!(reader.count(), count, "{case}");
        }
    }
    for (case, expected, received) in [
        ("truncated_record", 33, 28),
        ("x_cut_record_after_one", 32, 27),
        ("flag_bad_then_short", 72, 32),
    ] {
        let events = events_at(&fixture(case));
        let shown = names(&events);
        let wanted =
            format!("Fatal: Premature EOF. Expected {expected} but only received {received}; ");
        assert!(
            shown.last().expect("an event").starts_with(&wanted),
            "{case}: {shown:?}"
        );
    }
    match Reader::open(&fixture("truncated_block")) {
        Err(OpenFailure::Crash(c)) => {
            assert!(
                c.message.starts_with("Premature end of file: "),
                "{}",
                c.message
            );
        }
        other => panic!("{:?}", other.map(|(_, o)| o.sort_order)),
    }
    let events = events_at(&fixture("crash_tag_type"));
    let records: Vec<_> = events
        .iter()
        .filter_map(|e| match e {
            Event::Record(r) => Some(r),
            _ => None,
        })
        .collect();
    assert_eq!(records.len(), 3, "{:?}", names(&events));
    assert!(records[2].tags().is_err_and(|c| c.in_loop));
}

#[test]
fn repeated_tag_as_htsjdk_lists_it() {
    // `readTags` replaces the tail's tag in the list but keeps appending to
    // the replaced element: `XC` after a repeated `XB` is lost.
    let mut fields = named("a");
    fields.tags = [
        tag_z("XA", "1"),
        tag_z("XB", "2"),
        tag_z("XB", "3"),
        tag_z("XC", "4"),
    ]
    .concat();
    let record = one("repeated", fields);
    let tags = record.tags().expect("tags");
    let shown: Vec<_> = tags.iter().map(|t| (t.name, t.value.clone())).collect();
    assert_eq!(
        shown,
        [
            (*b"XA", TagValue::Text(b"1")),
            (*b"XB", TagValue::Text(b"3")),
        ]
    );
}

#[test]
fn sentinel_cigar_reads_cg() {
    let word = |len: u32, op: u32| len << 4 | op;
    let mut cg = vec![word(1, 0); 5];
    cg.extend([word(1, 1); 5]);
    cg.resize(65_536, word(0, 0));
    let tag = |words: &[u32]| {
        let mut out = b"CGBI".to_vec();
        out.extend((words.len() as i32).to_le_bytes());
        for w in words {
            out.extend(w.to_le_bytes());
        }
        out
    };
    let sentinel = vec![word(10, 4), word(5, 3)];
    let mut fields = Fields {
        cigar: sentinel.clone(),
        ..named("a")
    };
    fields.tags.extend(tag(&cg));
    let record = one("cg", fields);
    let cigar = record.cigar().expect("the CG CIGAR");
    assert_eq!(cigar.len(), 65_536);
    assert_eq!(
        cigar[5],
        CigarElement {
            len: 1,
            op: CigarOp::I
        }
    );
    let names: Vec<_> = record
        .tags()
        .expect("tags")
        .iter()
        .map(|t| t.name)
        .collect();
    assert_eq!(names, [*b"RG", *b"NM"], "getCigar removes CG");
    let mut fields = Fields {
        cigar: sentinel,
        ..named("b")
    };
    fields.tags.extend(tag(&[word(10, 0)]));
    let record = one("cg_short", fields);
    assert!(record.cigar().is_err_and(|c| !c.in_loop));
}
