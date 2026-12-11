//! `SAMRecord.isValid` site by site over a view of the base record of
//! spec-rules section 6, each message as Picard 3.5.0 printed it on the
//! probe of that site; the quality steps.

use super::quality::{QUALITY_NOT_STORED_MESSAGE, QualityChecks};
use super::record::is_valid;
use super::{ReadGroups, RecordView, RefIndex};
use crate::validate_sam::reader::{CigarElement, CigarOp, Crash, Dictionary};
use crate::validate_sam::types::Type;

/// A record held as `SAMRecord` fields. `new` is the base unpaired mapped
/// record: `r1` on chr1 at 100, MAPQ 60, `10M`, 10 bases with qualities,
/// `RG:Z:rg1`.
#[derive(Clone)]
struct View {
    flag: u16,
    reference: RefIndex,
    pos: i32,
    mapq: i32,
    mate: RefIndex,
    mate_pos: i32,
    tlen: i64,
    cigar: Result<Vec<CigarElement>, Crash>,
    read_len: usize,
    quals_len: Option<usize>,
    rg: Result<Option<Vec<u8>>, Crash>,
    name: Result<(), Crash>,
}

fn m(len: u32) -> CigarElement {
    CigarElement {
        len,
        op: CigarOp::M,
    }
}

fn crash(message: &str, in_loop: bool) -> Crash {
    Crash {
        message: message.to_owned(),
        in_loop,
        swallowable: false,
    }
}

impl View {
    fn new() -> Self {
        Self {
            flag: 0,
            reference: RefIndex::Known(0),
            pos: 100,
            mapq: 60,
            mate: RefIndex::Star,
            mate_pos: 0,
            tlen: 0,
            cigar: Ok(vec![m(10)]),
            read_len: 10,
            quals_len: Some(10),
            rg: Ok(Some(b"rg1".to_vec())),
            name: Ok(()),
        }
    }

    /// The base unmapped record: flag 4, `*` at 0, MAPQ 0, no CIGAR.
    fn unmapped() -> Self {
        Self {
            flag: 4,
            reference: RefIndex::Star,
            pos: 0,
            mapq: 0,
            cigar: Ok(Vec::new()),
            ..Self::new()
        }
    }

    /// The first end of the base pair: flag 99, mate on chr1 at 200.
    fn first() -> Self {
        Self {
            flag: 99,
            mate: RefIndex::Known(0),
            mate_pos: 200,
            tlen: 110,
            ..Self::new()
        }
    }
}

impl RecordView for View {
    fn flag(&self) -> u16 {
        self.flag
    }
    fn ref_index(&self) -> RefIndex {
        self.reference.clone()
    }
    fn pos(&self) -> i32 {
        self.pos
    }
    fn mapq(&self) -> i32 {
        self.mapq
    }
    fn mate_ref_index(&self) -> RefIndex {
        self.mate.clone()
    }
    fn mate_pos(&self) -> i32 {
        self.mate_pos
    }
    fn tlen(&self) -> i64 {
        self.tlen
    }
    fn cigar_len(&self) -> Result<usize, Crash> {
        Ok(self.cigar.as_ref().map_or(1, Vec::len))
    }
    fn cigar(&self) -> Result<Vec<CigarElement>, Crash> {
        self.cigar.clone()
    }
    fn read_len(&self) -> usize {
        self.read_len
    }
    fn quals_len(&self) -> Option<usize> {
        self.quals_len
    }
    fn rg(&self) -> Result<Option<Vec<u8>>, Crash> {
        self.rg.clone()
    }
    fn touch_name(&self) -> Result<(), Crash> {
        self.name.clone()
    }
}

fn dict() -> Dictionary {
    Dictionary {
        names: vec!["chr1".to_owned()],
        lengths: vec![1000],
    }
}

fn rgs() -> ReadGroups {
    ReadGroups::from_ids([b"rg1".to_vec()])
}

fn errors(view: &View) -> Vec<(Type, String)> {
    is_valid(view, &dict(), &rgs()).expect("no exception")
}

fn one(view: &View, kind: Type, message: &str) {
    assert_eq!(errors(view), vec![(kind, message.to_owned())]);
}

#[test]
fn base_records_are_valid() {
    assert!(errors(&View::new()).is_empty());
    assert!(errors(&View::unmapped()).is_empty());
    assert!(errors(&View::first()).is_empty());
}

#[test]
fn unpaired_flag_sites() {
    for (flag, kind, message) in [
        (
            0x2,
            Type::INVALID_FLAG_PROPER_PAIR,
            "Proper pair flag should not be set for unpaired read.",
        ),
        (
            0x8,
            Type::INVALID_FLAG_MATE_UNMAPPED,
            "Mate unmapped flag should not be set for unpaired read.",
        ),
        (
            0x20,
            Type::INVALID_FLAG_MATE_NEG_STRAND,
            "Mate negative strand flag should not be set for unpaired read.",
        ),
        (
            0x40,
            Type::INVALID_FLAG_FIRST_OF_PAIR,
            "First of pair flag should not be set for unpaired read.",
        ),
        (
            0x80,
            Type::INVALID_FLAG_SECOND_OF_PAIR,
            "Second of pair flag should not be set for unpaired read.",
        ),
    ] {
        one(
            &View {
                flag,
                ..View::new()
            },
            kind,
            message,
        );
    }
}

#[test]
fn all_five_unpaired_flags_in_order() {
    let kinds: Vec<Type> = errors(&View {
        flag: 0xEA,
        ..View::new()
    })
    .into_iter()
    .map(|(kind, _)| kind)
    .collect();
    assert_eq!(
        kinds,
        [
            Type::INVALID_FLAG_PROPER_PAIR,
            Type::INVALID_FLAG_MATE_UNMAPPED,
            Type::INVALID_FLAG_MATE_NEG_STRAND,
            Type::INVALID_FLAG_FIRST_OF_PAIR,
            Type::INVALID_FLAG_SECOND_OF_PAIR,
        ]
    );
}

#[test]
fn mate_ref_index_pair_fires_both() {
    for mate_pos in [0, 50] {
        assert_eq!(
            errors(&View {
                mate: RefIndex::Known(0),
                mate_pos,
                ..View::new()
            }),
            vec![
                (
                    Type::INVALID_MATE_REF_INDEX,
                    "MRNM should not be set for unpaired read.".to_owned()
                ),
                (
                    Type::INVALID_UNPAIRED_MATE_REFERENCE,
                    "Unpaired read mate reference is chr1 not * for unpaired read".to_owned()
                ),
            ]
        );
    }
}

#[test]
fn paired_mate_position_sites() {
    let paired = |mate, mate_pos| View {
        flag: 0x41,
        mate,
        mate_pos,
        ..View::new()
    };
    one(
        &paired(RefIndex::Known(0), 0),
        Type::INVALID_ALIGNMENT_START,
        "Mate Alignment start should != 0 because reference name != *.",
    );
    one(
        &paired(RefIndex::Known(0), 1001),
        Type::INVALID_ALIGNMENT_START,
        "Mate Alignment start (1001) must be <= reference sequence length (1000) on reference \
         chr1",
    );
    assert_eq!(
        errors(&View {
            flag: 0x49,
            ..paired(RefIndex::Star, 5)
        }),
        vec![
            (
                Type::INVALID_ALIGNMENT_START,
                "Mate Alignment start should be 0 because reference name = *.".to_owned()
            ),
            (
                Type::INVALID_UNALIGNED_MATE_START,
                "The unaligned mate start position is 100, should be 0".to_owned()
            ),
        ]
    );
}

#[test]
fn mapped_mate_without_mate_reference() {
    one(
        &View {
            flag: 0x41,
            ..View::new()
        },
        Type::INVALID_FLAG_MATE_UNMAPPED,
        "Mapped mate should have mate reference name",
    );
}

#[test]
fn paired_not_first_or_second() {
    one(
        &View {
            flag: 0x23,
            ..View::first()
        },
        Type::PAIRED_READ_NOT_MARKED_AS_FIRST_OR_SECOND,
        "Paired read should be marked as first of pair or second of pair.",
    );
}

#[test]
fn insert_size_min_int() {
    one(
        &View {
            tlen: i64::from(i32::MIN),
            ..View::new()
        },
        Type::INVALID_INSERT_SIZE,
        "Insert size out of range",
    );
}

#[test]
fn tlen_max_int_passes() {
    assert!(
        errors(&View {
            tlen: i64::from(i32::MAX),
            ..View::new()
        })
        .is_empty()
    );
}

#[test]
fn unmapped_sites() {
    one(
        &View {
            flag: 0x104,
            ..View::unmapped()
        },
        Type::INVALID_FLAG_NOT_PRIM_ALIGNMENT,
        "Secondary alignment flag should not be set for unmapped read.",
    );
    one(
        &View {
            flag: 0x804,
            ..View::unmapped()
        },
        Type::INVALID_FLAG_SUPPLEMENTARY_ALIGNMENT,
        "Supplementary alignment flag should not be set for unmapped read.",
    );
    one(
        &View {
            mapq: 7,
            ..View::unmapped()
        },
        Type::INVALID_MAPPING_QUALITY,
        "MAPQ should be 0 for unmapped read.",
    );
    one(
        &View {
            pos: 5,
            ..View::unmapped()
        },
        Type::INVALID_ALIGNMENT_START,
        "Alignment start should be 0 because reference name = *.",
    );
    one(
        &View {
            reference: RefIndex::Known(0),
            pos: 1001,
            ..View::unmapped()
        },
        Type::INVALID_ALIGNMENT_START,
        "Alignment start (1001) must be <= reference sequence length (1000) on reference chr1",
    );
}

#[test]
fn mapped_sites() {
    one(
        &View {
            cigar: Ok(Vec::new()),
            ..View::new()
        },
        Type::INVALID_CIGAR,
        "CIGAR should have > zero elements for mapped read.",
    );
    one(
        &View {
            reference: RefIndex::Star,
            pos: 0,
            ..View::new()
        },
        Type::INVALID_FLAG_READ_UNMAPPED,
        "Mapped read should have valid reference name",
    );
    assert_eq!(
        errors(&View {
            reference: RefIndex::Star,
            ..View::new()
        }),
        vec![
            (
                Type::INVALID_FLAG_READ_UNMAPPED,
                "Mapped read should have valid reference name".to_owned()
            ),
            (
                Type::INVALID_ALIGNMENT_START,
                "Alignment start should be 0 because reference name = *.".to_owned()
            ),
        ]
    );
    one(
        &View {
            pos: 0,
            ..View::new()
        },
        Type::INVALID_ALIGNMENT_START,
        "Alignment start should != 0 because reference name != *.",
    );
}

#[test]
fn empty_dictionary_and_unknown_read_group() {
    let view = View {
        reference: RefIndex::Star,
        pos: 0,
        rg: Ok(Some(b"nope".to_vec())),
        ..View::new()
    };
    assert_eq!(
        is_valid(&view, &Dictionary::default(), &rgs()).expect("no exception"),
        vec![
            (
                Type::MISSING_SEQUENCE_DICTIONARY,
                "Empty sequence dictionary.".to_owned()
            ),
            (
                Type::INVALID_FLAG_READ_UNMAPPED,
                "Mapped read should have valid reference name".to_owned()
            ),
            (
                Type::READ_GROUP_NOT_FOUND,
                "RG ID on SAMRecord not found in header: nope".to_owned()
            ),
        ]
    );
}

#[test]
fn mapq_255_passes() {
    assert!(
        errors(&View {
            mapq: 255,
            ..View::new()
        })
        .is_empty()
    );
}

#[test]
fn negative_pos_mapped_passes() {
    assert!(
        errors(&View {
            pos: -4,
            ..View::new()
        })
        .is_empty()
    );
}

#[test]
fn negative_pos_unmapped_star() {
    one(
        &View {
            pos: -4,
            ..View::unmapped()
        },
        Type::INVALID_ALIGNMENT_START,
        "Alignment start should be 0 because reference name = *.",
    );
}

#[test]
fn unaligned_mate_start_prints_own_pos() {
    one(
        &View {
            mate_pos: 5,
            ..View::new()
        },
        Type::INVALID_UNALIGNED_MATE_START,
        "The unaligned mate start position is 100, should be 0",
    );
    one(
        &View {
            pos: 5,
            mate_pos: 7,
            ..View::unmapped()
        }
        .with_pos_kept(),
        Type::INVALID_UNALIGNED_MATE_START,
        "The unaligned mate start position is 5, should be 0",
    );
}

impl View {
    /// An unmapped placed record (on chr1), so only the mate start fires.
    fn with_pos_kept(self) -> Self {
        Self {
            reference: RefIndex::Known(0),
            ..self
        }
    }
}

#[test]
fn cigar_seq_length() {
    one(
        &View {
            read_len: 8,
            quals_len: Some(8),
            ..View::new()
        },
        Type::MISMATCH_CIGAR_SEQ_LENGTH,
        "CIGAR covers 10 bases but the sequence is 8 read bases ",
    );
    let unmapped = View {
        cigar: Ok(vec![
            m(5),
            CigarElement {
                len: 2,
                op: CigarOp::H,
            },
            m(5),
        ]),
        read_len: 8,
        quals_len: Some(8),
        ..View::unmapped()
    };
    one(
        &unmapped,
        Type::MISMATCH_CIGAR_SEQ_LENGTH,
        "CIGAR covers 10 bases but the sequence is 8 read bases ",
    );
    // No bases: the CIGAR is not decoded.
    assert!(
        errors(&View {
            read_len: 0,
            quals_len: None,
            cigar: Err(crash("Unrecognized CigarOperator: 9", false)),
            ..View::unmapped()
        })
        .is_empty()
    );
}

#[test]
fn sam_text_only_sites() {
    one(
        &View {
            mapq: 300,
            ..View::new()
        },
        Type::INVALID_MAPPING_QUALITY,
        "MAPQ should be < 256.",
    );
    one(
        &View {
            reference: RefIndex::Unknown(b"chrX".to_vec()),
            ..View::new()
        },
        Type::INVALID_REFERENCE_INDEX,
        "Reference sequence not found in sequence dictionary.",
    );
    assert_eq!(
        errors(&View {
            flag: 1,
            mate: RefIndex::Unknown(b"chrX".to_vec()),
            mate_pos: 50,
            ..View::new()
        }),
        vec![
            (
                Type::INVALID_REFERENCE_INDEX,
                "Mate Reference sequence not found in sequence dictionary.".to_owned()
            ),
            (
                Type::PAIRED_READ_NOT_MARKED_AS_FIRST_OR_SECOND,
                "Paired read should be marked as first of pair or second of pair.".to_owned()
            ),
        ]
    );
    assert_eq!(
        errors(&View {
            quals_len: Some(8),
            ..View::new()
        }),
        vec![
            (
                Type::MISMATCH_READ_LENGTH_AND_QUALS_LENGTH,
                "Read length does not match quals length".to_owned()
            ),
            (
                Type::MISMATCH_SEQ_QUAL_LENGTH,
                "Read length is  10 bases but have 8 qualities ".to_owned()
            ),
        ]
    );
}

#[test]
fn a_throw_inside_is_valid_loses_its_errors() {
    let tags = crash("Unrecognized tag type: q", true);
    assert_eq!(
        is_valid(
            &View {
                flag: 0x2,
                rg: Err(tags.clone()),
                ..View::new()
            },
            &dict(),
            &rgs()
        ),
        Err(tags)
    );
    let op = crash("Unrecognized CigarOperator: 9", false);
    assert_eq!(
        is_valid(
            &View {
                flag: 0x2,
                cigar: Err(op.clone()),
                ..View::new()
            },
            &dict(),
            &rgs()
        ),
        Err(op)
    );
}

#[test]
fn the_name_is_touched_at_the_first_error_only() {
    let name = crash("Range [0, 0 + -1) out of bounds for length 7", false);
    let broken = View {
        name: Err(name.clone()),
        ..View::new()
    };
    assert!(errors(&broken).is_empty());
    assert_eq!(
        is_valid(
            &View {
                flag: 0x2,
                rg: Err(crash("Unrecognized tag type: q", true)),
                ..broken
            },
            &dict(),
            &rgs()
        ),
        Err(name)
    );
}

#[test]
fn rg_tag_of_a_known_group_passes_and_none_passes() {
    assert!(
        errors(&View {
            rg: Ok(None),
            ..View::new()
        })
        .is_empty()
    );
}

#[test]
fn quality_not_stored_counts_records() {
    let quals = [30u8; 10];
    let mut checks = QualityChecks::new();
    for _ in 0..99 {
        assert_eq!(checks.not_stored(Some(&quals)), None);
    }
    assert_eq!(
        checks.not_stored(None),
        Some((
            Type::QUALITY_NOT_STORED,
            QUALITY_NOT_STORED_MESSAGE.to_owned()
        ))
    );
    let mut checks = QualityChecks::new();
    for _ in 0..100 {
        checks.not_stored(Some(&quals));
    }
    assert_eq!(checks.not_stored(None), None);
    let mut checks = QualityChecks::new();
    let warned = (0..105)
        .filter(|_| checks.not_stored(None).is_some())
        .count();
    assert_eq!(warned, 100);
    assert!(QUALITY_NOT_STORED_MESSAGE.ends_with("qualities "));
}

#[test]
fn one_base_of_phred_9_reads_as_star() {
    let mut checks = QualityChecks::new();
    assert!(checks.not_stored(Some(&[9])).is_some());
    assert!(checks.not_stored(Some(&[9, 9])).is_none());
    assert!(checks.not_stored(Some(&[10])).is_none());
}

#[test]
fn detector_phred_94_crash() {
    let mut checks = QualityChecks::new();
    assert_eq!(
        checks.detector(Some(&[30, 94, 100])),
        Err(crash("Cannot encode phred score: 94", false))
    );
}

#[test]
fn detector_ff_second_crash() {
    let mut checks = QualityChecks::new();
    assert_eq!(
        checks.detector(Some(&[30, 0xFF, 30])),
        Err(crash("Cannot encode phred score: 255", false))
    );
}

#[test]
fn detector_93_passes() {
    let mut checks = QualityChecks::new();
    assert_eq!(checks.detector(Some(&[0, 93, 30])), Ok(()));
    assert_eq!(checks.detector(None), Ok(()));
}

// --- `Cigar.isValid` and `validateCigar` (spec-rules section 3.2).

use super::cigar::{cigar_is_valid, cigar_text, validate_cigar};
use super::mate_cigar::{decode_text_cigar, validate_mate_cigar};

fn cigar(text: &str) -> Vec<CigarElement> {
    decode_text_cigar(text.as_bytes()).expect("a CIGAR")
}

fn cigar_errors(text: &str) -> Vec<String> {
    cigar_is_valid(&cigar(text))
        .into_iter()
        .map(|(kind, message)| format!("{}:{message}", kind.name()))
        .collect()
}

const INSIDE: &str =
    "INVALID_CIGAR:Soft clipping CIGAR operator can only be inside of hard clipping operator";

#[test]
fn cigar_sites_in_element_order() {
    let cases: &[(&str, &[&str])] = &[
        ("10M", &[]),
        ("", &[]),
        (
            "0M5M0I",
            &["INVALID_CIGAR:CIGAR element with zero length"; 2],
        ),
        (
            "5M2H5M",
            &["INVALID_CIGAR:Hard clipping operator not at start or end of CIGAR"],
        ),
        ("5M2S3M", &[INSIDE]),
        ("5M3M2S5M", &[INSIDE]),
        (
            "5M5M2S5M5M",
            &[
                "INVALID_CIGAR:Soft clipping CIGAR operator can at start or end of read, or be inside of hard clipping operator",
            ],
        ),
        ("2H3S7M", &[]),
        ("3M3S2H", &[]),
        ("7M3S2H", &[]),
        ("2H5M3S1H", &[]),
        (
            "10M1P",
            &["INVALID_CIGAR:Padding operator not valid at end of CIGAR"],
        ),
        ("1P10M", &[]),
        ("5M1P5M", &[]),
        (
            "5M1P2S",
            &["INVALID_CIGAR:Padding operator not between real operators in CIGAR"],
        ),
        (
            "10S",
            &["INVALID_CIGAR:No real operator (M|I|D|N) in CIGAR"],
        ),
        ("2H", &["INVALID_CIGAR:No real operator (M|I|D|N) in CIGAR"]),
        (
            "4M1I1I4M",
            &["ADJACENT_INDEL_IN_CIGAR:No M or N operator between pair of I operators in CIGAR"],
        ),
        (
            "3M1I1I1I4M",
            &["ADJACENT_INDEL_IN_CIGAR:No M or N operator between pair of I operators in CIGAR"; 3],
        ),
        (
            "3M2D1I2D4M",
            &["ADJACENT_INDEL_IN_CIGAR:No M or N operator between pair of D operators in CIGAR"],
        ),
        ("5M1I1D4M", &[]),
        ("2D1N2D4M", &[]),
        ("2I1P2I4M", &[]),
        ("0I5M", &["INVALID_CIGAR:CIGAR element with zero length"]),
    ];
    for (text, want) in cases {
        assert_eq!(cigar_errors(text), *want, "{text}");
    }
    // One element's errors in place: the zero length, then the operator.
    assert_eq!(
        cigar_errors("5M0H5M2I2I"),
        [
            "INVALID_CIGAR:CIGAR element with zero length",
            "INVALID_CIGAR:Hard clipping operator not at start or end of CIGAR",
            "ADJACENT_INDEL_IN_CIGAR:No M or N operator between pair of I operators in CIGAR",
        ]
    );
}

#[test]
fn cigar_text_is_htsjdk_encode() {
    assert_eq!(cigar_text(&[]), b"*");
    assert_eq!(cigar_text(&cigar("5M2I3=1X")), b"5M2I3=1X");
}

fn read_cigar(view: &View) -> Vec<(Type, String)> {
    validate_cigar(view, &dict()).expect("no exception")
}

#[test]
fn maps_off_reference_once() {
    let off = (
        Type::CIGAR_MAPS_OFF_REFERENCE,
        "Read CIGAR M operator maps off end of reference".to_owned(),
    );
    let view = View {
        pos: 995,
        ..View::new()
    };
    assert_eq!(read_cigar(&view), std::slice::from_ref(&off));
    let view = View {
        pos: 985,
        cigar: Ok(cigar("10M5D10M")),
        ..View::new()
    };
    assert_eq!(read_cigar(&view), std::slice::from_ref(&off));
    // A block ending on the last base is on the reference; `N` and `D`
    // move the end, `I` and `S` do not.
    let view = View {
        pos: 991,
        cigar: Ok(cigar("5S10M5I")),
        ..View::new()
    };
    assert!(read_cigar(&view).is_empty());
    let view = View {
        pos: 980,
        cigar: Ok(cigar("5M10N7M")),
        ..View::new()
    };
    assert_eq!(read_cigar(&view), [off]);
    // The CIGAR errors come first.
    let view = View {
        pos: 995,
        cigar: Ok(cigar("5M2H5M")),
        ..View::new()
    };
    assert_eq!(read_cigar(&view)[0].0, Type::INVALID_CIGAR);
    assert_eq!(read_cigar(&view)[1].0, Type::CIGAR_MAPS_OFF_REFERENCE);
}

#[test]
fn star_ref_no_maps_off() {
    let view = View {
        reference: RefIndex::Star,
        pos: 995,
        cigar: Ok(cigar("5M2H5M")),
        ..View::new()
    };
    assert_eq!(
        read_cigar(&view),
        [(
            Type::INVALID_CIGAR,
            "Hard clipping operator not at start or end of CIGAR".to_owned()
        )]
    );
}

#[test]
fn op_code_nine_is_invalid_cigar() {
    let view = View {
        cigar: Err(crash("Unrecognized CigarOperator: 9", false)),
        read_len: 0,
        ..View::new()
    };
    assert_eq!(
        read_cigar(&view),
        [(
            Type::INVALID_CIGAR,
            "Unrecognized CigarOperator: 9".to_owned()
        )]
    );
    // Another failure to decode is the record's exception; so is the name.
    let view = View {
        cigar: Err(crash("Range [0, 0 + -1) out of bounds for length 0", false)),
        ..View::new()
    };
    assert!(validate_cigar(&view, &dict()).is_err());
    let view = View {
        name: Err(crash("name", false)),
        ..View::new()
    };
    assert_eq!(validate_cigar(&view, &dict()), Err(crash("name", false)));
}

#[test]
fn mate_cigar_text_decode() {
    assert_eq!(cigar("*"), Vec::new());
    for bad in ["abc", "10", "5Q", "M"] {
        let crash = decode_text_cigar(bad.as_bytes()).expect_err(bad);
        assert!(!crash.in_loop, "{bad}");
    }
    // A length past `Integer.MAX_VALUE` wraps negative: the element throws.
    let crash = decode_text_cigar(b"2147483648M").expect_err("negative");
    assert_eq!(
        crash.message,
        "Cigar element being constructed with negative length: -2147483648 and operation: M"
    );
}

#[test]
fn mate_cigar_presence_sites() {
    let first = View::first();
    assert!(
        validate_mate_cigar(&first, Some(b"10M"), &dict())
            .expect("ok")
            .is_empty()
    );
    assert!(
        validate_mate_cigar(&first, None, &dict())
            .expect("ok")
            .is_empty()
    );
    assert_eq!(
        validate_mate_cigar(&first, Some(b"5M2H5M"), &dict()).expect("ok"),
        [(
            Type::INVALID_CIGAR,
            "Hard clipping operator not at start or end of CIGAR".to_owned()
        )]
    );
    let off = View {
        mate_pos: 995,
        ..View::first()
    };
    assert_eq!(
        validate_mate_cigar(&off, Some(b"10M"), &dict()).expect("ok"),
        [(
            Type::CIGAR_MAPS_OFF_REFERENCE,
            "Mate CIGAR M operator maps off end of reference".to_owned()
        )]
    );
    let mate_unmapped = View {
        flag: 99 | 0x8,
        ..View::first()
    };
    assert_eq!(
        validate_mate_cigar(&mate_unmapped, Some(b"10M"), &dict()).expect("ok"),
        [(
            Type::MATE_CIGAR_STRING_INVALID_PRESENCE,
            "Mate CIGAR String (MC Attribute) present for a read whose mate is unmapped".to_owned()
        )]
    );
    assert_eq!(
        validate_mate_cigar(&View::new(), Some(b"10M"), &dict()).expect("ok"),
        [(
            Type::MATE_CIGAR_STRING_INVALID_PRESENCE,
            "Mate CIGAR String (MC Attribute) present for a read that is not paired".to_owned()
        )]
    );
    // Decoded before anything is checked: unparsable text is the exception.
    assert!(validate_mate_cigar(&first, Some(b"abc"), &dict()).is_err());
    // The mate on `*`: `Cigar.isValid` only.
    let star = View {
        mate: RefIndex::Star,
        mate_pos: 995,
        ..View::first()
    };
    assert!(
        validate_mate_cigar(&star, Some(b"10M"), &dict())
            .expect("ok")
            .is_empty()
    );
}

// W30 Task 3: the sort order, the NM tag's read, E2 and U2, the tags, and the
// record steps in order. Messages and outcomes are Picard 3.5.0's on the
// probes of spec-rules sections 2.2, 3.4, 3.6 to 3.8 and the probes of this
// task (`t3probe`, `t3probe2`, 2026-12-10).

use super::nm::{NmTag, read_nm};
use super::secondary::{e2_errors, u2_error};
use super::sort::SortChecker;
use super::tags::validate_tags;
use crate::interval_ops::{Header, SortOrder};
use crate::validate_sam::reader::{Tag, TagValue};
use crate::validate_sam::testing::{Fields, RawBam, reg2bin, tag_z};

fn header(order: &str) -> Header {
    let text =
        format!("@HD\tVN:1.6\tSO:{order}\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:rg1\tSM:s\tPL:ILLUMINA\n");
    crate::validate_sam::header::decode(&text)
        .map_err(|c| c.message)
        .expect("a header")
        .header
}

fn at(pos: i32) -> View {
    View { pos, ..View::new() }
}

fn no_key(
    _: &crate::sam_order::Libraries,
) -> Result<crate::sam_order::DuplicateKey<'static>, Crash> {
    panic!("no duplicate key outside SO:duplicate")
}

/// The sort check of each `(view, name)` in turn.
fn sort_lines(order: SortOrder, records: &[(View, &str)]) -> Vec<Option<String>> {
    let mut checker = SortChecker::new(order, &header(order.as_str()));
    records
        .iter()
        .map(|(view, name)| {
            checker
                .check(view, Ok(name.as_bytes()), no_key)
                .expect("no exception")
                .map(|(kind, message)| {
                    assert_eq!(kind, Type::RECORD_OUT_OF_ORDER);
                    message
                })
        })
        .collect()
}

#[test]
fn sort_order_rows() {
    // r_order_coord
    assert_eq!(
        sort_lines(SortOrder::Coordinate, &[(at(200), "a"), (at(100), "b")]),
        [
            None,
            Some(
                "The record is out of [coordinate] order, prior read name [a], prior \
                 coodinates [0:200]"
                    .to_owned()
            )
        ]
    );
    // r_order_coord_unmapped_first: `*` sorts last, so an unmapped first
    // record is out of order before a mapped one.
    assert_eq!(
        sort_lines(
            SortOrder::Coordinate,
            &[(View::unmapped(), "u"), (at(100), "b")]
        )[1]
        .as_deref(),
        Some(
            "The record is out of [coordinate] order, prior read name [u], prior coodinates \
             [-1:0]"
        )
    );
    // r_order_queryname
    assert_eq!(
        sort_lines(
            SortOrder::Queryname,
            &[(View::new(), "b"), (View::new(), "a")]
        )[1]
        .as_deref(),
        Some(
            "The record is out of [queryname] order, prior read name [b], prior coodinates \
             [0:100]"
        )
    );
    // r_order_qname_natural: `r10` before `r9` either way.
    assert_eq!(
        sort_lines(
            SortOrder::Queryname,
            &[(View::new(), "r10"), (View::new(), "r9")]
        ),
        [None, None]
    );
    // r_order_unknown and r_order_so_bogus (a bad `SO` decodes as unknown),
    // and unsorted: no comparator.
    for order in [SortOrder::Unknown, SortOrder::Unsorted] {
        assert_eq!(
            sort_lines(order, &[(at(200), "a"), (at(100), "b")]),
            [None, None]
        );
    }
    assert_eq!(header("bogus").sort_order(), SortOrder::Unknown);
}

#[test]
fn previous_is_last_read() {
    // r_order_coord_three: record 3 (200) is compared with record 2 (100),
    // the record just read, not with the largest so far.
    let lines = sort_lines(
        SortOrder::Coordinate,
        &[(at(300), "a"), (at(100), "b"), (at(200), "c")],
    );
    assert_eq!(lines[0], None);
    assert!(
        lines[1]
            .as_deref()
            .is_some_and(|m| m.ends_with("[a], prior coodinates [0:300]"))
    );
    assert_eq!(lines[2], None);
}

#[test]
fn e2_and_u2_rows() {
    let bases = b"ACGTACGTAC";
    let text = |t: &'static [u8]| TagValue::Text(t);
    // r_e2_len: the length, then the first equal base.
    assert_eq!(
        e2_errors(bases, Some(&text(b"ACG"))).expect("no exception"),
        [
            (
                Type::MISMATCH_READ_LENGTH_AND_E2_LENGTH,
                "E2 tag length (3) != read length (10)".to_owned()
            ),
            (
                Type::E2_BASE_EQUALS_PRIMARY_BASE,
                "Secondary base call  (A) == primary base call (A)".to_owned()
            )
        ]
    );
    // r_e2_equal: the first equal base only.
    assert_eq!(
        e2_errors(bases, Some(&text(b"CAGAAAAAAA"))).expect("no exception"),
        [(
            Type::E2_BASE_EQUALS_PRIMARY_BASE,
            "Secondary base call  (G) == primary base call (G)".to_owned()
        )]
    );
    // r_e2_lower: case ignored, printed as written.
    assert_eq!(
        e2_errors(bases, Some(&text(b"agcaaaaaaa"))).expect("no exception")[0].1,
        "Secondary base call  (a) == primary base call (A)"
    );
    // r_u2_len
    assert_eq!(
        u2_error(10, Some(&text(b"###"))).expect("no exception"),
        Some((
            Type::MISMATCH_READ_LENGTH_AND_U2_LENGTH,
            "U2 tag length (3) != read length (10)".to_owned()
        ))
    );
    assert_eq!(u2_error(10, Some(&text(b"##########"))).expect("ok"), None);
    assert_eq!(u2_error(10, None).expect("ok"), None);
}

#[test]
fn e2_no_call_clean() {
    // r_e2_no_call: a no-call on either side is skipped.
    assert!(
        e2_errors(b"ACGTACGTAC", Some(&TagValue::Text(b"NNNNNNNNNN")))
            .expect("ok")
            .is_empty()
    );
    assert!(
        e2_errors(b"NNNNNNNNNN", Some(&TagValue::Text(b"ACGTACGTAC")))
            .expect("ok")
            .is_empty()
    );
    assert!(
        e2_errors(b"A", Some(&TagValue::Text(b".")))
            .expect("ok")
            .is_empty()
    );
}

#[test]
fn e2_short_equal() {
    // r_e2_short_equal: `E2:Z:ACG` over `min(3, 10)` bases, `A` == `A`.
    let errors = e2_errors(b"ACGTACGTAC", Some(&TagValue::Text(b"ACG"))).expect("ok");
    assert_eq!(errors.len(), 2);
    assert_eq!(
        errors[1].1,
        "Secondary base call  (A) == primary base call (A)"
    );
    // A Java byte of 0x80 and up prints as `(char)` of a negative byte.
    let errors = e2_errors(b"A", Some(&TagValue::Text(b"\xe9\xe9"))).expect("ok");
    assert_eq!(errors.len(), 1, "0xE9 equals no base");
    assert!(errors[0].1.contains("(2)"));
}

#[test]
fn e2_not_string_crash() {
    for (e2, u2) in [
        (Some(TagValue::Int(1)), None),
        (None, Some(TagValue::Char(b'A'))),
    ] {
        let crash = e2_errors(b"ACGT", e2.as_ref())
            .and_then(|_| u2_error(4, u2.as_ref()).map(|_| Vec::<(Type, String)>::new()))
            .expect_err("ClassCastException");
        assert!(!crash.in_loop && !crash.swallowable, "{crash:?}");
    }
}

fn tag(name: &[u8; 2], value: TagValue<'static>) -> Tag<'static> {
    Tag { name: *name, value }
}

#[test]
fn tag_rows() {
    // r_tag_too_large
    assert_eq!(
        validate_tags(&[tag(b"XI", TagValue::Long(3_000_000_000))]),
        [(
            Type::TAG_VALUE_TOO_LARGE,
            "Numeric value too large for tag XI".to_owned()
        )]
    );
    // r_cg_z
    assert_eq!(
        validate_tags(&[tag(b"CG", TagValue::Text(b"10M"))]),
        [(
            Type::CG_TAG_FOUND_IN_ATTRIBUTES,
            "The CG Tag should only be used in BAM format to hold a large cigar. It was found \
             containing the value: 10M"
                .to_owned()
        )]
    );
    // Per tag first, then CG once.
    let kinds: Vec<Type> = validate_tags(&[
        tag(b"CG", TagValue::Long(5_000_000_000)),
        tag(b"XI", TagValue::Long(3_000_000_000)),
    ])
    .into_iter()
    .map(|(kind, _)| kind)
    .collect();
    assert_eq!(
        kinds,
        [
            Type::TAG_VALUE_TOO_LARGE,
            Type::TAG_VALUE_TOO_LARGE,
            Type::CG_TAG_FOUND_IN_ATTRIBUTES
        ]
    );
}

#[test]
fn max_int_clean() {
    // r_tag_max_int: 2147483647 is an `Integer`.
    assert!(validate_tags(&[tag(b"XI", TagValue::Int(i32::MAX))]).is_empty());
}

#[test]
fn cg_b_prints_hash_zero() {
    let cg = |kind: u8| {
        validate_tags(&[tag(
            b"CG",
            TagValue::Array {
                kind,
                unsigned: kind.is_ascii_uppercase(),
                values: &[0, 0, 0, 0],
            },
        )])[0]
            .1
            .clone()
    };
    assert!(cg(b'I').ends_with("the value: [I@0"));
    assert!(cg(b'i').ends_with("the value: [I@0"));
    assert!(cg(b'C').ends_with("the value: [B@0"));
    assert!(cg(b's').ends_with("the value: [S@0"));
    assert!(cg(b'f').ends_with("the value: [F@0"));
}

#[test]
fn nm_reads() {
    assert_eq!(read_nm(&[]).expect("ok"), NmTag::Missing);
    assert_eq!(
        read_nm(&[tag(b"NM", TagValue::Int(3))]).expect("ok"),
        NmTag::Value(3)
    );
    // r_nm_float: `Number.longValue()` truncates.
    assert_eq!(
        read_nm(&[tag(b"NM", TagValue::Float(1.9))]).expect("ok"),
        NmTag::Value(1)
    );
    assert_eq!(
        read_nm(&[tag(b"NM", TagValue::Float(-1.9))]).expect("ok"),
        NmTag::Value(-1)
    );
    assert_eq!(
        read_nm(&[tag(b"NM", TagValue::Float(f32::NAN))]).expect("ok"),
        NmTag::Value(0)
    );
}

#[test]
fn nm_crashes_are_not_swallowable() {
    for (value, message) in [
        (
            TagValue::Text(b"0"),
            "Value for tag NM is not Number: class java.lang.String",
        ),
        (
            TagValue::Long(3_000_000_000),
            "Value for tag NM is not in Integer range: 3000000000",
        ),
        (
            TagValue::Float(f32::INFINITY),
            "Value for tag NM is not in Integer range: 9223372036854775807",
        ),
        (
            TagValue::Hex(vec![1]),
            "Value for tag NM is not Number: class [B",
        ),
    ] {
        let crash = read_nm(&[tag(b"NM", value)]).expect_err("RuntimeException");
        assert_eq!(crash.message, message);
        assert!(!crash.swallowable && !crash.in_loop);
    }
}

// End to end: `run_cli` on BAMs written byte by byte.

const HD_RG: &str = "@SQ\tSN:chr1\tLN:1000\n@RG\tID:rg1\tSM:s\tPL:ILLUMINA\n";

/// `run_cli` in VERBOSE on `records` under `@HD SO:<order>`: the status and
/// standard output.
fn run_records(test: &str, order: &str, records: Vec<Fields>, extra: &[&str]) -> (i32, String) {
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-validate-sam-rules-{}-{test}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("scratch");
    let text = format!("@HD\tVN:1.6\tSO:{order}\n{HD_RG}");
    let bam = records
        .into_iter()
        .fold(RawBam::new(&text, &[("chr1", 1000)]), RawBam::record);
    let path = dir.join("in.bam");
    bam.write(&path).expect("BAM");
    let mut args = vec![format!("I={}", path.display())];
    args.extend(extra.iter().map(|a| (*a).to_owned()));
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let status = crate::validate_sam::run_cli(&args, &mut out, &mut err, "validate_sam: ");
    let _ = std::fs::remove_dir_all(&dir);
    (status, String::from_utf8(out).expect("UTF-8"))
}

fn mapped_at(name: &str, pos: i32) -> Fields {
    Fields {
        pos: pos - 1,
        bin: reg2bin(pos - 1, pos + 9),
        ..Fields::mapped(name)
    }
}

fn without_nm(mut fields: Fields) -> Fields {
    fields.tags = tag_z("RG", "rg1");
    fields
}

/// `r_all_steps`: record 2 (`b`, out of order) with `RG:Z:rgX E2:Z:ACG U2:Z:#
/// XI:I:3000000000 XA:Z:a XA:Z:b CG:Z:10M` and no NM.
fn all_steps() -> Vec<Fields> {
    let mut b = mapped_at("b", 100);
    b.tags = [
        tag_z("RG", "rgX"),
        tag_z("E2", "ACG"),
        tag_z("U2", "#"),
        [b"XII".as_slice(), &3_000_000_000u32.to_le_bytes()].concat(),
        tag_z("XA", "a"),
        tag_z("XA", "b"),
        tag_z("CG", "10M"),
    ]
    .concat();
    vec![mapped_at("a", 200), b]
}

const ALL_STEPS: [&str; 9] = [
    "ERROR::READ_GROUP_NOT_FOUND:Record 2, Read name b, RG ID on SAMRecord not found in header: rgX",
    "ERROR::RECORD_OUT_OF_ORDER:Record 2, Read name b, The record is out of [coordinate] order, prior read name [a], prior coodinates [0:200]",
    "WARNING::RECORD_MISSING_READ_GROUP:Read name b, A record is missing a read group",
    "WARNING::MISSING_TAG_NM:Record 2, Read name b, NM tag (nucleotide differences) is missing",
    "ERROR::MISMATCH_READ_LENGTH_AND_E2_LENGTH:Record 2, Read name b, E2 tag length (3) != read length (10)",
    "WARNING::E2_BASE_EQUALS_PRIMARY_BASE:Record 2, Read name b, Secondary base call  (A) == primary base call (A)",
    "ERROR::MISMATCH_READ_LENGTH_AND_U2_LENGTH:Record 2, Read name b, U2 tag length (1) != read length (10)",
    "ERROR::TAG_VALUE_TOO_LARGE:Record 2, Read name b, Numeric value too large for tag XI",
    "ERROR::CG_TAG_FOUND_IN_ATTRIBUTES:Record 2, Read name b, The CG Tag should only be used in BAM format to hold a large cigar. It was found containing the value: 10M",
];

fn lines(text: &[&str]) -> String {
    text.iter().map(|l| format!("{l}\n")).collect()
}

#[test]
fn all_steps_order() {
    let (status, out) = run_records("all_steps", "coordinate", all_steps(), &[]);
    assert_eq!(out, lines(&ALL_STEPS));
    assert_eq!(status, 2);
}

#[test]
fn max_output_stop_in_the_nm_step_is_swallowed_out_of_order() {
    // Picard 3.5.0, `r_all_steps` `MAX_OUTPUT=4`: the stop at the NM line
    // is a `SAMException` the step swallows on a record out of order; the
    // next line throws it again. `MAX_OUTPUT=3` stops at the read group line.
    let (status, out) = run_records("mo4", "coordinate", all_steps(), &["MAX_OUTPUT=4"]);
    let mut expected = lines(&ALL_STEPS[..5]);
    expected.push_str("Maximum output of [4] errors reached.\n");
    assert_eq!(out, expected);
    assert_eq!(status, 2);
    let (status, out) = run_records("mo3", "coordinate", all_steps(), &["MAX_OUTPUT=3"]);
    let mut expected = lines(&ALL_STEPS[..3]);
    expected.push_str("Maximum output of [3] errors reached.\n");
    assert_eq!(out, expected);
    assert_eq!(status, 2);
}

#[test]
fn a_swallowed_stop_leaves_no_maximum_line_when_nothing_follows() {
    // Picard 3.5.0, `SO:coordinate` a@200, b@100 and c@300 without NM:
    // `MAX_OUTPUT=2` swallows the stop at b's NM line; c is in order, its NM
    // line stops the run. `MAX_OUTPUT=1` stops at the order line.
    let records = || {
        vec![
            mapped_at("a", 200),
            without_nm(mapped_at("b", 100)),
            without_nm(mapped_at("c", 300)),
        ]
    };
    let order = "ERROR::RECORD_OUT_OF_ORDER:Record 2, Read name b, The record is out of \
                 [coordinate] order, prior read name [a], prior coodinates [0:200]";
    let nm = |n: u32, name: &str| {
        format!(
            "WARNING::MISSING_TAG_NM:Record {n}, Read name {name}, NM tag (nucleotide \
             differences) is missing"
        )
    };
    let (status, out) = run_records("mo2", "coordinate", records(), &["MAX_OUTPUT=2"]);
    assert_eq!(
        out,
        lines(&[
            order,
            &nm(2, "b"),
            &nm(3, "c"),
            "Maximum output of [2] errors reached."
        ])
    );
    assert_eq!(status, 2);
    let (status, out) = run_records("mo1", "coordinate", records(), &["MAX_OUTPUT=1"]);
    assert_eq!(
        out,
        lines(&[order, "Maximum output of [1] errors reached."])
    );
    assert_eq!(status, 3);
    // Nothing after the swallowed stop: the walk ends with no maximum line.
    let (status, out) = run_records(
        "mo2_two",
        "coordinate",
        records().into_iter().take(2).collect(),
        &["MAX_OUTPUT=2"],
    );
    assert_eq!(out, lines(&[order, &nm(2, "b")]));
    assert_eq!(status, 2);
}

#[test]
fn nm_string_crash_not_swallowed() {
    // r_nm_type_z_out_of_order: the order line, then exit -1 on `NM:Z`.
    let mut b = mapped_at("b", 100);
    b.tags = [tag_z("RG", "rg1"), tag_z("NM", "0")].concat();
    let (status, out) = run_records("nm_z", "coordinate", vec![mapped_at("a", 200), b], &[]);
    assert_eq!(
        out,
        lines(&[
            "ERROR::RECORD_OUT_OF_ORDER:Record 2, Read name b, The record is out of \
                 [coordinate] order, prior read name [a], prior coodinates [0:200]"
        ])
    );
    assert_eq!(status, 255);
}

#[test]
fn nm_too_large_crash() {
    let mut r = Fields::mapped("r1");
    r.tags = [
        tag_z("RG", "rg1"),
        [b"NMI".as_slice(), &3_000_000_000u32.to_le_bytes()].concat(),
    ]
    .concat();
    assert_eq!(
        run_records("nm_large", "unsorted", vec![r], &[]),
        (255, String::new())
    );
}

#[test]
fn nm_missing_and_unmapped_none() {
    let (status, out) = run_records(
        "nm_missing",
        "unsorted",
        vec![without_nm(Fields::mapped("r1"))],
        &[],
    );
    assert_eq!(
        out,
        "WARNING::MISSING_TAG_NM:Record 1, Read name r1, NM tag (nucleotide differences) is missing\n"
    );
    assert_eq!(status, 1);
    // An unmapped record has no NM rule.
    assert_eq!(
        run_records("nm_unmapped", "unsorted", vec![Fields::unmapped("r1")], &[]),
        (0, "No errors found\n".to_owned())
    );
}

#[test]
fn cigar_invalid_skips_nm() {
    // y_no_nm_bad_cigar: `5M2H5M` raises INVALID_CIGAR, so no NM step runs.
    let mut r = without_nm(Fields::mapped("r1"));
    r.cigar = vec![5 << 4, 2 << 4 | 5, 5 << 4];
    let (status, out) = run_records("bad_cigar", "unsorted", vec![r], &[]);
    assert_eq!(
        out,
        "ERROR::INVALID_CIGAR:Record 1, Read name r1, Hard clipping operator not at start or end of CIGAR\n"
    );
    assert_eq!(status, 3);
}

#[test]
fn dup_tag_last_value() {
    // r_dup_rg_tag: `RG:Z:rg1` then `RG:Z:rgX`; the list keeps the last.
    let mut r = Fields::mapped("r1");
    r.tags = [tag_z("RG", "rg1"), b"NMC\0".to_vec(), tag_z("RG", "rgX")].concat();
    let (status, out) = run_records("dup_rg", "unsorted", vec![r], &[]);
    assert_eq!(
        out,
        lines(&[
            "ERROR::READ_GROUP_NOT_FOUND:Record 1, Read name r1, RG ID on SAMRecord not found in header: rgX",
            "WARNING::RECORD_MISSING_READ_GROUP:Read name r1, A record is missing a read group",
        ])
    );
    assert_eq!(status, 2);
}

#[test]
fn duplicate_order_rows() {
    // r_order_duplicate
    let (status, out) = run_records(
        "dup",
        "duplicate",
        vec![mapped_at("a", 200), mapped_at("b", 100)],
        &[],
    );
    assert_eq!(
        out,
        "ERROR::RECORD_OUT_OF_ORDER:Record 2, Read name b, The record is out of [duplicate] \
         order, prior read name [a], prior coodinates [0:200]\n"
    );
    assert_eq!(status, 3);
}

/// An unmapped first-of-pair record at chr1:100 whose mate is mapped there,
/// with no `MC`.
fn unmapped_mate_mapped(name: &str) -> Fields {
    Fields {
        ref_id: 0,
        pos: 99,
        flag: 0x1 | 0x40 | 0x4,
        mate_ref_id: 0,
        mate_pos: 99,
        ..Fields::unmapped(name)
    }
}

#[test]
fn duplicate_unscored_is_not_scored() {
    // r_order_duplicate_unscored (Picard 3.5.0, 2026-12-10): the two
    // unscored records tie in `fileOrderCompare`, which never scores: exit
    // 3 on the two unmatched mates, no exception.
    let (status, out) = run_records(
        "unscored",
        "duplicate",
        vec![unmapped_mate_mapped("a"), unmapped_mate_mapped("b")],
        &[],
    );
    assert_eq!(
        out,
        lines(&[
            "ERROR::MATE_NOT_FOUND:Read name a, Mate not found for paired read",
            "ERROR::MATE_NOT_FOUND:Read name b, Mate not found for paired read",
        ])
    );
    assert_eq!(status, 3);
}

#[test]
fn duplicate_mapped_without_mc_crashes_when_compared() {
    // Picard 3.5.0: a mapped first-of-pair record whose mate is mapped,
    // with no `MC`, throws `Mate CIGAR (Tag MC) not found` at the first
    // comparison that reads it: exit -1, no line, first or second.
    let paired = |name: &str, pos: i32| Fields {
        flag: 0x1 | 0x40,
        mate_ref_id: 0,
        mate_pos: 299,
        ..mapped_at(name, pos)
    };
    for records in [
        vec![paired("a", 100), paired("b", 200)],
        vec![mapped_at("a", 100), paired("b", 200)],
    ] {
        assert_eq!(
            run_records("no_mc", "duplicate", records, &[]),
            (255, String::new())
        );
    }
    // Alone it is never compared.
    let (status, _) = run_records("no_mc_alone", "duplicate", vec![paired("a", 100)], &[]);
    assert_eq!(status, 3);
}
