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
    fn cigar_len(&self) -> usize {
        self.cigar.as_ref().map_or(1, Vec::len)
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
