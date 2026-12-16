use std::cmp::Ordering;

use super::*;
use crate::bam_raw::{Fields, Tags};
use crate::sam_text::{Reader, Stringency};

/// xorshift64: the same keys on every run.
struct Random(u64);

impl Random {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }

    fn pick<T: Copy>(&mut self, items: &[T]) -> T {
        items[self.below(items.len() as u64) as usize]
    }
}

/// Flags htsjdk calls valid for a pair or a fragment, with the other bits
/// drawn at random: a paired record is first or second, never both.
fn valid_flags(random: &mut Random) -> u16 {
    let other = [0, 0x10, 0x100, 0x800, 0x110, 0x400, 0x200, 0x4];
    let pairing = [
        0,
        0x1 | 0x40,
        0x1 | 0x80,
        0x1 | 0x40 | 0x20,
        0x1 | 0x80 | 0x8,
    ];
    random.pick(&pairing) | random.pick(&other)
}

fn record(random: &mut Random, header: &sam::Header) -> RawRecord {
    let names: [&[u8]; 5] = [b"a", b"b", b"a:1", b"B", b"\xe9"];
    let cigars: [&[(u32, u8)]; 4] = [&[(10, 0)], &[(3, 4), (7, 0)], &[(8, 0), (2, 5)], &[]];
    let mut tags = Tags::default();
    if random.below(3) == 0 {
        tags.set(*b"HI", TagValue::Int(random.below(3) as i64));
    }
    if random.below(2) == 0 {
        tags.set(
            *b"RG",
            TagValue::String(random.pick(&[b"rg1".as_slice(), b"rg2", b"rg9"]).to_vec()),
        );
    }
    let flags = valid_flags(random);
    if flags & 0x1 != 0 {
        tags.set(
            *b"MC",
            TagValue::String(random.pick(&[b"10M".as_slice(), b"4S6M", b"6M4H"]).to_vec()),
        );
    }
    let references = header.reference_sequences().len() as i32;
    RawRecord::from_fields(&Fields {
        name: random.pick(&names),
        flags,
        reference_id: random.below(references as u64 + 1) as i32 - 1,
        alignment_start: random.below(4) as i32,
        mapping_quality: random.pick(&[0, 60]),
        cigar: random.pick(&cigars),
        mate_reference_id: random.below(references as u64 + 1) as i32 - 1,
        mate_alignment_start: random.below(3) as i32,
        template_length: random.pick(&[-5, 0, 5]),
        bases: b"",
        qualities: None,
        tags: &tags,
    })
    .expect("a valid record")
}

fn header() -> sam::Header {
    let text = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:1000\n\
                @RG\tID:rg1\tSM:s\tLB:zeta\n@RG\tID:rg2\tSM:s\tLB:Alpha\n@RG\tID:rg3\tSM:s\n";
    Reader::new(text.as_bytes(), Stringency::Strict, None)
        .expect("header")
        .header()
        .expect("header")
}

/// `compare` is a total preorder over `keys`: antisymmetric, transitive,
/// and its ties form classes.
fn assert_total_preorder<K>(keys: &[K], compare: impl Fn(&K, &K) -> Ordering) {
    for a in keys {
        assert_eq!(compare(a, a), Ordering::Equal);
        for b in keys {
            let ab = compare(a, b);
            assert_eq!(compare(b, a), ab.reverse(), "antisymmetry");
            for c in keys {
                let bc = compare(b, c);
                let ac = compare(a, c);
                if ab != Ordering::Greater && bc != Ordering::Greater {
                    assert_ne!(ac, Ordering::Greater, "transitivity");
                }
                if ab == Ordering::Equal && bc == Ordering::Equal {
                    assert_eq!(ac, Ordering::Equal, "ties form classes");
                }
            }
        }
    }
}

#[test]
fn every_order_is_a_total_preorder_on_random_keys() {
    let header = header();
    let libraries = Libraries::new(&header);
    let mut random = Random(0x9e37_79b9_7f4a_7c15);
    let records: Vec<RawRecord> = (0..90).map(|_| record(&mut random, &header)).collect();

    let coordinate: Vec<CoordinateKey> = records.iter().map(CoordinateKey::of).collect();
    assert_total_preorder(&coordinate, CoordinateKey::compare);

    let queryname: Vec<QuerynameKey> = records
        .iter()
        .map(|record| QuerynameKey::of(record).expect("integer HI"))
        .collect();
    assert_total_preorder(&queryname, QuerynameKey::compare);

    let duplicate: Vec<DuplicateKey> = records
        .iter()
        .map(|record| DuplicateKey::of(record, &libraries).expect("MC present"))
        .collect();
    assert_total_preorder(&duplicate, DuplicateKey::compare);

    // The record forms and `Order::compare` agree with the keys.
    for a in &records {
        for b in &records {
            let by_key = CoordinateKey::of(a).compare(&CoordinateKey::of(b));
            assert_eq!(coordinate_order(a, b), by_key);
            assert_eq!(
                Order::Coordinate.compare(a, b, &libraries).expect("order"),
                by_key
            );
            assert_eq!(
                Order::Queryname.compare(a, b, &libraries).expect("order"),
                queryname_order(a, b)
            );
            assert_eq!(
                Order::Unsorted.compare(a, b, &libraries).expect("order"),
                Ordering::Equal
            );
        }
    }
}

#[test]
fn a_stable_sort_by_each_order_leaves_ties_in_input_order() {
    let header = header();
    let mut random = Random(42);
    let records: Vec<RawRecord> = (0..200).map(|_| record(&mut random, &header)).collect();
    let mut indexed: Vec<(usize, CoordinateKey)> =
        records.iter().map(CoordinateKey::of).enumerate().collect();
    indexed.sort_by(|a, b| a.1.compare(&b.1));
    for pair in indexed.windows(2) {
        let order = pair[0].1.compare(&pair[1].1);
        assert_ne!(order, Ordering::Greater);
        if order == Ordering::Equal {
            assert!(pair[0].0 < pair[1].0);
        }
    }
}

fn key(name: &'static [u8], flags: u16, hit_index: Option<i64>) -> QuerynameKey<'static> {
    QuerynameKey::new(name, flags, hit_index)
}

#[test]
fn queryname_follows_the_flag_rules_of_htsjdk() {
    let less = |a: QuerynameKey, b: QuerynameKey| {
        assert_eq!(a.compare(&b), Ordering::Less);
        assert_eq!(b.compare(&a), Ordering::Greater);
    };
    less(key(b"a", 0x10, None), key(b"b", 0, None));
    // Upper case sorts before lower case, and a byte above 127 last.
    less(key(b"B", 0, None), key(b"a", 0, None));
    less(key(b"z", 0, None), key(b"\xe9", 0, None));
    less(key(b"a", 0, None), key(b"a:1", 0, None));
    less(key(b"a", 0x41, None), key(b"a", 0, None));
    less(key(b"a", 0x41, None), key(b"a", 0x81, None));
    less(key(b"a", 0x41, None), key(b"a", 0x51, None));
    less(key(b"a", 0x41, None), key(b"a", 0x141, None));
    less(key(b"a", 0x41, None), key(b"a", 0x841, None));
    less(key(b"a", 0x841, None), key(b"a", 0x141, None));
    less(key(b"a", 0x41, None), key(b"a", 0x41, Some(0)));
    less(key(b"a", 0x41, Some(1)), key(b"a", 0x41, Some(2)));
    assert_eq!(
        key(b"a", 0x41, None).compare(&key(b"a", 0x441, None)),
        Ordering::Equal
    );
}

#[test]
fn queryname_is_not_an_order_outside_valid_flags_as_in_htsjdk() {
    // Paired, first and second at once: each sorts before the other.
    let both = key(b"a", 0x1 | 0x40 | 0x80, None);
    assert_eq!(both.compare(&both.clone()), Ordering::Less);
}

#[test]
fn coordinate_puts_no_reference_last_and_ignores_its_start() {
    let build = |reference_id, start, flags| CoordinateKey {
        reference_id,
        start,
        flags,
        name: Cow::Borrowed(b"r".as_slice()),
        mapping_quality: 0,
        mate_reference_id: -1,
        mate_start: 0,
        template_length: 0,
    };
    assert_eq!(build(1, 5, 0).compare(&build(-1, 0, 0)), Ordering::Less);
    assert_eq!(build(0, 9, 0).compare(&build(1, 1, 0)), Ordering::Less);
    assert_eq!(
        build(0, 5, 0x10).compare(&build(0, 5, 0)),
        Ordering::Greater
    );
    assert_eq!(build(0, 5, 0x10).compare(&build(0, 6, 0)), Ordering::Less);
    assert_eq!(
        build(-1, 7, 0).file_order(&build(-1, 3, 0)),
        Ordering::Equal
    );
    // Then the flags as numbers.
    assert_eq!(
        build(0, 5, 0x400).compare(&build(0, 5, 0)),
        Ordering::Greater
    );
}

#[test]
fn hit_index_reads_as_get_integer_attribute_reads_it() {
    let header = header();
    let with = |value: TagValue| {
        let mut tags = Tags::default();
        tags.set(*b"HI", value);
        let record = RawRecord::from_fields(&Fields {
            name: b"r",
            flags: 4,
            reference_id: -1,
            alignment_start: 0,
            mapping_quality: 0,
            cigar: &[],
            mate_reference_id: -1,
            mate_alignment_start: 0,
            template_length: 0,
            bases: b"",
            qualities: None,
            tags: &tags,
        })
        .expect("record");
        hit_index(&record)
    };
    assert_eq!(header.reference_sequences().len(), 2);
    assert_eq!(with(TagValue::Int(3)).expect("int"), Some(3));
    assert_eq!(with(TagValue::Float(2.9)).expect("float"), Some(2));
    let text = |value| with(value).expect_err("no number").to_string();
    assert_eq!(
        text(TagValue::String(b"1".to_vec())),
        "Value for tag HI is not Number: class java.lang.String"
    );
    assert_eq!(
        text(TagValue::Int(3_000_000_000)),
        "Value for tag HI is not in Integer range"
    );
}

#[test]
fn libraries_number_the_names_in_tree_set_order() {
    let libraries = Libraries::new(&header());
    // "Alpha" < "Unknown Library" < "zeta".
    assert_eq!(libraries.id(Some(b"rg2")), 1);
    assert_eq!(libraries.id(None), 2);
    assert_eq!(libraries.id(Some(b"rg3")), 2);
    assert_eq!(libraries.id(Some(b"rg9")), 2);
    assert_eq!(libraries.id(Some(b"rg1")), 3);
}

#[test]
fn the_duplicate_key_needs_the_mate_cigar_and_scores_both_ends() {
    let header = header();
    let libraries = Libraries::new(&header);
    let build = |flags: u16, cigar: &[(u32, u8)], mate_cigar: Option<&[u8]>| {
        let mut tags = Tags::default();
        if let Some(text) = mate_cigar {
            tags.set(*b"MC", TagValue::String(text.to_vec()));
        }
        RawRecord::from_fields(&Fields {
            name: b"r",
            flags,
            reference_id: 0,
            alignment_start: 100,
            mapping_quality: 60,
            cigar,
            mate_reference_id: 1,
            mate_alignment_start: 300,
            template_length: 0,
            bases: b"",
            qualities: None,
            tags: &tags,
        })
        .expect("record")
    };
    let missing = build(0x41, &[(10, 0)], None);
    let error = DuplicateKey::of(&missing, &libraries).expect_err("no MC");
    assert!(error.to_string().contains("Mate CIGAR (Tag MC) not found"));

    // An unmapped record with a mapped mate and no MC has a key: htsjdk
    // reads its mate CIGAR only to score it, against a record that ties
    // with it in the file order.
    let unmapped = build(0x45, &[], None);
    let key = DuplicateKey::of(&unmapped, &libraries).expect("a key without MC");
    assert!(key.unscored);
    assert_eq!((key.score, key.mate_coordinate), (0, -1));
    let mut alone = Scoring::default();
    alone.next(&key).expect("one record is never scored");
    let elsewhere = DuplicateKey {
        read_coordinate: key.read_coordinate + 1,
        ..key.clone()
    };
    alone.next(&elsewhere).expect("no tie, no score");
    let error = alone.next(&elsewhere).expect_err("a tie is scored");
    assert!(
        error
            .to_string()
            .contains("Mate CIGAR (Tag MC) not found: r")
    );
    let packed = DuplicateKey::unpacked_flags(key.packed_flags());
    assert_eq!(packed, Some((0x45, true)));
    assert_eq!(DuplicateKey::unpacked_flags(1 << 17), None);

    // Forward read, reverse mate: 5S10M at 100, mate 4S6M2H at 300.
    let forward = build(0x61, &[(5, 4), (10, 0)], Some(b"4S6M2H"));
    let key = DuplicateKey::of(&forward, &libraries).expect("key");
    assert_eq!(key.read_coordinate, 95);
    assert_eq!(key.mate_reference_id, 1);
    assert_eq!(key.mate_coordinate, 300 + 6 - 1 + 2);
    assert_eq!(key.score, 16);
    assert_eq!(key.library, 2);

    // A reverse fragment sorts by its unclipped end; QC failure costs 16384.
    let reverse = build(0x210, &[(10, 0), (3, 4)], None);
    let key = DuplicateKey::of(&reverse, &libraries).expect("key");
    assert_eq!(key.read_coordinate, 112);
    assert_eq!((key.mate_reference_id, key.mate_coordinate), (-1, -1));
    assert_eq!(key.score, 10 - 16384);
}

#[test]
fn orders_parse_and_name_themselves() {
    for order in [
        Order::Unsorted,
        Order::Queryname,
        Order::Coordinate,
        Order::Duplicate,
    ] {
        assert_eq!(Order::parse(order.name()), Some(order));
    }
    assert_eq!(Order::parse("unknown"), None);
}

#[test]
fn the_set_order_collapses_a_fragment_into_pairs_on_its_strand() {
    let key = |flags: u16, mate_coordinate: i32| DuplicateKey {
        library: 1,
        reference_id: 0,
        read_coordinate: 100,
        flags,
        mate_reference_id: if flags & 0x8 == 0 && flags & 0x1 != 0 {
            0
        } else {
            -1
        },
        mate_coordinate,
        score: 0,
        unscored: false,
        read_group: None,
        name: std::borrow::Cow::Borrowed(b"r"),
    };
    // FF (0x1), FR (0x21), a mate-unmapped F (0x9) and a fragment F (0).
    let (ff, fr, f, fragment) = (key(0x1, 200), key(0x21, 200), key(0x9, -1), key(0, -1));
    let (rf, rr, r) = (key(0x11, 200), key(0x31, 200), key(0x19, -1));
    for (a, b) in [(&f, &ff), (&f, &fr), (&fragment, &fr), (&r, &rf), (&r, &rr)] {
        assert_eq!(a.set_order(b), Ordering::Equal);
        assert_eq!(b.set_order(a), Ordering::Equal);
    }
    // The full order keeps them apart, and the collapse is not transitive.
    assert_eq!(f.compare(&fr), Ordering::Greater);
    assert_eq!(ff.set_order(&fr), Ordering::Less);
    assert_eq!(f.set_order(&rf), Ordering::Less);
    assert_eq!(r.set_order(&fr), Ordering::Greater);
    // A pair's mate coordinate splits sets; a fragment's has none to split.
    assert_eq!(fr.set_order(&key(0x21, 300)), Ordering::Less);
    assert_eq!(f.set_order(&key(0x21, 300)), Ordering::Equal);
    // The pairing tie-breaks of the sort are left out.
    assert_eq!(f.set_order(&fragment), Ordering::Equal);
    assert_ne!(f.compare(&fragment), Ordering::Equal);
}

/// A record for the scoring tests: `flags`, 4 bases at 100 on chr 0, the
/// given qualities and tags.
fn scored_record(name: &str, flags: u16, quals: &[u8], tags: &[u8]) -> RawRecord {
    crate::bam_raw::build(name, flags, 0, 99, &[(4, 0)], quals, tags)
}

#[test]
fn of_scored_sum_of_base_qualities() {
    let libraries = Libraries::default();
    let quals = [10u8, 15, 30, 40];
    let record = scored_record("r", 0x1 | 0x40, &quals, b"MCZ50M\0");
    let key =
        DuplicateKey::of_scored(&record, &libraries, ScoringStrategy::SumOfBaseQualities).unwrap();
    // 15 + 30 + 40; the mate's CIGAR adds nothing.
    assert_eq!(key.score, 85);
    // The mate's unclipped start: its position 0 here.
    assert_eq!(key.mate_coordinate, 0);
    let failed = scored_record("r", 0x1 | 0x40 | 0x200, &quals, b"MCZ50M\0");
    let key =
        DuplicateKey::of_scored(&failed, &libraries, ScoringStrategy::SumOfBaseQualities).unwrap();
    assert_eq!(key.score, 85 - 16384);
    let missing = scored_record("r", 0, &[0xff; 4], b"");
    let key =
        DuplicateKey::of_scored(&missing, &libraries, ScoringStrategy::SumOfBaseQualities).unwrap();
    assert_eq!(key.score, 0);
    // An unmapped record with a mapped mate and no `MC` is scored.
    let unmapped = scored_record("u", 0x1 | 0x4 | 0x80, &quals, b"");
    let key = DuplicateKey::of_scored(&unmapped, &libraries, ScoringStrategy::SumOfBaseQualities)
        .unwrap();
    assert!(!key.unscored);
    assert_eq!(key.score, 85);
}

#[test]
fn of_scored_random() {
    let libraries = Libraries::default();
    let record = scored_record("A", 0x1 | 0x40, &[30; 4], b"MCZ20M\0");
    let mate = scored_record("A", 0x1 | 0x80, &[2; 4], b"MCZ4M\0");
    let random = |r: &RawRecord| {
        DuplicateKey::of_scored(r, &libraries, ScoringStrategy::Random)
            .unwrap()
            .score
    };
    let expected = (crate::java_random::Murmur3::new(1).hash_bytes(b"A") & 0x3FFF) as i16 + 8192;
    assert_eq!(random(&record), expected);
    assert_eq!(random(&mate), expected);
}

#[test]
fn of_scored_mc_missing_names_read() {
    let libraries = Libraries::default();
    let record = scored_record("noMC", 0x1 | 0x40, &[30; 4], b"");
    for strategy in [
        ScoringStrategy::SumOfBaseQualities,
        ScoringStrategy::TotalMappedReferenceLength,
        ScoringStrategy::Random,
    ] {
        let error = DuplicateKey::of_scored(&record, &libraries, strategy).unwrap_err();
        assert_eq!(error.to_string(), "Mate CIGAR (Tag MC) not found: noMC");
    }
    // Under TMRL an unmapped record with a mapped mate and no `MC` fails
    // where it is scored, naming the strategy for Simple's sort.
    let unmapped = scored_record("u", 0x1 | 0x4 | 0x80, &[30; 4], b"");
    let mapped = scored_record("u", 0x1 | 0x8 | 0x40, &[30; 4], b"");
    let tmrl = ScoringStrategy::TotalMappedReferenceLength;
    let a = DuplicateKey::of_scored(&unmapped, &libraries, tmrl).unwrap();
    let b = DuplicateKey::of_scored(&mapped, &libraries, tmrl).unwrap();
    assert!(a.unscored);
    let mut scoring = Scoring::naming_strategy();
    scoring.next(&b).unwrap();
    // The two ends tie in the file order, so htsjdk scores them.
    assert_eq!(a.file_order(&b), Ordering::Equal);
    let error = scoring.next(&a).unwrap_err();
    assert_eq!(
        error.to_string(),
        "Read u has a mapped mate but no mate cigar (\"MC\") tag, which \
         DUPLICATE_SCORING_STRATEGY=TOTAL_MAPPED_REFERENCE_LENGTH needs"
    );
    let mut plain = Scoring::default();
    plain.next(&b).unwrap();
    assert_eq!(
        plain.next(&a).unwrap_err().to_string(),
        "Mate CIGAR (Tag MC) not found: u"
    );
}

#[test]
fn of_is_still_tmrl() {
    let libraries = Libraries::default();
    let record = scored_record("r", 0x1 | 0x40 | 0x200, &[40; 4], b"MCZ30M5S\0");
    let of = DuplicateKey::of(&record, &libraries).unwrap();
    let scored = DuplicateKey::of_scored(
        &record,
        &libraries,
        ScoringStrategy::TotalMappedReferenceLength,
    )
    .unwrap();
    assert_eq!(of, scored);
    // 4 + 30, then the QC discount.
    assert_eq!(of.score, 34 - 16384);
    let unmapped = scored_record("u", 0x1 | 0x4 | 0x80, &[30; 4], b"");
    assert!(DuplicateKey::of(&unmapped, &libraries).unwrap().unscored);
}
