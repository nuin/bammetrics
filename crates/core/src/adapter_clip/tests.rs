use super::*;
use crate::bam_raw::{Fields, Tags};
use crate::sequence::reverse_complement;

const IDX3: &str = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACAAAAAAAAATCTCGTATGCCGTCTTCTGCTTG";
const PE3: &str = "AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG";
const INSERT: &str = "TTGACCATGCAGGTACCTTAGCGATGCATTGCAGTCATGCAACTGGTACCA";
const FILLER: &str = "CATGGTCAACTTGCAGCTAGGCTTAACGGTTCAAGCTTAGGCATTCGATC";

fn defaults() -> MarkerOptions {
    MarkerOptions {
        adapter_length: DEFAULT_ADAPTER_LENGTH,
        min_match_se: MIN_MATCH_BASES,
        min_match_pe: MIN_MATCH_PE_BASES,
        max_error_se: MAX_ERROR_RATE,
        max_error_pe: MAX_PE_ERROR_RATE,
        prune_after: DEFAULT_PRUNE_AFTER,
        keep: DEFAULT_NUM_ADAPTERS_TO_KEEP,
    }
}

fn default_pairs() -> Vec<AdapterPair> {
    [
        IlluminaAdapterPair::Indexed,
        IlluminaAdapterPair::DualIndexed,
        IlluminaAdapterPair::PairedEnd,
    ]
    .iter()
    .map(|p| p.pair())
    .collect()
}

/// A read of `length` bases: `offset` insert bases, then `adapter`, then filler.
fn read(offset: usize, adapter: &str, length: usize) -> Vec<u8> {
    let text = format!("{}{adapter}{FILLER}{FILLER}{FILLER}", &INSERT[..offset]);
    text.as_bytes()[..length].to_vec()
}

fn mutate(mut bases: Vec<u8>, at: &[usize]) -> Vec<u8> {
    for &i in at {
        bases[i] = match bases[i] {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
    }
    bases
}

fn five_ro() -> Vec<u8> {
    reverse_complement(IlluminaAdapterPair::PairedEnd.five_prime().as_bytes())
}

/// Read 1 with PAIRED_END's 3' adapter at `off`, read 2 with the 5' read-order adapter.
fn pair_reads(off: usize) -> (Vec<u8>, Vec<u8>) {
    let insert = INSERT.as_bytes()[..off].to_vec();
    let r1 = read(off, PE3, 50);
    let mut r2 = reverse_complement(&insert);
    r2.extend_from_slice(&five_ro());
    r2.extend_from_slice(FILLER.as_bytes());
    r2.truncate(50);
    (r1, r2)
}

fn marker(prune_after: i32) -> AdapterMarker {
    let opts = MarkerOptions {
        prune_after,
        ..defaults()
    };
    AdapterMarker::new(&default_pairs(), &opts).unwrap()
}

#[test]
fn truncated_defaults_merge_indexed_and_dual_indexed() {
    let m = marker(100);
    let list = m.adapters();
    assert_eq!(list.len(), 2);
    assert_eq!(list[0].three_prime, b"AGATCGGAAGAGCACACGTCTGAACTCCAG");
    assert_eq!(
        list[0].five_prime_read_order,
        b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAG"
    );
    assert_eq!(
        list[0].five_prime,
        reverse_complement(b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAG")
    );
    assert_eq!(list[1].three_prime, b"AGATCGGAAGAGCGGTTCAGCAGGAATGCC");
}

#[test]
fn truncation_drops_trailing_no_calls() {
    let opts = defaults();
    let m = AdapterMarker::new(&[IlluminaAdapterPair::Fluidigm.pair()], &opts).unwrap();
    assert_eq!(m.adapters()[0].three_prime, b"AGACCAAGTCTCTGCTACCGTA");
}

#[test]
fn truncation_at_12_merges_pairs() {
    let opts = MarkerOptions {
        adapter_length: 12,
        ..defaults()
    };
    let all: Vec<AdapterPair> = IlluminaAdapterPair::ALL.iter().map(|p| p.pair()).collect();
    let m = AdapterMarker::new(&all, &opts).unwrap();
    let list = m.adapters();
    assert_eq!(list.len(), 5);
    assert_eq!(list[0].three_prime, b"AGATCGGAAGAG");
    assert_eq!(list[0].five_prime_read_order, b"AGATCGGAAGAG");
    for name in ["PAIRED_END", "INDEXED", "SINGLE_END", "DUAL_INDEXED"] {
        assert!(list[0].name.contains(name), "{}", list[0].name);
    }
    assert_eq!(list[1].three_prime, b"CTGTCTCTTATA");
    assert!(list[1].name.contains("NEXTERA_V1") && list[1].name.contains("NEXTERA_V2"));
    assert!(list[2].name.contains("FLUIDIGM"));
}

#[test]
fn single_end_offsets() {
    let m = marker(100);
    let adapters = m.adapters();
    let xt = |off: usize| {
        trim_single(
            &read(off, IDX3, 50),
            MIN_MATCH_BASES,
            MAX_ERROR_RATE,
            adapters,
        )
        .map(|t| t.1)
    };
    for (off, want) in [(0, 1), (10, 11), (20, 21), (30, 31), (37, 38), (38, 39)] {
        assert_eq!(xt(off), Some(want), "offset {off}");
    }
    for off in [39, 40, 45] {
        assert_eq!(xt(off), None, "offset {off}");
    }
    let whole =
        |n: usize| trim_single(&read(0, IDX3, n), MIN_MATCH_BASES, MAX_ERROR_RATE, adapters);
    assert_eq!(whole(10), None);
    assert_eq!(whole(12), Some((0, 1)));
    let pe = trim_single(
        &read(15, PE3, 50),
        MIN_MATCH_BASES,
        MAX_ERROR_RATE,
        adapters,
    );
    assert_eq!(pe, Some((1, 16)));
}

#[test]
fn error_rate_truncates_toward_zero() {
    let adapters = marker(100).adapters().to_vec();
    let three = mutate(read(20, IDX3, 50), &[22, 25, 28]);
    let four = mutate(read(20, IDX3, 50), &[22, 25, 28, 31]);
    assert_eq!(
        trim_single(&three, 12, 0.1, &adapters).map(|t| t.1),
        Some(21)
    );
    assert_eq!(trim_single(&four, 12, 0.1, &adapters).map(|t| t.1), None);
    let one = mutate(read(20, IDX3, 50), &[22]);
    assert_eq!(trim_single(&one, 12, 0.0, &adapters).map(|t| t.1), None);
}

#[test]
fn adapter_n_skipped_read_n_mismatches() {
    let adapter = b"AGATCGGNNGAGCA";
    let mut bases = read(20, "AGATCGGTTGAGCA", 40);
    assert_eq!(
        find_index_of_clip_sequence(&bases, adapter, 12, 0.0),
        Some(20)
    );
    bases[22] = b'N';
    assert_eq!(find_index_of_clip_sequence(&bases, adapter, 12, 0.0), None);
    assert_eq!(
        find_index_of_clip_sequence(&bases, adapter, 12, 0.1),
        Some(20)
    );
}

#[test]
fn lower_case_bases_match() {
    let bases = read(20, IDX3, 50).to_ascii_lowercase();
    assert_eq!(
        find_index_of_clip_sequence(&bases, &IDX3.as_bytes()[..30], 12, 0.1),
        Some(20)
    );
    let lower_adapter = b"agatcggaagagcacacg";
    assert_eq!(
        find_index_of_clip_sequence(&read(20, IDX3, 50), lower_adapter, 12, 0.1),
        Some(20)
    );
}

#[test]
fn min_match_zero_matches_past_read_end() {
    let bases = FILLER.as_bytes()[..30].to_vec();
    assert_eq!(
        find_index_of_clip_sequence(&bases, b"AGATCGGAAGAG", 0, 0.1),
        Some(30)
    );
    assert_eq!(
        trim_single(&bases, 0, 0.1, &default_pairs()).map(|t| t.1),
        Some(31)
    );
    assert_eq!(
        find_index_of_clip_sequence(b"", b"AGATCGGAAGAG", 1, 0.1),
        None
    );
    assert_eq!(
        find_index_of_clip_sequence(b"", b"AGATCGGAAGAG", 0, 0.1),
        Some(0)
    );
}

#[test]
fn pair_offsets() {
    let adapters = marker(100).adapters().to_vec();
    let trim = |r1: &[u8], r2: &[u8]| {
        let c = trim_pair(r1, r2, MIN_MATCH_PE_BASES, MAX_PE_ERROR_RATE, &adapters);
        (c.xt1, c.xt2)
    };
    for (off, want) in [(10, 11), (30, 31), (44, 45)] {
        let (r1, r2) = pair_reads(off);
        assert_eq!(trim(&r1, &r2), (Some(want), Some(want)), "both at {off}");
    }
    let random = FILLER.as_bytes()[..50].to_vec();
    for (off, want) in [(20, Some(21)), (38, Some(39)), (39, None), (40, None)] {
        let (r1, _) = pair_reads(off);
        assert_eq!(trim(&r1, &random), (want, want), "read 1 only at {off}");
    }
    let (_, r2) = pair_reads(20);
    assert_eq!(
        trim(&random, &r2),
        (Some(21), Some(21)),
        "read 2 only at 20"
    );
    // pe_diff: read 1 PAIRED_END 3' at 20, read 2 5' at 30: the first pair matched read 2 alone.
    let diff1 = read(20, PE3, 50);
    let mut diff2 = INSERT.as_bytes()[..30].to_vec();
    diff2.extend_from_slice(&five_ro());
    diff2.truncate(50);
    let clip = trim_pair(
        &diff1,
        &diff2,
        MIN_MATCH_PE_BASES,
        MAX_PE_ERROR_RATE,
        &adapters,
    );
    assert_eq!(
        (clip.matched, clip.xt1, clip.xt2),
        (Some(0), Some(31), Some(31))
    );
    let (r1, r2) = pair_reads(20);
    assert_eq!(trim(&r1, &r2[..15]), (Some(21), None), "read 2 of 15 bases");
}

#[test]
fn negative_strand_matched_in_read_order() {
    let (r1, r2) = pair_reads(25);
    let stored = reverse_complement(&r2);
    let tags = Tags::default();
    let record = |flags: u16, bases: &[u8]| {
        RawRecord::from_fields(&Fields {
            name: b"pe_neg2_off25",
            flags,
            reference_id: -1,
            alignment_start: 0,
            mapping_quality: 0,
            cigar: &[],
            mate_reference_id: -1,
            mate_alignment_start: 0,
            template_length: 0,
            bases,
            qualities: None,
            tags: &tags,
        })
        .unwrap()
    };
    let first = record(77, &r1);
    let second = record(157, &stored);
    assert_eq!(read_order_bases(&second), r2);
    assert_eq!(read_order_bases(&first), r1);
    let mut m = marker(100);
    assert_eq!(
        m.mark_pair(&read_order_bases(&first), &read_order_bases(&second)),
        (Some(26), Some(26))
    );
    // Read 2 alone, matched only once its bases are in read order.
    let random = FILLER.as_bytes()[..50].to_vec();
    let clip = trim_pair(&random, &read_order_bases(&second), 6, 0.1, m.adapters());
    assert_eq!((clip.xt1, clip.xt2), (Some(26), Some(26)));
    let clip = trim_pair(&random, &stored, 6, 0.1, m.adapters());
    assert_eq!((clip.xt1, clip.xt2), (None, None));
}

fn prune_bases() -> Vec<Vec<u8>> {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/data/illumina_adapters/prune.sam"
    );
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with('@'))
        .map(|line| line.split('\t').nth(9).unwrap().as_bytes().to_vec())
        .collect()
}

#[test]
fn prune_order() {
    let bases = prune_bases();
    assert_eq!(bases.len(), 12);
    // Picard 3.5.0 on prune.sam: the reads that keep XT:i:21.
    let cases: [(i32, &[usize]); 4] = [
        (3, &[0, 1, 2, 4, 6]),
        (5, &[0, 1, 2, 3, 4, 6]),
        (6, &[0, 1, 2, 3, 4, 6]),
        (-1, &[0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]),
    ];
    for (apt, kept) in cases {
        let mut m = marker(apt);
        let xts: Vec<Option<i32>> = bases.iter().map(|b| m.mark_single(b)).collect();
        let tagged: Vec<usize> = (0..12).filter(|&i| xts[i].is_some()).collect();
        assert_eq!(tagged, kept, "APT {apt}");
        assert!(xts.iter().flatten().all(|&xt| xt == 21));
    }
    let mut m = marker(6);
    for b in &bases {
        m.mark_single(b);
    }
    assert_eq!(m.adapters().len(), 1);
    assert!(m.adapters()[0].name.contains("INDEXED"));
}

#[test]
fn prune_tie_goes_to_later_hash_order() {
    let m = marker(100);
    let bucket = |p: &AdapterPair| {
        let h = pair_hash(p);
        (h ^ ((h as u32) >> 16) as i32) & 15
    };
    assert_eq!(bucket(&m.adapters()[0]), 13, "INDEXED|DUAL_INDEXED");
    assert_eq!(bucket(&m.adapters()[1]), 8, "PAIRED_END");
    // PAIRED_END seen first, then INDEXED: a 2:2 tie at APT 4 still keeps INDEXED.
    let idx = read(20, IDX3, 50);
    let pe = read(20, PE3, 50);
    let mut m = marker(4);
    let xts: Vec<Option<i32>> = [&pe, &idx, &pe, &idx, &pe]
        .iter()
        .map(|b| m.mark_single(b))
        .collect();
    assert_eq!(xts, [Some(21), Some(21), Some(21), Some(21), None]);
    assert_eq!(m.adapters().len(), 1);
    assert_eq!(
        m.adapters()[0].three_prime,
        b"AGATCGGAAGAGCACACGTCTGAACTCCAG"
    );
    // INDEXED seen first: the tie at a PAIRED_END call strips it.
    let mut m = marker(4);
    let xts: Vec<Option<i32>> = [&idx, &pe, &idx, &pe]
        .iter()
        .map(|b| m.mark_single(b))
        .collect();
    assert_eq!(xts, [Some(21), Some(21), Some(21), None]);
}

#[test]
fn keep_two_holds_one_of_a_tie_and_the_next() {
    let opts = MarkerOptions {
        prune_after: 5,
        keep: 2,
        ..defaults()
    };
    let pairs = [
        IlluminaAdapterPair::Indexed.pair(),
        IlluminaAdapterPair::PairedEnd.pair(),
        IlluminaAdapterPair::SingleEnd.pair(),
    ];
    let mut m = AdapterMarker::new(&pairs, &opts).unwrap();
    let se = read(20, IlluminaAdapterPair::SingleEnd.three_prime(), 50);
    let idx = read(20, IDX3, 50);
    let pe = read(20, PE3, 50);
    // Counts INDEXED 2, PAIRED_END 2, SINGLE_END 1: the tie keeps INDEXED (later in hash
    // order), and SINGLE_END takes the second place.
    let xts: Vec<Option<i32>> = [&idx, &pe, &idx, &pe, &se, &pe, &idx, &se]
        .iter()
        .map(|b| m.mark_single(b))
        .collect();
    assert_eq!(
        xts,
        [
            Some(21),
            Some(21),
            Some(21),
            Some(21),
            Some(21),
            None,
            Some(21),
            Some(21)
        ]
    );
    let kept: Vec<&str> = m.adapters().iter().map(|p| p.name.as_str()).collect();
    assert_eq!(kept, ["truncated INDEXED", "truncated SINGLE_END"]);
}

#[test]
fn keep_zero_fails() {
    let opts = MarkerOptions {
        keep: 0,
        ..defaults()
    };
    let err = AdapterMarker::new(&default_pairs(), &opts).unwrap_err();
    assert_eq!(err.to_string(), "numAdaptersToKeep should be positive: 0");
}

#[test]
fn names_parse_case_sensitively() {
    assert_eq!(
        IlluminaAdapterPair::parse("NEXTERA_V1"),
        Some(IlluminaAdapterPair::NexteraV1)
    );
    assert_eq!(IlluminaAdapterPair::parse("nextera_v1"), None);
    for pair in IlluminaAdapterPair::ALL {
        assert_eq!(IlluminaAdapterPair::parse(pair.name()), Some(pair));
    }
    assert_eq!(IlluminaAdapterPair::ALL[0].name(), "PAIRED_END");
    assert_eq!(IlluminaAdapterPair::ALL[8].name(), "ALTERNATIVE_SINGLE_END");
    assert_eq!(
        AdapterPair::custom(b"ACGT", b"TTT").name,
        "Custom adapter pair"
    );
    assert_eq!(
        AdapterPair::custom(b"AACG", b"TTT").five_prime_read_order,
        b"CGTT"
    );
}

#[test]
fn adapter_utility_strings_match_enum() {
    use IlluminaAdapterPair::{Indexed, PairedEnd, SingleEnd};
    let enum_strings = [
        SingleEnd.five_prime(),
        SingleEnd.three_prime(),
        PairedEnd.five_prime(),
        PairedEnd.three_prime(),
        Indexed.five_prime(),
        Indexed.three_prime(),
    ];
    assert_eq!(crate::adapter::DEFAULT_ADAPTERS, enum_strings);
}
