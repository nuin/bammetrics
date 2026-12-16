use std::path::PathBuf;

use zlib_rs::InflateConfig;

use super::*;

const HEADER: &str =
    "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:rg1\tSM:s\tPL:ILLUMINA\n";
const REFS: [(&str, u32); 1] = [("chr1", 1000)];

/// One BGZF block as the file holds it.
#[derive(Debug, PartialEq, Eq)]
struct Block {
    data: Vec<u8>,
    crc: u32,
    isize: u32,
}

/// The blocks of `bytes`: the payload inflated, the CRC and ISIZE as stored, none checked.
fn blocks_of(bytes: &[u8]) -> Vec<Block> {
    let mut out = Vec::new();
    let mut at = 0;
    while at < bytes.len() {
        let size = u16::from_le_bytes([bytes[at + 16], bytes[at + 17]]) as usize + 1;
        let block = &bytes[at..at + size];
        let payload = &block[18..size - 8];
        let mut buf = vec![0u8; 1 << 16];
        let (done, _) =
            zlib_rs::decompress_slice(&mut buf, payload, InflateConfig { window_bits: -15 });
        let data = done.to_vec();
        let crc = u32::from_le_bytes(block[size - 8..size - 4].try_into().unwrap());
        let isize = u32::from_le_bytes(block[size - 4..].try_into().unwrap());
        out.push(Block { data, crc, isize });
        at += size;
    }
    out
}

fn fixture(name: &str) -> Vec<u8> {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data/validate_sam")
        .join(format!("{name}.bam"));
    std::fs::read(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

fn base() -> RawBam {
    RawBam::new(HEADER, &REFS)
}

fn pair() -> RawBam {
    let first = Fields {
        flag: 99,
        mate_ref_id: 0,
        mate_pos: 199,
        tlen: 110,
        ..Fields::mapped("p")
    };
    let second = Fields {
        flag: 147,
        pos: 199,
        bin: reg2bin(199, 209),
        mate_ref_id: 0,
        mate_pos: 99,
        tlen: -110,
        ..Fields::mapped("p")
    };
    base().record(first).record(second)
}

#[test]
fn python_and_rust_agree() {
    let bad_op = Fields {
        cigar: vec![10 << 4 | 9],
        seq: Vec::new(),
        qual: Vec::new(),
        bin: reg2bin(99, 100),
        ..Fields::mapped("r1")
    };
    let bad_crc = base()
        .break_block()
        .record(Fields::mapped("g0"))
        .record(Fields::mapped("g1"))
        .record(Fields::mapped("g2"))
        .break_block()
        .record(Fields::mapped("c1"))
        .breaker(Breaker::BadCrc(2));
    let cases = [
        ("clean_pair", pair()),
        ("cigar_bad_op_code_empty_seq", base().record(bad_op)),
        ("x_bad_crc", bad_crc),
    ];
    for (name, bam) in cases {
        assert_eq!(blocks_of(&bam.bytes()), blocks_of(&fixture(name)), "{name}");
    }
}

#[test]
fn fixed_fields_sit_at_their_offsets() {
    let bytes = Fields::mapped("r1").bytes();
    let size = i32::from_le_bytes(bytes[..4].try_into().unwrap());
    assert_eq!(size as usize, bytes.len() - 4);
    let body = &bytes[4..];
    assert_eq!(i32::from_le_bytes(body[0..4].try_into().unwrap()), 0);
    assert_eq!(i32::from_le_bytes(body[4..8].try_into().unwrap()), 99);
    assert_eq!(body[8], 3);
    assert_eq!(body[9], 60);
    assert_eq!(u16::from_le_bytes(body[10..12].try_into().unwrap()), 4681);
    assert_eq!(u16::from_le_bytes(body[12..14].try_into().unwrap()), 1);
    assert_eq!(u16::from_le_bytes(body[14..16].try_into().unwrap()), 0);
    assert_eq!(i32::from_le_bytes(body[16..20].try_into().unwrap()), 10);
    assert_eq!(i32::from_le_bytes(body[20..24].try_into().unwrap()), -1);
    assert_eq!(&body[32..35], b"r1\0");
    assert_eq!(
        u32::from_le_bytes(body[35..39].try_into().unwrap()),
        10 << 4
    );
    assert_eq!(&body[39..44], &[0x12, 0x48, 0x12, 0x48, 0x12]);
    assert_eq!(&body[44..54], &[30; 10]);
    assert_eq!(&body[54..], b"RGZrg1\0NMC\0");
}

#[test]
fn a_field_is_free_of_the_bytes_behind_it() {
    let clean = Fields::mapped("ab").bytes();
    let wrong = Fields {
        l_read_name: Some(0),
        n_cigar_op: Some(7),
        l_seq: Some(99),
        block_size_delta: 5,
        ..Fields::mapped("ab")
    }
    .bytes();
    assert_eq!(clean.len(), wrong.len());
    assert_eq!(
        i32::from_le_bytes(wrong[..4].try_into().unwrap()),
        clean.len() as i32 - 4 + 5
    );
    assert_eq!(clean[4 + 8], 3);
    assert_eq!(wrong[4 + 8], 0);
    assert_eq!(
        u16::from_le_bytes(wrong[4 + 12..4 + 14].try_into().unwrap()),
        7
    );
    assert_eq!(
        i32::from_le_bytes(wrong[4 + 16..4 + 20].try_into().unwrap()),
        99
    );
    assert_eq!(clean[4 + 32..], wrong[4 + 32..]);
    let none = Fields {
        name: Vec::new(),
        ..Fields::mapped("ab")
    }
    .bytes();
    assert_eq!(none.len(), clean.len() - 3);
    assert_eq!(none[4 + 8], 0);
}

#[test]
fn an_unmapped_read_has_no_alignment_and_no_nm() {
    let body = Fields::unmapped("u").bytes();
    let body = &body[4..];
    assert_eq!(i32::from_le_bytes(body[0..4].try_into().unwrap()), -1);
    assert_eq!(i32::from_le_bytes(body[4..8].try_into().unwrap()), -1);
    assert_eq!(u16::from_le_bytes(body[10..12].try_into().unwrap()), 4680);
    assert_eq!(u16::from_le_bytes(body[12..14].try_into().unwrap()), 0);
    assert_eq!(u16::from_le_bytes(body[14..16].try_into().unwrap()), 4);
    assert!(body.ends_with(b"RGZrg1\0"));
}

#[test]
fn breakers_break_one_block() {
    let plain = blocks_of(&base().break_block().record(Fields::mapped("a")).bytes());
    assert_eq!(plain.len(), 3);
    let crc = blocks_of(
        &base()
            .break_block()
            .record(Fields::mapped("a"))
            .breaker(Breaker::BadCrc(1))
            .bytes(),
    );
    assert_eq!(crc[0], plain[0]);
    assert_eq!(crc[1].crc, 0);
    assert_eq!(crc[1].data, plain[1].data);
    let isize = blocks_of(
        &base()
            .break_block()
            .record(Fields::mapped("a"))
            .breaker(Breaker::BadIsize(0))
            .bytes(),
    );
    assert_eq!(isize[0].isize, plain[0].isize + 1);
    assert_eq!(isize[0].crc, plain[0].crc);
    let deflate = base().breaker(Breaker::BadDeflate(0)).bytes();
    assert_eq!(deflate[18], 0x07);
    let whole = base().breaker(Breaker::NoEof).bytes();
    let with_eof = base().bytes();
    assert_eq!(with_eof.len(), whole.len() + EOF_BLOCK.len());
    assert!(with_eof.ends_with(&EOF_BLOCK));
    let cut = base()
        .breaker(Breaker::NoEof)
        .breaker(Breaker::CutLastBlock(12))
        .bytes();
    assert_eq!(cut.len(), whole.len() - 12);
}

#[test]
fn an_empty_chunk_is_an_empty_block() {
    let bytes = base()
        .break_block()
        .break_block()
        .record(Fields::mapped("a"))
        .bytes();
    let blocks = blocks_of(&bytes);
    assert_eq!(blocks.len(), 4);
    assert!(blocks[1].data.is_empty());
    assert_eq!((blocks[1].crc, blocks[1].isize), (0, 0));
}

#[test]
fn a_long_stream_is_cut_every_block() {
    let mut bam = base();
    for i in 0..1500 {
        bam = bam.record(Fields::mapped(&format!("read{i}")));
    }
    let blocks = blocks_of(&bam.bytes());
    assert!(blocks.len() >= 3);
    assert!(
        blocks[..blocks.len() - 2]
            .iter()
            .all(|b| b.data.len() == BLOCK_BYTES)
    );
}

#[test]
fn the_bin_is_the_alignment_bin() {
    assert_eq!(reg2bin(99, 109), 4681);
    assert_eq!(reg2bin(0, 1 << 14), 4681);
    assert_eq!(reg2bin(0, (1 << 14) + 1), 585);
    assert_eq!(reg2bin(0, 1 << 29), 0);
}
