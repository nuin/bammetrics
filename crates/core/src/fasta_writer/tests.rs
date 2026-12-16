use super::*;

/// The bytes of one record per (name, chunks) under `line_length`.
fn written(
    line_length: i32,
    empty: Empty,
    records: &[(&str, &[&[u8]])],
) -> (Result<()>, Vec<u8>, Vec<bool>) {
    let mut out = Vec::new();
    let mut empties = Vec::new();
    let result = (|| {
        let mut writer = FastaRecordWriter::new(&mut out, Path::new("out.fa"), line_length, empty);
        for (name, chunks) in records {
            writer.begin(name)?;
            for chunk in *chunks {
                writer.bases(chunk)?;
            }
            empties.push(writer.end()?);
        }
        Ok(())
    })();
    (result, out, empties)
}

/// Picard's loop: a line end before base `i` when `i % LINE_LENGTH == 0`,
/// one after the last, so a length that is a multiple of the line gives
/// no empty line. Chunks do not change the bytes.
#[test]
fn fasta_writer_exact_multiple_of_line_length() {
    let (result, out, empties) = written(
        4,
        Empty::NameOnly,
        &[("a", &[b"ACGTAC", b"GT"]), ("b", &[b"ACG"])],
    );
    result.expect("written");
    assert_eq!(out, b">a\nACGT\nACGT\n>b\nACG\n");
    assert_eq!(empties, [false, false]);
    let (_, whole, _) = written(
        4,
        Empty::NameOnly,
        &[("a", &[b"ACGTACGT"]), ("b", &[b"ACG"])],
    );
    assert_eq!(whole, out);
}

/// `NormalizeFasta`: a sequence of no base is its name line alone, and
/// `end` says it was empty so the caller can warn.
#[test]
fn fasta_writer_zero_length_name_only() {
    let (result, out, empties) = written(3, Empty::NameOnly, &[("z", &[]), ("e", &[b"", b"AC"])]);
    result.expect("written");
    assert_eq!(out, b">z\n>e\nAC\n");
    assert_eq!(empties, [true, false]);
}

/// `ExtractSequences`: a sequence of no base is its name line and an
/// empty line.
#[test]
fn fasta_writer_zero_length_blank_line() {
    let (result, out, empties) = written(80, Empty::BlankLine, &[("z", &[]), ("e", &[b"A"])]);
    result.expect("written");
    assert_eq!(out, b">z\n\n>e\nA\n");
    assert_eq!(empties, [true, false]);
}

/// `i % 0` throws at the second base, after the first is written; a
/// sequence of one base goes through.
#[test]
fn fasta_writer_line_length_zero_fails_at_second_base() {
    let (result, out, _) = written(0, Empty::NameOnly, &[("a", &[b"A"]), ("b", &[b"C"])]);
    result.expect("one base each");
    assert_eq!(out, b">a\nA\n>b\nC\n");
    let (result, out, _) = written(0, Empty::NameOnly, &[("a", &[b"A", b"C"])]);
    assert_eq!(
        result.expect_err("/ by zero").to_string(),
        "java.lang.ArithmeticException: / by zero"
    );
    assert_eq!(out, b">a\nA");
}

/// Java's `%` keeps the sign of the dividend, so a negative line length
/// wraps at its absolute value; `i32::MIN` never wraps.
#[test]
fn fasta_writer_negative_line_length_wraps() {
    let (result, out, _) = written(-3, Empty::NameOnly, &[("a", &[b"ACGTACG"])]);
    result.expect("written");
    assert_eq!(out, b">a\nACG\nTAC\nG\n");
    let (result, out, _) = written(i32::MIN, Empty::NameOnly, &[("a", &[b"ACGTACG"])]);
    result.expect("written");
    assert_eq!(out, b">a\nACGTACG\n");
}

/// `Writer.write(int)` of a signed byte: a base byte from 0x80 is the char
/// `0xFF00 | b`, three UTF-8 bytes. Picard 3.5.0 `NormalizeFasta` wrote
/// `EF BF A9` for 0xE9 and `EF BE 80` for 0x80; a name byte from 0x80 is
/// one Latin-1 char, two UTF-8 bytes.
#[test]
fn java_char_bytes_high_base() {
    assert_eq!(java_char_bytes(b'A'), b"A");
    assert_eq!(java_char_bytes(0x7f), [0x7f]);
    assert_eq!(java_char_bytes(0x80), [0xef, 0xbe, 0x80]);
    assert_eq!(java_char_bytes(0xbf), [0xef, 0xbe, 0xbf]);
    assert_eq!(java_char_bytes(0xc0), [0xef, 0xbf, 0x80]);
    assert_eq!(java_char_bytes(0xe9), [0xef, 0xbf, 0xa9]);
    assert_eq!(java_char_bytes(0xff), [0xef, 0xbf, 0xbf]);
    let mut out = Vec::new();
    let mut writer = FastaRecordWriter::new(&mut out, Path::new("o.fa"), 3, Empty::NameOnly);
    writer.begin_latin1(b"n\xe9me x").expect("name");
    writer.bases(b"AC\xe9GTA\x80C").expect("bases");
    writer.end().expect("end");
    // Picard 3.5.0 NormalizeFasta LINE_LENGTH=3 on the same record.
    assert_eq!(
        out,
        b">n\xc3\xa9me x\nAC\xef\xbf\xa9\nGTA\n\xef\xbe\x80C\n".to_vec()
    );
}
