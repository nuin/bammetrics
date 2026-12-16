use super::*;

/// A FASTA under the test's own temporary directory, removed on drop.
struct Scratch(PathBuf);

impl Scratch {
    fn new(test: &str) -> Self {
        let dir = std::env::temp_dir().join(format!(
            "bammetrics-fasta-reader-{}-{test}",
            std::process::id()
        ));
        std::fs::create_dir_all(&dir).expect("scratch directory");
        Self(dir)
    }

    fn write(&self, name: &str, bytes: &[u8]) -> PathBuf {
        let path = self.0.join(name);
        std::fs::write(&path, bytes).expect("write fixture");
        path
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// Every sequence of `text` as (name, bases), each with the known length
/// `lengths` gives it.
fn read(
    test: &str,
    text: &[u8],
    truncate: bool,
    lengths: &[Option<u64>],
) -> Result<Vec<(String, Vec<u8>)>> {
    let scratch = Scratch::new(test);
    let mut reader = FastaReader::open(&scratch.write("x.fa", text), truncate)?;
    let mut sequences = Vec::new();
    loop {
        let mut bases = Vec::new();
        let known = lengths.get(sequences.len()).copied().flatten();
        match reader.next_sequence_with(known, |b| bases.extend_from_slice(b))? {
            Some(name) => sequences.push((name, bases)),
            None => return Ok(sequences),
        }
    }
}

fn texts(sequences: &[(String, Vec<u8>)]) -> Vec<(&str, &str)> {
    sequences
        .iter()
        .map(|(n, b)| (n.as_str(), std::str::from_utf8(b).unwrap()))
        .collect()
}

/// Lines lose their trailing whitespace; a space inside a line is a base;
/// `\r\n` is a line end; names trim and cut.
#[test]
fn fasta_reader_keeps_bases_as_htsjdk() {
    let got = read(
        "lines",
        b">s1 desc\r\nac gt \t\r\n  \r\nNN\n>s2\n>s3\tx\nA\n",
        true,
        &[],
    )
    .expect("reads");
    assert_eq!(texts(&got), [("s1", "ac gtNN"), ("s2", ""), ("s3", "A")]);
    let got = read("keep", b">  s1 desc  \nA\n", false, &[]).expect("reads");
    assert_eq!(got[0].0, "s1 desc");
    let err = read("first", b"ACGT\n", true, &[]).expect_err("no header");
    assert!(
        err.to_string().contains("Expected > but saw chr(65)"),
        "{err}"
    );
    assert!(err.to_string().ends_with("sequence with index 0"), "{err}");
    let err = read("missing", b">\nA\n", true, &[]).expect_err("no name");
    assert!(
        err.to_string().starts_with("Missing sequence name"),
        "{err}"
    );
}

/// A known length cuts the read at that many bases and skips the rest of
/// the line; the next line must start a sequence, else htsjdk's format
/// error names the next index. A shorter sequence is what it holds, and a
/// known length of 0 skips one line.
#[test]
fn fasta_reader_known_length_cuts_sequence() {
    let text = b">x\nACGTACGT\n>y\nAC  GT\n";
    let got = read("cut", text, true, &[Some(5), Some(6)]).expect("reads");
    assert_eq!(texts(&got), [("x", "ACGTA"), ("y", "AC  GT")]);
    // Whitespace at the end of the room is dropped mid-line.
    let got = read("mid", b">y\nACG  TT\n", true, &[Some(5)]).expect("reads");
    assert_eq!(texts(&got), [("y", "ACGTT")]);
    let got = read("short", text, true, &[Some(20), None]).expect("reads");
    assert_eq!(texts(&got), [("x", "ACGTACGT"), ("y", "AC  GT")]);
    let err = read("two", b">x\nACG\nTAC\n>y\nA\n", true, &[Some(3)]).expect_err("a base line");
    assert!(
        err.to_string().contains("Expected > but saw chr(84)"),
        "{err}"
    );
    assert!(err.to_string().ends_with("sequence with index 1"), "{err}");
    let got = read("zero", b">x\nAC\n>y\nG\n", true, &[Some(0), None]).expect("reads");
    assert_eq!(texts(&got), [("x", ""), ("y", "G")]);
}

/// A line longer than the 131,072-byte buffer loses the whitespace at the
/// buffer's end: Picard 3.5.0 `CreateSequenceDictionary` gave `LN:131072`
/// for 131,070 bases, two spaces and two bases.
#[test]
fn fasta_reader_trims_at_the_buffer_end() {
    let mut text = b">x\n".to_vec();
    text.extend(std::iter::repeat_n(b'A', 131_070));
    text.extend(b"  CC\n>y\nAC  GT\n");
    let got = read("buffer", &text, true, &[]).expect("reads");
    assert_eq!(got[0].1.len(), 131_072);
    assert!(got[0].1.ends_with(b"ACC"));
    assert_eq!(got[1].1, b"AC  GT");
}

#[test]
fn fasta_reader_refuses_other_names() {
    let scratch = Scratch::new("names");
    let err = FastaReader::open(&scratch.write("x.bed", b">x\n"), true)
        .err()
        .expect("not a FASTA name");
    assert!(
        err.to_string()
            .starts_with("File is not a supported reference file type")
    );
}
