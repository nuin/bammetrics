use std::path::{Path, PathBuf};

use super::*;

/// A fresh directory under the system temporary directory, removed on drop.
struct Scratch(PathBuf);

impl Scratch {
    fn new() -> Self {
        use std::sync::atomic::{AtomicUsize, Ordering};
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let dir = std::env::temp_dir().join(format!(
            "bammetrics-pedigree-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("scratch directory");
        Self(dir)
    }

    fn path(&self) -> &Path {
        &self.0
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// A file of `bytes` named `name` under a fresh directory.
fn file(name: &str, bytes: &[u8]) -> (Scratch, PathBuf) {
    let dir = Scratch::new();
    let path = dir.path().join(name);
    std::fs::write(&path, bytes).expect("write");
    (dir, path)
}

fn message(error: crate::error::Error) -> String {
    error.to_string()
}

fn individuals(ped: &PedFile) -> Vec<&str> {
    ped.values().iter().map(|t| t.individual.as_str()).collect()
}

#[test]
fn ped_reads_crlf_blank_and_seven_field_lines() {
    let text = b"F1 kid dad mom 1 2\r\n\r\n F1 x 0 0 1 1\r\nF1 dad 0 0 1 1\rF1 a b c d e f\nF1\tmom\t0\t0\t2\t-9\n";
    let (_dir, path) = file("trio.ped", text);
    let (ped, skipped) = PedFile::read(&path, false).expect("read");
    assert_eq!(individuals(&ped), ["dad", "kid", "mom"]);
    assert_eq!(skipped, ["", " F1 x 0 0 1 1", "F1 a b c d e f"]);
    let kid = &ped.values()[1];
    assert_eq!(
        (
            kid.family.as_str(),
            kid.paternal.as_str(),
            kid.maternal.as_str()
        ),
        ("F1", "dad", "mom")
    );
    assert_eq!(kid.sex, Sex::Male);
    assert_eq!(kid.phenotype, Phenotype::Int(2));
    assert_eq!(ped.values()[2].sex.name(), "Female");

    // Tab mode: one field per tab, a trailing tab dropped, spaces inside ids.
    let (_dir, path) = file(
        "tab.ped",
        b"F 1\tkid one\tdad\tmom\t0\t1.5\nF\tdad\t0\t0\t1\t1\t\nF\tx\t0\t0\t1\n",
    );
    let (ped, skipped) = PedFile::read(&path, true).expect("read");
    assert_eq!(individuals(&ped), ["dad", "kid one"]);
    assert_eq!(ped.values()[1].family, "F 1");
    assert_eq!(ped.values()[1].sex, Sex::Unknown);
    assert_eq!(ped.values()[1].phenotype, Phenotype::Double(1.5));
    assert_eq!(skipped, ["F\tx\t0\t0\t1"]);
}

#[test]
fn ped_reads_gzip_by_name() {
    use std::io::Write;
    let mut gz = noodles::bgzf::io::Writer::new(Vec::new());
    gz.write_all(b"F kid dad mom 2 1\n").expect("deflate");
    let (_dir, path) = file("trio.ped.gz", &gz.finish().expect("deflate"));
    let (ped, _) = PedFile::read(&path, false).expect("read");
    assert_eq!(individuals(&ped), ["kid"]);
}

#[test]
fn ped_duplicate_id_replaces_in_place() {
    let (_dir, path) = file(
        "dup.ped",
        b"F1 b 0 0 1 1\nF1 a 0 0 1 1\nF2 b x y 2 2\nF1 c 0 0 1 1\n",
    );
    let (ped, _) = PedFile::read(&path, false).expect("read");
    assert_eq!(individuals(&ped), ["a", "b", "c"]);
    let b = &ped.values()[1];
    assert_eq!(
        (b.family.as_str(), b.paternal.as_str(), b.sex),
        ("F2", "x", Sex::Female)
    );
}

#[test]
fn ped_order_is_string_compare_to() {
    // In UTF-16 units U+1F600 starts with the surrogate 0xD83D, below
    // U+FF21, so the emoji comes first; by code point it would come last.
    // Upper case before lower case, "10" before "9".
    let text = "F \u{FF21} 0 0 1 1\nF \u{1F600} 0 0 1 1\nF b 0 0 1 1\nF B 0 0 1 1\nF 10 0 0 1 1\nF 9 0 0 1 1\n";
    let (_dir, path) = file("order.ped", text.as_bytes());
    let (ped, _) = PedFile::read(&path, false).expect("read");
    assert_eq!(
        individuals(&ped),
        ["10", "9", "B", "b", "\u{1F600}", "\u{FF21}"]
    );
}

#[test]
fn ped_sex_text_fails_as_parse_int() {
    let (_dir, path) = file("sex.ped", b"F kid dad mom M 1\n");
    let error = message(PedFile::read(&path, false).expect_err("sex M"));
    assert!(
        error.ends_with("java.lang.NumberFormatException: For input string: \"M\""),
        "{error}"
    );
    // Integer.parseInt takes a sign, leading zeros and other scripts.
    let (_dir, path) = file(
        "signs.ped",
        "F a 0 0 +1 1\nF b 0 0 02 1\nF c 0 0 \u{0661} 1\nF d 0 0 -9 1\n".as_bytes(),
    );
    let (ped, _) = PedFile::read(&path, false).expect("read");
    let sexes: Vec<Sex> = ped.values().iter().map(|t| t.sex).collect();
    assert_eq!(sexes, [Sex::Male, Sex::Female, Sex::Male, Sex::Unknown]);
    // A phenotype with a point is a double, else an int.
    let (_dir, path) = file("pheno.ped", b"F a 0 0 1 x\n");
    let error = message(PedFile::read(&path, false).expect_err("phenotype x"));
    assert!(error.ends_with("For input string: \"x\""), "{error}");
    let (_dir, path) = file("pheno.ped", b"F a 0 0 1 1.x\n");
    assert!(PedFile::read(&path, false).is_err());
    // A six-field header line is a row whose sex fails.
    let (_dir, path) = file("head.ped", b"FID IID PAT MAT SEX PHENO\n");
    let error = message(PedFile::read(&path, false).expect_err("header line"));
    assert!(error.ends_with("For input string: \"SEX\""), "{error}");
}

#[test]
fn sex_names_and_codes() {
    assert_eq!(Sex::from_code(1), Sex::Male);
    assert_eq!(Sex::from_code(2), Sex::Female);
    assert_eq!(Sex::from_code(0), Sex::Unknown);
    assert_eq!(Sex::from_code(-9), Sex::Unknown);
    assert_eq!(
        [Sex::Male, Sex::Female, Sex::Unknown, Sex::NotReported].map(Sex::name),
        ["Male", "Female", "Unknown", "NotReported"]
    );
}

fn zcall(ped: &[u8], map: &[u8]) -> crate::error::Result<ZCallPed> {
    let dir = Scratch::new();
    let ped_path = dir.path().join("s.ped");
    let map_path = dir.path().join("s.map");
    std::fs::write(&ped_path, ped).expect("write");
    std::fs::write(&map_path, map).expect("write");
    ZCallPed::read(&ped_path, &map_path)
}

#[test]
fn zcall_reads_alleles_by_map_line() {
    let ped = b"F S 0 0 1 -9 A B B B 0 0 A A\r\n";
    let map = b"1 rs1 0 100\r\n1\trs2\t0\t200\n2 rs3 0 5\n";
    let z = zcall(ped, map).expect("read");
    assert_eq!(z.alleles("rs1"), Some(['A', 'B']));
    assert_eq!(z.alleles("rs2"), Some(['B', 'B']));
    assert_eq!(z.alleles("rs3"), Some(['0', '0']));
    assert_eq!(z.alleles("rs4"), None);
    // A repeated name keeps the last.
    let z = zcall(b"F S 0 0 1 -9 A B B B\n", b"1 rs1 0 1\n1 rs1 0 2\n").expect("read");
    assert_eq!(z.alleles("rs1"), Some(['B', 'B']));
    // An empty map reads no allele, whatever the PED holds.
    let z = zcall(b"F S\n", b"").expect("read");
    assert_eq!(z.alleles("rs1"), None);
}

#[test]
fn zcall_two_lines_fail() {
    let one = "picard.PicardException: Only single-sample .ped files are supported.";
    for ped in [
        &b"F S 0 0 1 -9 A B\nG T 0 0 1 -9 A B\n"[..],
        b"F S 0 0 1 -9 A B\n\n",
        "F S 0 0 1 -9 A\u{2028}B".as_bytes(),
    ] {
        let error = message(zcall(ped, b"1 rs1 0 1\n").expect_err("two lines"));
        assert_eq!(error, one, "{ped:?}");
    }
    // One line end, plain or CRLF, is one line.
    zcall(b"F S 0 0 1 -9 A B\r\n", b"1 rs1 0 1\n").expect("CRLF");
}

#[test]
fn zcall_allele_of_two_characters_fails() {
    let malformed =
        "picard.PicardException: Malformed file: each allele should be a single character.";
    let error = message(zcall(b"F S 0 0 1 -9 AB B\n", b"1 rs1 0 1\n").expect_err("AB"));
    assert_eq!(error, malformed);
    // Two spaces make an empty field.
    let error = message(zcall(b"F S 0 0 1 -9 A  B\n", b"1 rs1 0 1\n").expect_err("empty"));
    assert_eq!(error, malformed);
    // A character outside the BMP is two UTF-16 units.
    let error =
        message(zcall("F S 0 0 1 -9 \u{1F600} B\n".as_bytes(), b"1 rs1 0 1\n").expect_err("emoji"));
    assert_eq!(error, malformed);
    // A field past the end is Java's index error.
    let error =
        message(zcall(b"F S 0 0 1 -9 A B C\n", b"1 rs1 0 1\n1 rs2 0 2\n").expect_err("short"));
    assert_eq!(
        error,
        "java.lang.ArrayIndexOutOfBoundsException: Index 9 out of bounds for length 9"
    );
    // A wide first allele fails before the missing second is looked up.
    let error =
        message(zcall(b"F S 0 0 1 -9 A B CD\n", b"1 rs1 0 1\n1 rs2 0 2\n").expect_err("wide"));
    assert_eq!(error, malformed);
    let error = message(zcall(b"", b"1 rs1 0 1\n").expect_err("empty PED"));
    assert_eq!(
        error,
        "java.lang.ArrayIndexOutOfBoundsException: Index 6 out of bounds for length 1"
    );
    // A blank MAP line, and a MAP line of one field.
    for map in [&b"1 rs1 0 1\n\n"[..], b"rs1\n"] {
        let error = message(zcall(b"F S 0 0 1 -9 A B C D\n", map).expect_err("map"));
        assert_eq!(
            error, "java.lang.ArrayIndexOutOfBoundsException: Index 1 out of bounds for length 1",
            "{map:?}"
        );
    }
}

fn thresholds(bytes: &[u8]) -> crate::error::Result<HashMap<String, (String, String)>> {
    let (_dir, path) = file("t.txt", bytes);
    read_thresholds(&path)
}

#[test]
fn thresholds_read_tab_fields() {
    let t =
        thresholds(b"SNP\tTx\tTy\r\nrs1\t0.5\t0.6\trest\nrs2\tNA\tNA\rrs3\t\t0.6\nrs1\t1\tabc\n")
            .expect("read");
    assert_eq!(t["SNP"], ("Tx".into(), "Ty".into()));
    assert_eq!(t["rs1"], ("1".into(), "abc".into()));
    assert_eq!(t["rs2"], (".".into(), ".".into()));
    assert_eq!(t["rs3"], ("".into(), "0.6".into()));
    assert!(thresholds(b"").expect("empty").is_empty());
}

#[test]
fn thresholds_na_in_one_column_fails() {
    let both = "picard.PicardException: Thresholds should either both exist or both not exist.";
    for text in [&b"rs1\tNA\t0.5\n"[..], b"rs1\t0.5\tNA\n"] {
        assert_eq!(message(thresholds(text).expect_err("one NA")), both);
    }
    let index = |i, n| {
        format!("java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {n}")
    };
    assert_eq!(
        message(thresholds(b"rs1\t0.5\n").expect_err("two")),
        index(2, 2)
    );
    assert_eq!(
        message(thresholds(b"rs1\tNA\n").expect_err("two")),
        index(2, 2)
    );
    assert_eq!(
        message(thresholds(b"rs1 0.5 0.6\n").expect_err("spaces")),
        index(1, 1)
    );
    assert_eq!(
        message(thresholds(b"rs1\t1\t2\n\nrs2\t1\t2\n").expect_err("blank")),
        index(1, 1)
    );
    assert_eq!(
        message(thresholds(b"rs1\t1\t\xFF\n").expect_err("not UTF-8")),
        "java.io.UncheckedIOException: java.nio.charset.MalformedInputException: Input length = 1"
    );
}

#[test]
fn missing_files_name_their_path() {
    let missing = Path::new("/nonexistent/x.ped");
    assert!(message(PedFile::read(missing, false).expect_err("missing")).contains("x.ped"));
}
