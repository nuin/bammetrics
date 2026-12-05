use std::fs;
use std::path::{Path, PathBuf};

use super::*;

fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/bcf")
}

struct Dir(PathBuf);

impl Dir {
    fn new(name: &str) -> Self {
        let dir =
            std::env::temp_dir().join(format!("bammetrics-vfc-{}-{name}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).expect("a directory");
        Self(dir)
    }

    fn path(&self) -> &Path {
        &self.0
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn options(input: &Path, output: &Path, index: bool) -> Options {
    Options {
        input: input.to_path_buf(),
        output: output.to_path_buf(),
        require_index: false,
        writer: WriterOptions {
            create_index: index,
            index_given: true,
            compression_level: 5,
            threads: 1,
        },
    }
}

/// The fixtures `NAME.suffix` that have a `NAME.vcf` or `NAME.bcf` source.
fn named(source: &str, picard: &str) -> Vec<(PathBuf, PathBuf)> {
    let mut out: Vec<(PathBuf, PathBuf)> = fs::read_dir(fixtures())
        .expect("tests/data/bcf")
        .filter_map(|entry| {
            let path = entry.ok()?.path();
            let name = path.file_name()?.to_str()?.strip_suffix(source)?.to_owned();
            let want = path.with_file_name(format!("{name}{picard}"));
            (!name.ends_with(".pk") && want.exists()).then_some((path, want))
        })
        .collect();
    out.sort();
    out
}

#[test]
fn a_vcf_becomes_the_bcf_picard_writes() {
    let dir = Dir::new("to_bcf");
    let cases = named(".vcf", ".bcf");
    assert!(cases.len() >= 29, "{} fixtures", cases.len());
    let mut failures = Vec::new();
    for (vcf, bcf) in &cases {
        let out = dir.path().join(bcf.file_name().expect("a name"));
        match convert(&options(vcf, &out, false)) {
            Err(error) => failures.push(format!("{}: {error}", vcf.display())),
            Ok(_) if fs::read(&out).expect("out") != fs::read(bcf).expect("Picard's") => {
                failures.push(format!("{}: bytes differ", vcf.display()));
            }
            Ok(_) => {}
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn a_bcf_becomes_the_vcf_picard_prints() {
    let dir = Dir::new("to_vcf");
    let cases = named(".bcf", ".pk.vcf");
    assert!(cases.len() >= 29, "{} fixtures", cases.len());
    let mut failures = Vec::new();
    for (bcf, vcf) in &cases {
        let out = dir.path().join("out.vcf");
        match convert(&options(bcf, &out, false)) {
            Err(error) => failures.push(format!("{}: {error}", bcf.display())),
            Ok(_) if fs::read(&out).expect("out") != fs::read(vcf).expect("Picard's") => {
                failures.push(format!("{}: text differs", bcf.display()));
            }
            Ok(_) => {}
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn the_index_is_required_by_its_file_name() {
    let dir = Dir::new("require");
    let source = fixtures().join("truth.vcf");
    let bare = dir.path().join("t.vcf");
    fs::copy(&source, &bare).expect("copy");
    let mut opts = options(&bare, &dir.path().join("o.vcf"), false);
    opts.require_index = true;
    let message = convert(&opts).expect_err("no index").to_string();
    assert!(
        message.contains(
            "An index is required, but none found with file ending .idx, for input source: file://"
        ),
        "{message}"
    );
    assert!(!dir.path().join("o.vcf").exists());
    // A .tbi serves a block-compressed name only.
    fs::write(dir.path().join("t.vcf.tbi"), b"x").expect("tbi");
    assert!(convert(&opts).is_err());
    fs::write(dir.path().join("t.vcf.idx"), b"x").expect("idx");
    convert(&opts).expect("an .idx serves a .vcf");
}

#[test]
fn an_index_without_contig_lines_fails_before_any_file() {
    let dir = Dir::new("nocontig");
    let input = dir.path().join("n.vcf");
    fs::write(
        &input,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nc1\t1\t.\tA\tC\t5\t.\t.\n",
    )
    .expect("input");
    for name in ["o.vcf", "o.vcf.gz", "o.bcf"] {
        let out = dir.path().join(name);
        let message = convert(&options(&input, &out, true))
            .expect_err("refused")
            .to_string();
        assert!(
            message.contains("A sequence dictionary must be available in the input file"),
            "{name}: {message}"
        );
        assert!(!out.exists(), "{name}");
    }
}

#[test]
fn a_bcf_gz_name_is_bgzf_text() {
    let dir = Dir::new("bcfgz");
    let out = dir.path().join("o.bcf.gz");
    convert(&options(&fixtures().join("truth.bcf"), &out, true)).expect("converted");
    let bytes = fs::read(&out).expect("out");
    assert_eq!(&bytes[..2], &[0x1f, 0x8b]);
    assert!(dir.path().join("o.bcf.gz.tbi").exists());
}
