//! Wave W17, docs/07 decision D238 as amended: the tribble `.idx` beside a
//! plain VCF. `write r.vcf --index` on a chain writes the `.idx` Picard's
//! `VcfFormatConverter` writes for the same records
//! (`tests/data/vcf_tools/idx`, Picard 3.5.0's files), with the file's URI,
//! size and time its own; after a transform the chained index equals the
//! staged one; the two tools write it by default beside a plain output.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const CALLS: &str = "tests/data/vcf_writer/calls.vcf";
const CALLS_GZ: &str = "tests/data/vcf_writer/calls.vcf.gz";
const PICARD_CALLS: &str = "tests/data/vcf_tools/idx/calls.vcf";

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("repository root")
}

fn bammetrics(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_bammetrics"))
        .args(args)
        .current_dir(root())
        .output()
        .expect("run bammetrics")
}

fn fresh_dir(name: &str) -> PathBuf {
    let dir =
        std::env::temp_dir().join(format!("bammetrics-vcf-idx-{}-{name}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch dir");
    dir
}

fn stderr(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).into_owned()
}

/// The `.idx` bytes with the URI, file size and time cut out, and the size.
fn masked(path: &Path) -> (Vec<u8>, i64) {
    let bytes = fs::read(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    assert_eq!(&bytes[..4], b"TIDX", "{}", path.display());
    let uri_end = 12 + bytes[12..].iter().position(|&b| b == 0).expect("a URI");
    let size = i64::from_le_bytes(bytes[uri_end + 1..uri_end + 9].try_into().unwrap());
    let mut rest = bytes[..12].to_vec();
    rest.extend_from_slice(&bytes[uri_end + 17..]);
    (rest, size)
}

#[test]
fn a_plain_write_takes_picards_idx() {
    let dir = fresh_dir("write");
    for source in [CALLS, CALLS_GZ] {
        let out = dir.join("r.vcf");
        let out_text = out.display().to_string();
        let run = bammetrics(&["chain", source, "write", &out_text, "--index"]);
        assert!(run.status.success(), "{}", stderr(&run));
        let (ours, size) = masked(&dir.join("r.vcf.idx"));
        let (picard, _) = masked(&root().join(format!("{PICARD_CALLS}.idx")));
        assert_eq!(ours, picard, "{source}");
        assert_eq!(size, fs::metadata(&out).expect("r.vcf").len() as i64);
        assert_eq!(
            fs::read(&out).expect("r.vcf"),
            fs::read(root().join(PICARD_CALLS)).expect("Picard's VCF")
        );
    }
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn a_transform_then_a_plain_write_equals_the_staged_index() {
    let dir = fresh_dir("sites");
    let d = |name: &str| dir.join(name).display().to_string();
    let chained = d("chained.vcf");
    let staged = d("staged.vcf");
    let run = bammetrics(&[
        "chain",
        CALLS_GZ,
        "-q",
        "make-sites-only-vcf",
        "write",
        &chained,
        "--index",
    ]);
    assert!(run.status.success(), "{}", stderr(&run));
    let run = bammetrics(&["make-sites-only-vcf", CALLS_GZ, "-q", "-o", &staged]);
    assert!(run.status.success(), "{}", stderr(&run));
    assert!(stderr(&run).is_empty(), "{}", stderr(&run));
    assert_eq!(
        fs::read(&chained).expect("chained"),
        fs::read(&staged).expect("staged")
    );
    assert_eq!(
        masked(&dir.join("chained.vcf.idx")),
        masked(&dir.join("staged.vcf.idx"))
    );
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn split_vcfs_writes_an_idx_beside_each_plain_output() {
    let dir = fresh_dir("split");
    let snp = dir.join("snp.vcf").display().to_string();
    let indel = dir.join("indel.vcf.gz").display().to_string();
    let run = bammetrics(&[
        "SplitVcfs",
        &format!("I={CALLS}"),
        &format!("SNP_OUTPUT={snp}"),
        &format!("INDEL_OUTPUT={indel}"),
        "STRICT=false",
        "CREATE_INDEX=true",
    ]);
    assert!(run.status.success(), "{}", stderr(&run));
    assert!(!stderr(&run).contains("D238"), "{}", stderr(&run));
    assert!(dir.join("snp.vcf.idx").exists());
    assert!(dir.join("indel.vcf.gz.tbi").exists());
    let run = bammetrics(&[
        "SplitVcfs",
        &format!("I={CALLS}"),
        &format!("SNP_OUTPUT={}", dir.join("s2.vcf").display()),
        &format!("INDEL_OUTPUT={}", dir.join("i2.vcf").display()),
        "STRICT=false",
        "CREATE_INDEX=false",
    ]);
    assert!(run.status.success(), "{}", stderr(&run));
    assert!(!dir.join("s2.vcf.idx").exists() && !dir.join("i2.vcf.idx").exists());
    fs::remove_dir_all(dir).expect("clean");
}
