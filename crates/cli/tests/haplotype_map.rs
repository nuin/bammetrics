//! Wave W26: `convert-haplotype-database-to-vcf` and the Picard face of
//! `ConvertHaplotypeDatabaseToVcf`. The verb and the face write the same
//! VCF and index; a failed run leaves no file; the tool is refused as a
//! chain step on both stream kinds.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const MAP: &str = "tests/data/fingerprint/map.haplotype_map.txt";
const MAP_GZ: &str = "tests/data/fingerprint/map.haplotype_map.txt.gz";
const MAP_VCF: &str = "tests/data/fingerprint/map.vcf";
const REF: &str = "tests/data/fingerprint/ref.fa";
const REFMISMATCH: &str = "tests/data/fingerprint/err/refmismatch.txt";
const DUPLOCUS: &str = "tests/data/fingerprint/err/duplocus.txt";
const MD: &str = "tests/data/markdup.bam";
const VCF: &str = "tests/data/vcf_sort/shuffled.vcf";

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
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-haplotype-map-cli-{}-{name}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch dir");
    dir
}

fn stderr(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).into_owned()
}

fn files(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = fs::read_dir(dir)
        .expect("read dir")
        .map(|e| e.expect("entry").file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    names
}

/// The VCF text with its `##reference` line checked and dropped.
fn body(path: &Path) -> String {
    let text = fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let reference = format!("##reference=file://{}/{REF}\n", root().display());
    assert!(text.contains(&reference), "{text}");
    text.replace(&reference, "")
}

#[test]
fn convert_verb_equals_picard_face() {
    let dir = fresh_dir("faces");
    let mut written = Vec::new();
    for (name, args) in [
        (
            "face.vcf",
            vec!["ConvertHaplotypeDatabaseToVcf", "I=MAP", "R=REF", "O=OUT"],
        ),
        (
            "dashed.vcf",
            vec![
                "ConvertHaplotypeDatabaseToVcf",
                "--INPUT",
                "MAP",
                "-R",
                "REF",
                "-O",
                "OUT",
            ],
        ),
        (
            "verb.vcf",
            vec![
                "convert-haplotype-database-to-vcf",
                "MAP",
                "-R",
                "REF",
                "-o",
                "OUT",
            ],
        ),
        (
            "gz_map.vcf",
            vec![
                "convert-haplotype-database-to-vcf",
                "MAP_GZ",
                "--reference-sequence",
                "REF",
                "-o",
                "OUT",
            ],
        ),
        (
            "vcf_map.vcf",
            vec![
                "convert-haplotype-database-to-vcf",
                "MAP_VCF",
                "-R",
                "REF",
                "-o",
                "OUT",
            ],
        ),
    ] {
        let out = dir.join(name);
        let out_text = out.display().to_string();
        let args: Vec<String> = args
            .iter()
            .map(|a| {
                a.replace("OUT", &out_text)
                    .replace("MAP_GZ", MAP_GZ)
                    .replace("MAP_VCF", MAP_VCF)
                    .replace("MAP", MAP)
                    .replace("REF", REF)
            })
            .collect();
        let args: Vec<&str> = args.iter().map(String::as_str).collect();
        let output = bammetrics(&args);
        assert!(output.status.success(), "{args:?}: {}", stderr(&output));
        assert!(dir.join(format!("{name}.idx")).is_file(), "{name}.idx");
        written.push(body(&out));
    }
    assert!(written.windows(2).all(|w| w[0] == w[1]));
    assert!(written[0].contains("\tGT:PS\t"));
    assert_eq!(
        files(&dir).iter().filter(|n| n.ends_with(".md5")).count(),
        0
    );
}

#[test]
fn convert_failed_run_leaves_no_file() {
    let dir = fresh_dir("failed");
    for (input, output, code, message) in [
        (
            REFMISMATCH,
            "a.vcf",
            1,
            "One of the two alleles should agree with the reference: chr1:",
        ),
        (
            DUPLOCUS,
            "b.vcf",
            1,
            "Same snp name cannot be used twicechr1:",
        ),
        (MAP, "c.bcf", 1, "which BCF cannot hold"),
        (MAP, "d.vcf.gz", 1, "Problem writing haplotype map to"),
    ] {
        let out = dir.join(output).display().to_string();
        let reference = if output == "d.vcf.gz" {
            "tests/data/fingerprint/map.vcf"
        } else {
            REF
        };
        let output = bammetrics(&[
            "ConvertHaplotypeDatabaseToVcf",
            &format!("I={input}"),
            &format!("R={reference}"),
            &format!("O={out}"),
        ]);
        assert_eq!(
            output.status.code(),
            Some(code),
            "{input}: {}",
            stderr(&output)
        );
        assert!(stderr(&output).contains(message), "{}", stderr(&output));
        assert!(files(&dir).is_empty(), "{input}: {:?}", files(&dir));
    }
    let verb = bammetrics(&[
        "convert-haplotype-database-to-vcf",
        MAP,
        "-R",
        REF,
        "-o",
        &dir.join("e.bcf").display().to_string(),
    ]);
    assert_eq!(verb.status.code(), Some(2), "{}", stderr(&verb));
    assert!(files(&dir).is_empty());
}

#[test]
fn convert_refused_as_chain_step() {
    let dir = fresh_dir("chain");
    let out = dir.join("r").display().to_string();
    for source in [MD, VCF] {
        let output = bammetrics(&[
            "chain",
            source,
            "convert-haplotype-database-to-vcf",
            "-o",
            &out,
        ]);
        assert_eq!(output.status.code(), Some(2), "{}", stderr(&output));
        assert!(
            stderr(&output).contains("reads a MAP file"),
            "{}",
            stderr(&output)
        );
    }
    assert!(files(&dir).is_empty());
}
