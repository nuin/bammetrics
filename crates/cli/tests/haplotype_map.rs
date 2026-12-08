//! Wave W26: `convert-haplotype-database-to-vcf` and
//! `lift-over-haplotype-map` against the Picard faces of
//! `ConvertHaplotypeDatabaseToVcf` and `LiftOverHaplotypeMap`. The verb and
//! the face write the same file (and the same exit code: 101 when a SNP did
//! not lift); a failed run leaves no file; both tools are refused as chain
//! steps on both stream kinds.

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
const LIFT_CHAIN: &str = "tests/data/fingerprint/lift.chain";
const LIFT_ALL_CHAIN: &str = "tests/data/fingerprint/lift_all.chain";
const LIFT_DICT: &str = "tests/data/fingerprint/lift_target.dict";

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

/// Every spelling of a lift of the fixture map through `lift.chain`, whose
/// gap holds rs7: the same file, and exit 101, from the face and the verb.
#[test]
fn lift_verb_equals_picard_face() {
    let dir = fresh_dir("lift_faces");
    let mut written = Vec::new();
    for (name, args) in [
        (
            "face.txt",
            vec![
                "LiftOverHaplotypeMap",
                "I=L_MAP",
                "CHAIN=L_CHAIN",
                "SD=L_DICT",
                "O=L_OUT",
            ],
        ),
        (
            "dashed.txt",
            vec![
                "LiftOverHaplotypeMap",
                "--INPUT",
                "L_MAP",
                "--CHAIN",
                "L_CHAIN",
                "--SEQUENCE_DICTIONARY",
                "L_DICT",
                "-O",
                "L_OUT",
            ],
        ),
        (
            "verb.txt",
            vec![
                "lift-over-haplotype-map",
                "L_MAP",
                "--chain",
                "L_CHAIN",
                "--sequence-dictionary",
                "L_DICT",
                "-o",
                "L_OUT",
            ],
        ),
        (
            "short.txt",
            vec![
                "lift-over-haplotype-map",
                "L_MAP_GZ",
                "--chain",
                "L_CHAIN",
                "SD=L_DICT",
                "-o",
                "L_OUT",
            ],
        ),
    ] {
        let out = dir.join(name).display().to_string();
        let args: Vec<String> = args
            .iter()
            .map(|a| {
                a.replace("L_OUT", &out)
                    .replace("L_MAP_GZ", MAP_GZ)
                    .replace("L_MAP", MAP)
                    .replace("L_CHAIN", LIFT_CHAIN)
                    .replace("L_DICT", LIFT_DICT)
            })
            .collect();
        let args: Vec<&str> = args.iter().map(String::as_str).collect();
        let output = bammetrics(&args);
        assert_eq!(
            output.status.code(),
            Some(101),
            "{args:?}: {}",
            stderr(&output)
        );
        assert!(stderr(&output).is_empty(), "{}", stderr(&output));
        written.push(fs::read_to_string(dir.join(name)).expect("lifted map"));
    }
    assert!(written.windows(2).all(|w| w[0] == w[1]));
    assert!(!written[0].contains("\trs7\t"), "{}", written[0]);
    assert!(written[0].starts_with("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100000\n@SQ\tSN:chrB\t"));
}

/// No SNP in a gap: exit 0 on both faces.
#[test]
fn lift_all_lifted_exits_0() {
    let dir = fresh_dir("lift_all");
    let out = dir.join("a.txt").display().to_string();
    let face = bammetrics(&[
        "LiftOverHaplotypeMap",
        &format!("I={MAP}"),
        &format!("CHAIN={LIFT_ALL_CHAIN}"),
        &format!("SD={LIFT_DICT}"),
        &format!("O={out}"),
    ]);
    assert_eq!(face.status.code(), Some(0), "{}", stderr(&face));
    let verb_out = dir.join("b.txt").display().to_string();
    let verb = bammetrics(&[
        "lift-over-haplotype-map",
        MAP,
        "--chain",
        LIFT_ALL_CHAIN,
        "--sequence-dictionary",
        LIFT_DICT,
        "-o",
        &verb_out,
    ]);
    assert_eq!(verb.status.code(), Some(0), "{}", stderr(&verb));
    let a = fs::read_to_string(&out).expect("a.txt");
    assert_eq!(a, fs::read_to_string(&verb_out).expect("b.txt"));
    assert_eq!(a.lines().filter(|l| l.starts_with("chr")).count(), 25);
}

/// A verb run with a SNP that did not lift writes -o, then exits 101.
#[test]
fn status_reaches_exit_code() {
    let dir = fresh_dir("lift_status");
    let out = dir.join("m.txt.gz");
    let verb = bammetrics(&[
        "lift-over-haplotype-map",
        MAP,
        "--chain",
        LIFT_CHAIN,
        "--sequence-dictionary",
        LIFT_DICT,
        "-o",
        &out.display().to_string(),
    ]);
    assert_eq!(verb.status.code(), Some(101), "{}", stderr(&verb));
    let bytes = fs::read(&out).expect("written before the exit");
    assert_eq!(&bytes[12..14], b"BC");
    assert_eq!(files(&dir), ["m.txt.gz"]);
}

#[test]
fn lift_failed_run_leaves_no_file() {
    let dir = fresh_dir("lift_failed");
    let missing = dir.join("missing.chain");
    fs::write(
        &missing,
        "chain 1 chr1 100000 + 0 100000 chrX 100000 + 0 100000 1\n100000\n\n",
    )
    .expect("chain");
    for (map, chain, message) in [
        (
            MAP,
            missing.display().to_string(),
            "Sequence chrX from chain file is not found in sequence dictionary.",
        ),
        (
            DUPLOCUS,
            LIFT_CHAIN.to_owned(),
            "Same snp name cannot be used twicechr1:",
        ),
    ] {
        let out = dir.join("o.txt").display().to_string();
        let face = bammetrics(&[
            "LiftOverHaplotypeMap",
            &format!("I={map}"),
            &format!("CHAIN={chain}"),
            &format!("SD={LIFT_DICT}"),
            &format!("O={out}"),
        ]);
        assert_eq!(face.status.code(), Some(1), "{}", stderr(&face));
        assert!(stderr(&face).contains(message), "{}", stderr(&face));
        assert_eq!(files(&dir), ["missing.chain"]);
    }
}

#[test]
fn lift_refused_as_chain_step() {
    let dir = fresh_dir("lift_chain");
    let out = dir.join("r").display().to_string();
    for source in [MD, VCF] {
        let output = bammetrics(&["chain", source, "lift-over-haplotype-map", "-o", &out]);
        assert_eq!(output.status.code(), Some(2), "{}", stderr(&output));
        assert!(
            stderr(&output).contains("reads a MAP file"),
            "{}",
            stderr(&output)
        );
    }
    assert!(files(&dir).is_empty());
}
