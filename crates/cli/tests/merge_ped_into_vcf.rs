//! Wave W18: `merge-ped-into-vcf`, Picard's `MergePedIntoVcf`, as a verb and
//! as a transform of a variant stream. The three spellings write the same
//! file; chained equals staged at the first, a middle and the last position
//! before `write`, for a plain and a BGZF VCF; the checks and the refusals
//! that need no Picard.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const VCF: &str = "tests/data/zcall/sample.vcf";
const VCF_GZ: &str = "tests/data/zcall/sample.vcf.gz";
const PED: &str = "tests/data/zcall/z.ped";
const MAP: &str = "tests/data/zcall/z.map";
const THRESHOLDS: &str = "tests/data/zcall/z.thresholds";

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
        "bammetrics-merge-ped-{}-{name}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch dir");
    dir
}

fn listing(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = fs::read_dir(dir)
        .expect("dir")
        .map(|e| e.expect("entry").file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    names
}

/// The header and record lines of a VCF, plain or BGZF.
fn text(path: &Path) -> String {
    let mut lines = bammetrics_core::vcf::VcfLines::open(path).expect("opens");
    let mut out = lines.header().text();
    let mut line = String::new();
    while lines.next_line(&mut line).expect("reads") {
        out.push_str(&line);
        out.push('\n');
    }
    out
}

fn stderr(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).into_owned()
}

fn ok(args: &[&str]) {
    let run = bammetrics(args);
    assert!(run.status.success(), "{args:?}: {}", stderr(&run));
}

/// The step's own options.
const SIDES: [&str; 8] = [
    "--ped-file",
    PED,
    "--map-file",
    MAP,
    "--zcall-thresholds-file",
    THRESHOLDS,
    "--zcall-version",
    "1.0",
];

#[test]
fn the_spellings_write_one_file() {
    let dir = fresh_dir("spellings");
    let d = |name: &str| dir.join(name).display().to_string();
    let (a, b, c, e) = (d("a.vcf"), d("b.vcf"), d("c.vcf"), d("e.vcf"));
    let mut verb = vec!["merge-ped-into-vcf", VCF, "-q", "-o", &a];
    verb.extend(SIDES);
    ok(&verb);
    ok(&[
        "MergePedIntoVcf",
        &format!("ORIGINAL_VCF={VCF}"),
        &format!("PED_FILE={PED}"),
        &format!("MAP_FILE={MAP}"),
        &format!("ZCALL_THRESHOLDS_FILE={THRESHOLDS}"),
        "ZCALL_VERSION=1.0",
        &format!("O={b}"),
    ]);
    ok(&[
        "MergePedIntoVcf",
        "--VCF",
        VCF,
        "--PED",
        PED,
        "--MAP",
        MAP,
        "--ZCALL_T_FILE",
        THRESHOLDS,
        "--ZCALL_VERSION",
        "1.0",
        "--O",
        &c,
    ]);
    let mut gz_source = vec!["merge-ped-into-vcf", VCF_GZ, "-q", "-o", &e];
    gz_source.extend(SIDES);
    ok(&gz_source);
    for other in [&b, &c, &e] {
        assert_eq!(text(Path::new(&a)), text(Path::new(other)), "{other}");
    }
    let written = text(Path::new(&a));
    assert!(written.contains("##zcallVersion=1.0\n"), "{written}");
    assert!(
        written.contains("##zcallThresholds=z.thresholds\n"),
        "{written}"
    );
    assert!(
        written.contains("GT:GTA:GTZ:IGC\t0/1:0/1:0/1:0.9"),
        "{written}"
    );
    // The index is always written.
    assert!(dir.join("a.vcf.idx").exists());
    fs::remove_dir_all(dir).expect("clean");
}

/// Each chain (its steps after the source) against the same verbs run one
/// after the other on files.
#[test]
fn chained_equals_staged_at_every_position() {
    let dir = fresh_dir("positions");
    let d = |name: &str| dir.join(name).display().to_string();
    let merge: Vec<&str> = std::iter::once("merge-ped-into-vcf").chain(SIDES).collect();
    let rename = vec!["rename-sample-in-vcf", "--new-sample-name", "X"];
    let chains: [(&str, Vec<Vec<&str>>); 4] = [
        ("first", vec![merge.clone()]),
        ("middle", vec![rename.clone(), merge.clone()]),
        ("last", vec![merge.clone(), rename.clone()]),
        ("both", vec![rename.clone(), merge.clone(), rename]),
    ];
    for (label, steps) in chains {
        for ext in ["vcf", "vcf.gz"] {
            let chained = d(&format!("{label}_chained.{ext}"));
            let staged = d(&format!("{label}_staged.{ext}"));
            let mut args = vec!["chain", VCF, "-q"];
            for step in &steps {
                args.extend(step.iter().copied());
            }
            args.extend(["-o", &chained]);
            ok(&args);
            let mut from = VCF.to_owned();
            for (i, step) in steps.iter().enumerate() {
                let to = if i + 1 == steps.len() {
                    staged.clone()
                } else {
                    d(&format!("{label}_{i}.vcf"))
                };
                let mut args = vec![step[0], from.as_str(), "-q", "-o", to.as_str()];
                args.extend(&step[1..]);
                ok(&args);
                from = to;
            }
            assert_eq!(
                text(Path::new(&chained)),
                text(Path::new(&staged)),
                "{label} {ext}"
            );
        }
    }
    let first = text(&dir.join("first_chained.vcf"));
    assert!(first.contains("AC=1;AF=0.500;ALLELE_A=C*"), "{first}");
    assert!(first.contains("##zcallVersion=1.0\n"), "{first}");
    let last = text(&dir.join("last_chained.vcf.gz"));
    assert!(last.contains("\tFORMAT\tX\n"), "{last}");
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn a_write_step_indexes_the_zcalled_stream() {
    let dir = fresh_dir("index");
    let d = |name: &str| dir.join(name).display().to_string();
    let chained = d("w.vcf.gz");
    let mut args = vec!["chain", VCF_GZ, "-q", "merge-ped-into-vcf"];
    args.extend(SIDES);
    args.extend(["+", "write", &chained, "--index"]);
    ok(&args);
    let staged = d("s.vcf.gz");
    let mut verb = vec!["merge-ped-into-vcf", VCF_GZ, "-q", "-o", &staged];
    verb.extend(SIDES);
    ok(&verb);
    assert_eq!(text(Path::new(&chained)), text(Path::new(&staged)));
    assert_eq!(
        fs::read(dir.join("w.vcf.gz.tbi")).expect("chain index"),
        fs::read(dir.join("s.vcf.gz.tbi")).expect("staged index")
    );
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn the_checks_and_refusals_leave_no_file() {
    let dir = fresh_dir("refused");
    let d = |name: &str| dir.join(name).display().to_string();
    let out = d("o.vcf");
    // Two samples: Picard's PicardException.
    let mut args = vec![
        "merge-ped-into-vcf",
        "tests/data/zcall/two_samples.vcf",
        "-q",
        "-o",
        &out,
    ];
    args.extend(SIDES);
    let run = bammetrics(&args);
    assert_eq!(run.status.code(), Some(1), "{}", stderr(&run));
    assert!(
        stderr(&run).contains("MergePedIntoVCF only works with single-sample VCFs."),
        "{}",
        stderr(&run)
    );
    // A lower-case PED allele fails at its record, after the file is opened.
    let mut args = vec!["merge-ped-into-vcf", VCF, "-q", "-o", &out];
    args.extend(["--ped-file", "tests/data/zcall/bad.ped"]);
    args.extend(["--map-file", MAP, "--zcall-thresholds-file", THRESHOLDS]);
    args.extend(["--zcall-version", "1.0"]);
    let run = bammetrics(&args);
    assert_eq!(run.status.code(), Some(1), "{}", stderr(&run));
    assert!(
        stderr(&run).contains("picard.PicardException: Illegal allele: b"),
        "{}",
        stderr(&run)
    );
    // The same in a chain.
    let mut args = vec!["chain", VCF, "-q", "merge-ped-into-vcf"];
    args.extend(["--ped-file", "tests/data/zcall/bad.ped"]);
    args.extend(["--map-file", MAP, "--zcall-thresholds-file", THRESHOLDS]);
    args.extend(["--zcall-version", "1.0", "-o", &out]);
    let run = bammetrics(&args);
    assert_eq!(run.status.code(), Some(1), "{}", stderr(&run));
    // A missing option, a write-step option and a BAM stream.
    let run = bammetrics(&["merge-ped-into-vcf", VCF, "-q", "-o", &out]);
    assert_eq!(run.status.code(), Some(2), "{}", stderr(&run));
    let mut args = vec![
        "chain",
        VCF,
        "-q",
        "merge-ped-into-vcf",
        "--compression-level",
        "3",
    ];
    args.extend(SIDES);
    args.extend(["-o", &out]);
    let run = bammetrics(&args);
    assert_eq!(run.status.code(), Some(2), "{}", stderr(&run));
    let mut args = vec![
        "chain",
        "tests/data/markdup.bam",
        "-q",
        "merge-ped-into-vcf",
    ];
    args.extend(SIDES);
    let pre = d("pre");
    args.extend(["-o", &pre]);
    let run = bammetrics(&args);
    assert_eq!(run.status.code(), Some(2), "{}", stderr(&run));
    assert!(
        stderr(&run).contains("reads VCF records"),
        "{}",
        stderr(&run)
    );
    assert!(listing(&dir).is_empty(), "{:?}", listing(&dir));
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn an_output_that_is_an_input_is_refused_and_an_earlier_output_stays() {
    let dir = fresh_dir("same");
    let input = dir.join("in.vcf");
    fs::copy(root().join(VCF), &input).expect("copy");
    let before = fs::read(&input).expect("input");
    let name = input.display().to_string();
    let mut args = vec!["merge-ped-into-vcf", &name, "-q", "-o", &name];
    args.extend(SIDES);
    let run = bammetrics(&args);
    assert_eq!(run.status.code(), Some(2), "{}", stderr(&run));
    assert_eq!(fs::read(&input).expect("kept"), before);
    // A side file as the output.
    let ped = dir.join("z.ped");
    fs::copy(root().join(PED), &ped).expect("copy");
    let ped_name = ped.display().to_string();
    let run = bammetrics(&[
        "merge-ped-into-vcf",
        VCF,
        "-q",
        "-o",
        &ped_name,
        "--ped-file",
        &ped_name,
        "--map-file",
        MAP,
        "--zcall-thresholds-file",
        THRESHOLDS,
        "--zcall-version",
        "1.0",
    ]);
    assert_eq!(run.status.code(), Some(2), "{}", stderr(&run));
    // An earlier output stays when the run fails.
    let out = dir.join("o.vcf");
    fs::write(&out, "earlier\n").expect("earlier");
    let out_name = out.display().to_string();
    let mut args = vec!["merge-ped-into-vcf", VCF, "-q", "-o", &out_name];
    args.extend(["--ped-file", "tests/data/zcall/bad.ped"]);
    args.extend(["--map-file", MAP, "--zcall-thresholds-file", THRESHOLDS]);
    args.extend(["--zcall-version", "1.0"]);
    let run = bammetrics(&args);
    assert_eq!(run.status.code(), Some(1), "{}", stderr(&run));
    assert_eq!(fs::read_to_string(&out).expect("kept"), "earlier\n");
    assert_eq!(listing(&dir), ["in.vcf", "o.vcf", "z.ped"]);
    fs::remove_dir_all(dir).expect("clean");
}
