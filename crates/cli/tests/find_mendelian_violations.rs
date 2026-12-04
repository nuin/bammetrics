//! Wave W18: `find-mendelian-violations` on its own and as a tap of a
//! variant stream (docs/chaining.md section 33). The verb writes what the
//! Picard face writes; chained equals staged with the tap at the first, a
//! middle and the last position before `write`, into a `.vcf` and a
//! `.vcf.gz`; `--vcf-dir` writes one VCF per family and is refused in a
//! chain; a failed run keeps an earlier `OUTPUT`.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const TRIO: &str = "tests/data/mendelian/trio.vcf.gz";
const PED: &str = "tests/data/mendelian/families.ped";
const PRESENT: &str = "tests/data/mendelian/present.ped";
const NO_PL: &str = "tests/data/mendelian/no_pl.vcf.gz";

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
        "bammetrics-mendelian-{}-{name}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch dir");
    dir
}

fn stderr(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).into_owned()
}

/// A metrics file without its `StringHeader` lines.
fn body(path: &Path) -> String {
    let text = fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut out = String::new();
    let mut skip = false;
    for line in text.lines() {
        if skip {
            skip = false;
            continue;
        }
        if line == "## htsjdk.samtools.metrics.StringHeader" {
            skip = true;
            continue;
        }
        out.push_str(line);
        out.push('\n');
    }
    out
}

/// The one file of `dir` whose name ends in `.mendelian_violation_metrics`.
fn tap_file(dir: &Path) -> PathBuf {
    let found: Vec<PathBuf> = fs::read_dir(dir)
        .expect("dir")
        .map(|e| e.expect("entry").path())
        .filter(|p| {
            p.to_string_lossy()
                .ends_with(".mendelian_violation_metrics")
        })
        .collect();
    assert_eq!(found.len(), 1, "{found:?}");
    found.into_iter().next().expect("one")
}

#[test]
fn the_verb_writes_what_the_picard_face_writes() {
    let dir = fresh_dir("verb");
    let picard = dir.join("picard.txt");
    let verb = dir.join("verb.txt");
    let run = bammetrics(&[
        "FindMendelianViolations",
        &format!("I={TRIO}"),
        &format!("TRIOS={PED}"),
        &format!("O={}", picard.display()),
    ]);
    assert!(run.status.success(), "{}", stderr(&run));
    assert!(
        stderr(&run).contains(
            "Removing trio due to the following missing samples in VCF: [absent_mom, \
             absent_dad, absent_kid]"
        ),
        "{}",
        stderr(&run)
    );
    let run = bammetrics(&[
        "find-mendelian-violations",
        TRIO,
        "--trios",
        PED,
        "-o",
        verb.to_str().expect("utf-8"),
    ]);
    assert!(run.status.success(), "{}", stderr(&run));
    let text = body(&picard);
    assert_eq!(text, body(&verb));
    assert!(text.contains("\nF1\tmom\tdad\tkid\tMale\t"), "{text}");
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn chained_equals_staged_at_every_position() {
    let dir = fresh_dir("chain");
    let d = |name: &str| dir.join(name).display().to_string();
    // Staged: the tool on the source and on the FilterVcf output.
    let filtered = d("filtered.vcf.gz");
    let run = bammetrics(&["filter-vcf", TRIO, "--min-dp", "25", "-o", &filtered]);
    assert!(run.status.success(), "{}", stderr(&run));
    let staged = |input: &str, name: &str| {
        let out = d(name);
        let run = bammetrics(&[
            "find-mendelian-violations",
            input,
            "--trios",
            PED,
            "-o",
            &out,
        ]);
        assert!(run.status.success(), "{}", stderr(&run));
        body(Path::new(&out))
    };
    let on_source = staged(TRIO, "source.txt");
    let on_filtered = staged(&filtered, "filtered.txt");
    assert_ne!(on_source, on_filtered, "the filter changes the counts");
    let fmv = ["find-mendelian-violations", "--trios", PED];
    let filter = ["filter-vcf", "--min-dp", "25"];
    let dictionary = [
        "update-vcf-sequence-dictionary",
        "--sequence-dictionary",
        TRIO,
    ];
    let cases: [(&str, Vec<&str>, &String); 3] = [
        ("first", [&fmv[..], &filter[..]].concat(), &on_source),
        (
            "middle",
            [&filter[..], &fmv[..], &dictionary[..]].concat(),
            &on_filtered,
        ),
        ("last", [&filter[..], &fmv[..]].concat(), &on_filtered),
    ];
    for (label, steps, want) in cases {
        for suffix in [".vcf", ".vcf.gz"] {
            let case = dir.join(format!("{label}{}", suffix.replace('.', "_")));
            fs::create_dir_all(&case).expect("case dir");
            let out = case.join(format!("r{suffix}"));
            let mut args = vec!["chain", TRIO, "-q"];
            args.extend(steps.iter().copied());
            let out_text = out.display().to_string();
            args.extend(["-o", &out_text]);
            let run = bammetrics(&args);
            assert!(run.status.success(), "{label}{suffix}: {}", stderr(&run));
            assert_eq!(&body(&tap_file(&case)), want, "{label}{suffix}");
            assert!(out.exists(), "{label}{suffix}: the VCF");
        }
    }
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn vcf_dir_writes_a_file_per_family_and_is_refused_in_a_chain() {
    let dir = fresh_dir("families");
    let families = dir.join("families");
    fs::create_dir_all(&families).expect("families");
    let out = dir.join("m.txt");
    let run = bammetrics(&[
        "find-mendelian-violations",
        TRIO,
        "--trios",
        PRESENT,
        "--vcf-dir",
        families.to_str().expect("utf-8"),
        "-o",
        out.to_str().expect("utf-8"),
    ]);
    assert!(run.status.success(), "{}", stderr(&run));
    let mut names: Vec<String> = fs::read_dir(&families)
        .expect("dir")
        .map(|e| e.expect("entry").file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    assert_eq!(names, ["F1.vcf", "F2.vcf"]);
    let f1 = fs::read_to_string(families.join("F1.vcf")).expect("F1");
    assert!(f1.contains("\tFORMAT\tmom\tdad\tkid\n"), "{f1}");
    assert!(f1.contains(";MV=Diploid_Denovo\t"), "{f1}");
    // The second sibling's samples head the shared file.
    let f2 = fs::read_to_string(families.join("F2.vcf")).expect("F2");
    assert!(f2.contains("\tFORMAT\tmother2\tfather2\tsib2\n"), "{f2}");
    let chain = bammetrics(&[
        "chain",
        TRIO,
        "find-mendelian-violations",
        "--trios",
        PRESENT,
        "--vcf-dir",
        families.to_str().expect("utf-8"),
        "-o",
        dir.join("c.vcf").to_str().expect("utf-8"),
    ]);
    assert_eq!(chain.status.code(), Some(2), "{}", stderr(&chain));
    assert!(stderr(&chain).contains("VCF_DIR"), "{}", stderr(&chain));
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn a_failed_run_keeps_the_earlier_output() {
    let dir = fresh_dir("failed");
    let out = dir.join("m.txt");
    fs::write(&out, "earlier").expect("earlier");
    let run = bammetrics(&[
        "find-mendelian-violations",
        NO_PL,
        "--trios",
        PED,
        "-o",
        out.to_str().expect("utf-8"),
    ]);
    assert_eq!(run.status.code(), Some(1), "{}", stderr(&run));
    assert!(stderr(&run).contains("no PL"), "{}", stderr(&run));
    assert_eq!(fs::read(&out).expect("kept"), b"earlier");
    let missing = bammetrics(&[
        "find-mendelian-violations",
        TRIO,
        "--trios",
        PED,
        "--female-chroms",
        "Y",
        "-o",
        out.to_str().expect("utf-8"),
    ]);
    assert!(!missing.status.success());
    assert!(
        stderr(&missing).contains(
            "The following chromosomes were listed as both male and female sex chromosomes: [Y]"
        ),
        "{}",
        stderr(&missing)
    );
    assert_eq!(fs::read(&out).expect("kept"), b"earlier");
    fs::remove_dir_all(dir).expect("clean");
}

/// `--format json` alone writes the JSON form at `-o` and no Picard file:
/// the registry writes the metrics, so the tool takes no `OUTPUT`.
#[test]
fn format_json_alone_writes_the_json_form() {
    let dir = fresh_dir("json");
    let out = dir.join("mv.json");
    let run = bammetrics(&[
        "find-mendelian-violations",
        TRIO,
        "--trios",
        PRESENT,
        "--format",
        "json",
        "-o",
        out.to_str().expect("utf-8"),
    ]);
    assert!(run.status.success(), "{}", stderr(&run));
    let text = fs::read_to_string(&out).expect("the JSON form");
    assert!(text.contains("\"FAMILY_ID\""), "{text}");
    assert!(text.contains("bammetrics.metrics/1"), "{text}");
}
