//! The simpler chain grammar (docs/chaining.md, sections 22 to 26): steps
//! without `+`, `-o` naming the result BAM, the user config file and
//! `BAMMETRICS_REFERENCE`, the dictionary defaults and the recipes. Each
//! new form is checked against the old form it stands for: the same files,
//! byte for byte, apart from the path of the output directory in the
//! command lines the metrics files carry.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("repository root")
}

/// A fresh directory under the system temporary directory.
fn fresh_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-chain-grammar-{}-{name}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("directory");
    dir
}

/// The binary from the repository root, with `config` as its config
/// directory (`XDG_CONFIG_HOME`) and no `BAMMETRICS_REFERENCE` unless
/// `env_reference` names one.
fn run_with(args: &[&str], config: &Path, env_reference: Option<&str>) -> Output {
    let mut command = Command::new(env!("CARGO_BIN_EXE_bammetrics"));
    command
        .args(args)
        .current_dir(root())
        .env("XDG_CONFIG_HOME", config)
        .env_remove("BAMMETRICS_REFERENCE");
    if let Some(reference) = env_reference {
        command.env("BAMMETRICS_REFERENCE", reference);
    }
    command.output().expect("run bammetrics")
}

fn ok(output: &Output) -> String {
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    assert_eq!(output.status.code(), Some(0), "{stderr}");
    stderr
}

fn usage_error(output: &Output) -> String {
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    assert_eq!(output.status.code(), Some(2), "{stderr}");
    stderr
}

/// The files of `dir`, sorted by name.
fn names(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = fs::read_dir(dir)
        .expect("read dir")
        .map(|e| e.expect("entry").file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    names
}

/// The bytes of each file of `a` and `b`, the directory paths and the
/// clock line of a metrics file aside.
fn same_files(a: &Path, b: &Path) {
    assert_eq!(names(a), names(b));
    for name in names(a) {
        let (left, right) = (
            fs::read(a.join(&name)).expect("a"),
            fs::read(b.join(&name)).expect("b"),
        );
        if name.ends_with(".bam") || name.ends_with(".bai") {
            assert!(left == right, "{name} differs");
            continue;
        }
        let clean = |bytes: &[u8], dir: &Path| {
            String::from_utf8_lossy(bytes)
                .replace(&dir.display().to_string(), "DIR")
                .lines()
                .filter(|line| !line.starts_with("# Started on"))
                .collect::<Vec<_>>()
                .join("\n")
        };
        assert_eq!(clean(&left, a), clean(&right, b), "{name}");
    }
}

fn config_dir(name: &str, text: Option<&str>) -> PathBuf {
    let dir = fresh_dir(name);
    if let Some(text) = text {
        fs::create_dir_all(dir.join("bammetrics")).expect("config");
        fs::write(dir.join("bammetrics/config.toml"), text).expect("config file");
    }
    dir
}

const SOURCE: &str = "tests/data/insert_size.bam";
const REFERENCE: &str = "tests/data/ref_100k.fa";

/// The owner's example: `chain BAM reorder-sam insert-size -o r.bam` with
/// the reference from the config file, against `chain BAM -R FASTA -o r +
/// reorder-sam --sequence-dictionary FAI + insert-size + write r.bam
/// --index`.
#[test]
fn the_short_form_writes_what_the_long_form_writes() {
    let reference = root().join(REFERENCE);
    let config = config_dir(
        "short-config",
        Some(&format!("reference = \"{}\"\n", reference.display())),
    );
    let (new, old) = (fresh_dir("short-new"), fresh_dir("short-old"));
    let short = new.join("r.bam");
    let stderr = ok(&run_with(
        &[
            "chain",
            SOURCE,
            "reorder-sam",
            "insert-size",
            "-o",
            short.to_str().expect("utf-8"),
        ],
        &config,
        None,
    ));
    assert!(stderr.contains("SEQUENCE_DICTIONARY: the dictionary is the reference's index"));
    let prefix = old.join("r");
    let fai = format!("{REFERENCE}.fai");
    ok(&run_with(
        &[
            "chain",
            SOURCE,
            "-R",
            REFERENCE,
            "-o",
            prefix.to_str().expect("utf-8"),
            "+",
            "reorder-sam",
            "--sequence-dictionary",
            &fai,
            "+",
            "insert-size",
            "+",
            "write",
            old.join("r.bam").to_str().expect("utf-8"),
            "--index",
        ],
        &config,
        None,
    ));
    assert_eq!(names(&new), ["r.bai", "r.bam", "r.insert_size_metrics"]);
    same_files(&new, &old);
}

/// Steps without `+` chain as the `+` form does: mark-duplicates, two
/// taps and write, records handed on in memory.
#[test]
fn steps_without_plus_equal_steps_with_plus() {
    let config = config_dir("bare-config", None);
    let (bare, plus) = (fresh_dir("bare"), fresh_dir("plus"));
    let out = |dir: &Path, name: &str| dir.join(name).display().to_string();
    ok(&run_with(
        &[
            "chain",
            "tests/data/markdup.bam",
            "mark-duplicates",
            "--program-group-command-line",
            "pinned",
            "--as",
            "insert-size",
            "insert-size",
            "--minimum-pct",
            "0.1",
            "quality-yield",
            "write",
            &out(&bare, "m.bam"),
            "--index",
            "-o",
            &out(&bare, "s"),
        ],
        &config,
        None,
    ));
    ok(&run_with(
        &[
            "chain",
            "tests/data/markdup.bam",
            "-o",
            &out(&plus, "s"),
            "+",
            "mark-duplicates",
            "--program-group-command-line",
            "pinned",
            "--as",
            "insert-size",
            "+",
            "insert-size",
            "--minimum-pct",
            "0.1",
            "+",
            "quality-yield",
            "+",
            "write",
            &out(&plus, "m.bam"),
            "--index",
        ],
        &config,
        None,
    ));
    same_files(&bare, &plus);
    assert!(names(&bare).contains(&"s.insert-size.duplication_metrics".to_owned()));
}

/// `BAMMETRICS_REFERENCE` replaces the file's reference, `-R` both, and
/// `--no-config` leaves the file unread.
#[test]
fn the_reference_comes_from_r_then_the_variable_then_the_file() {
    let config = config_dir(
        "order-config",
        Some("reference = \"/nowhere/file.fa\"\nthreads = 2\n"),
    );
    let printed = ok(&run_with(&["config"], &config, None));
    assert_eq!(printed, "");
    let text = String::from_utf8(run_with(&["config"], &config, None).stdout).expect("text");
    assert!(
        text.contains("reference    /nowhere/file.fa (from "),
        "{text}"
    );
    assert!(text.contains("config.toml:1)"), "{text}");
    let env = root().join(REFERENCE).display().to_string();
    let text = String::from_utf8(run_with(&["config"], &config, Some(&env)).stdout).expect("text");
    assert!(
        text.contains(&format!("reference    {env} (from BAMMETRICS_REFERENCE)")),
        "{text}"
    );
    let text = String::from_utf8(run_with(&["config", "--no-config"], &config, None).stdout)
        .expect("text");
    assert!(text.contains("(not read (--no-config))") && text.contains("reference    none"));
    // The file's reference is missing: an input error that names the file.
    let dir = fresh_dir("order-run");
    let r = dir.join("r.bam").display().to_string();
    let output = run_with(&["chain", SOURCE, "reorder-sam", "-o", &r], &config, None);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(1), "{stderr}");
    assert!(
        stderr.contains("/nowhere/file.fa not found (the reference of "),
        "{stderr}"
    );
    // The variable or -R wins over the file.
    ok(&run_with(
        &["chain", SOURCE, "reorder-sam", "-o", &r],
        &config,
        Some(&env),
    ));
    ok(&run_with(
        &["chain", SOURCE, "reorder-sam", "-R", REFERENCE, "-o", &r],
        &config,
        None,
    ));
    // --no-config: no reference, so reorder-sam has no dictionary.
    let stderr = usage_error(&run_with(
        &["chain", SOURCE, "reorder-sam", "-o", &r, "--no-config"],
        &config,
        None,
    ));
    assert!(stderr.contains("missing --sequence-dictionary"), "{stderr}");
}

/// A tool verb that reads a reference takes the config's; the Picard face
/// never does.
#[test]
fn a_tool_verb_takes_the_config_reference_and_the_picard_face_does_not() {
    let reference = root().join(REFERENCE);
    let config = config_dir(
        "verb-config",
        Some(&format!("reference = \"{}\"\n", reference.display())),
    );
    let dir = fresh_dir("verb");
    let verb = dir.join("verb.txt");
    ok(&run_with(
        &[
            "alignment-summary",
            SOURCE,
            "-o",
            verb.to_str().expect("utf-8"),
        ],
        &config,
        None,
    ));
    let text = fs::read_to_string(&verb).expect("metrics");
    assert!(
        text.contains(&format!("REFERENCE_SEQUENCE={}", reference.display())),
        "{text}"
    );
    let picard = dir.join("picard.txt");
    ok(&run_with(
        &[
            "CollectAlignmentSummaryMetrics",
            &format!("I={SOURCE}"),
            &format!("O={}", picard.display()),
        ],
        &config,
        None,
    ));
    let text = fs::read_to_string(&picard).expect("metrics");
    assert!(!text.contains("REFERENCE_SEQUENCE="), "{text}");
    let unread = dir.join("unread.txt");
    ok(&run_with(
        &[
            "alignment-summary",
            SOURCE,
            "-o",
            unread.to_str().expect("utf-8"),
            "--no-config",
        ],
        &config,
        None,
    ));
    let text = fs::read_to_string(&unread).expect("metrics");
    assert!(!text.contains("REFERENCE_SEQUENCE="), "{text}");
}

/// The recipe qc-only writes the four files of the same taps chained by
/// hand; a user recipe replaces a shipped one of its name.
#[test]
fn a_recipe_is_its_chain() {
    let config = config_dir("recipe-config", None);
    let (recipe, hand) = (fresh_dir("recipe"), fresh_dir("hand"));
    let prefix = |dir: &Path| dir.join("s").display().to_string();
    ok(&run_with(
        &["qc-only", SOURCE, "-o", &prefix(&recipe)],
        &config,
        None,
    ));
    ok(&run_with(
        &[
            "chain",
            SOURCE,
            "quality-yield",
            "alignment-summary",
            "insert-size",
            "duplicate-metrics",
            "-o",
            &prefix(&hand),
        ],
        &config,
        None,
    ));
    same_files(&recipe, &hand);
    // A user recipe of the same name runs in its place.
    let recipes = config.join("bammetrics/recipes");
    fs::create_dir_all(&recipes).expect("recipes");
    fs::write(
        recipes.join("qc-only.toml"),
        "[recipe]\ndescription = \"mine\"\n\n[[step]]\nverb = \"insert-size\"\n",
    )
    .expect("recipe");
    let mine = fresh_dir("mine");
    ok(&run_with(
        &["qc-only", SOURCE, "-o", &prefix(&mine)],
        &config,
        None,
    ));
    assert_eq!(names(&mine), ["s.insert_size_metrics"]);
    let listed = String::from_utf8(run_with(&["recipes"], &config, None).stdout).expect("text");
    assert!(listed.contains("qc-only     mine (yours)"), "{listed}");
    // A user recipe over the cap is refused, never read whole.
    fs::write(recipes.join("big.toml"), vec![b'#'; 70_000]).expect("big");
    let stderr = usage_error(&run_with(
        &["big", SOURCE, "-o", &prefix(&mine)],
        &config,
        None,
    ));
    assert!(
        stderr.contains("not a recipe: larger than 65536 bytes"),
        "{stderr}"
    );
}

/// A user recipe never sets `resume`; the prefix or temporary directory it
/// sets, and its shadowing of a shipped recipe, print a note before the run.
#[test]
fn a_user_recipe_says_what_it_sets() {
    let config = config_dir("recipe-notes", None);
    let recipes = config.join("bammetrics/recipes");
    fs::create_dir_all(&recipes).expect("recipes");
    let out = fresh_dir("recipe-notes-out");
    let tmp = fresh_dir("recipe-notes-tmp");
    fs::write(
        recipes.join("resumes.toml"),
        "[recipe]\ndescription = \"x\"\n\n[chain]\nresume = true\n\n[[step]]\nverb = \"insert-size\"\n",
    )
    .expect("recipe");
    let stderr = usage_error(&run_with(&["resumes", SOURCE], &config, None));
    assert!(
        stderr.contains("resume: a recipe cannot set it"),
        "{stderr}"
    );
    fs::write(
        recipes.join("qc-only.toml"),
        format!(
            "[recipe]\ndescription = \"mine\"\n\n[chain]\noutput-prefix = \"{}\"\ntmp-dir = \"{}\"\n\n[[step]]\nverb = \"insert-size\"\n",
            out.join("r").display(),
            tmp.display()
        ),
    )
    .expect("recipe");
    let output = run_with(&["qc-only", SOURCE], &config, None);
    let stderr = ok(&output);
    for line in [
        "replaces the shipped recipe of that name",
        &format!(
            "recipe qc-only sets the output prefix {}",
            out.join("r").display()
        ),
        &format!(
            "recipe qc-only sets the temporary directory {}",
            tmp.display()
        ),
    ] {
        assert!(stderr.contains(line), "{line}: {stderr}");
    }
    assert_eq!(names(&out), ["r.insert_size_metrics"]);
    // -o on the command line replaces the recipe's prefix: no note of it.
    let other = fresh_dir("recipe-notes-other");
    let stderr = ok(&run_with(
        &[
            "qc-only",
            SOURCE,
            "-o",
            &other.join("s").display().to_string(),
        ],
        &config,
        None,
    ));
    assert!(!stderr.contains("sets the output prefix"), "{stderr}");
}

/// `write sort-sam` writes the BAM `sort-sam`; after `merge-sam-files` a
/// verb name that is also a file exits 2 and names `./sort-sam`.
#[test]
fn a_verb_name_as_a_path() {
    let dir = fresh_dir("verb-path");
    let source = root().join(SOURCE).display().to_string();
    let run_in = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_bammetrics"))
            .args(args)
            .current_dir(&dir)
            .env("XDG_CONFIG_HOME", &dir)
            .env_remove("BAMMETRICS_REFERENCE")
            .output()
            .expect("run bammetrics")
    };
    ok(&run_in(&[
        "chain",
        &source,
        "write",
        "sort-sam",
        "insert-size",
        "-o",
        "s",
    ]));
    assert_eq!(names(&dir), ["s.insert_size_metrics", "sort-sam"]);
    let stderr = usage_error(&run_in(&[
        "chain",
        &source,
        "merge-sam-files",
        "sort-sam",
        "-o",
        "m.bam",
    ]));
    assert!(
        stderr.contains("sort-sam names a step and a file")
            && stderr.contains("written ./sort-sam"),
        "{stderr}"
    );
}

/// A value with a dot and an `=` after an option is the option's value,
/// never an override; an override still sets the recipe's step.
#[test]
fn an_option_value_is_no_override() {
    let config = config_dir("override-value", None);
    let out = fresh_dir("override-value-out");
    let prefix = out.join("s").display().to_string();
    ok(&run_with(
        &[
            "qc-only",
            SOURCE,
            "-o",
            &prefix,
            "--sample",
            "NA12878.rep=1",
            "--format",
            "picard,json",
            "insert-size.minimum-pct=0.2",
        ],
        &config,
        None,
    ));
    let json = fs::read_to_string(out.join("s.insert_size_metrics.json")).expect("json");
    assert!(json.contains("NA12878.rep=1"), "{json}");
    let text = fs::read_to_string(out.join("s.insert_size_metrics")).expect("metrics");
    assert!(text.contains("MINIMUM_PCT=0.2"), "{text}");
}

/// The downsample recipe asks for its probability, then writes the BAM
/// the same chain by hand writes.
#[test]
fn the_downsample_recipe_takes_its_probability_from_the_command_line() {
    let config = config_dir("down-config", None);
    let (recipe, hand) = (fresh_dir("down-recipe"), fresh_dir("down-hand"));
    let out = |dir: &Path| dir.join("d.bam").display().to_string();
    let stderr = usage_error(&run_with(
        &["downsample", "tests/data/oxog.bam", "-o", &out(&recipe)],
        &config,
        None,
    ));
    assert!(stderr.contains("recipe downsample needs downsample-sam.probability=VALUE"));
    ok(&run_with(
        &[
            "downsample",
            "tests/data/oxog.bam",
            "-o",
            &out(&recipe),
            "downsample-sam.probability=0.5",
        ],
        &config,
        None,
    ));
    ok(&run_with(
        &[
            "chain",
            "tests/data/oxog.bam",
            "downsample-sam",
            "--strategy",
            "ConstantMemory",
            "--probability",
            "0.5",
            "-o",
            &out(&hand),
        ],
        &config,
        None,
    ));
    same_files(&recipe, &hand);
    assert_eq!(names(&recipe), ["d.bai", "d.bam"]);
}

/// A stale reference in the config file or the variable fails only a chain
/// with a step that reads it; `qc` and `collect` leave it out with a note.
#[test]
fn a_stale_config_reference_fails_only_what_reads_it() {
    let config = config_dir("stale", Some("reference = \"/nowhere/stale.fa\"\n"));
    let dir = fresh_dir("stale-run");
    let prefix = |name: &str| dir.join(name).display().to_string();
    ok(&run_with(
        &["chain", SOURCE, "insert-size", "-o", &prefix("a")],
        &config,
        None,
    ));
    ok(&run_with(
        &[
            "chain",
            "tests/data/markdup.bam",
            "mark-duplicates",
            "-o",
            &prefix("m.bam"),
        ],
        &config,
        None,
    ));
    let stderr = ok(&run_with(
        &["qc", SOURCE, "-o", &prefix("q"), "--preset", "generic"],
        &config,
        None,
    ));
    assert!(
        stderr.contains("note: /nowhere/stale.fa not found (the reference of "),
        "{stderr}"
    );
    // A step that reads it still fails, with the variable's own hint.
    let empty = config_dir("stale-env", None);
    let output = run_with(
        &["chain", SOURCE, "reorder-sam", "-o", &prefix("r.bam")],
        &empty,
        Some("/nowhere/env.fa"),
    );
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(1), "{stderr}");
    assert!(stderr.contains("unset BAMMETRICS_REFERENCE"), "{stderr}");
}

/// A config file or a user recipe that is a FIFO is refused at once.
#[test]
fn a_fifo_config_or_recipe_is_refused_without_a_wait() {
    let config = config_dir("fifo", None);
    let dir = config.join("bammetrics");
    fs::create_dir_all(dir.join("recipes")).expect("recipes");
    for path in [dir.join("config.toml"), dir.join("recipes/pipe.toml")] {
        let status = Command::new("mkfifo").arg(&path).status().expect("mkfifo");
        assert!(status.success());
    }
    let mut child = Command::new(env!("CARGO_BIN_EXE_bammetrics"))
        .arg("config")
        .current_dir(root())
        .env("XDG_CONFIG_HOME", &config)
        .env_remove("BAMMETRICS_REFERENCE")
        .stderr(std::process::Stdio::piped())
        .spawn()
        .expect("spawn");
    let started = std::time::Instant::now();
    let status = loop {
        if let Some(status) = child.try_wait().expect("wait") {
            break status;
        }
        if started.elapsed() > std::time::Duration::from_secs(20) {
            let _ = child.kill();
            let _ = child.wait();
            panic!("bammetrics config waits on a FIFO");
        }
        std::thread::sleep(std::time::Duration::from_millis(50));
    };
    assert_eq!(status.code(), Some(2));
    fs::remove_file(dir.join("config.toml")).expect("remove");
    let listed = String::from_utf8(run_with(&["recipes"], &config, None).stdout).expect("text");
    assert!(!listed.contains("pipe"), "{listed}");
}

/// A plan file, a preset file and a `convert` input that are FIFOs are
/// refused without a wait; an oversized plan file and preset are refused
/// after the cap.
#[test]
fn a_fifo_or_oversized_settings_file_is_refused_without_a_wait() {
    let dir = fresh_dir("fifo-settings");
    let pipe = dir.join("pipe.toml");
    let status = Command::new("mkfifo").arg(&pipe).status().expect("mkfifo");
    assert!(status.success());
    let pipe = pipe.display().to_string();
    let finished = |args: &[&str]| {
        let mut child = Command::new(env!("CARGO_BIN_EXE_bammetrics"))
            .args(args)
            .current_dir(root())
            .env("XDG_CONFIG_HOME", &dir)
            .stderr(std::process::Stdio::piped())
            .spawn()
            .expect("spawn");
        let started = std::time::Instant::now();
        loop {
            if let Some(status) = child.try_wait().expect("wait") {
                let mut stderr = String::new();
                std::io::Read::read_to_string(child.stderr.as_mut().expect("stderr"), &mut stderr)
                    .expect("read");
                return (status.code(), stderr);
            }
            if started.elapsed() > std::time::Duration::from_secs(20) {
                let _ = child.kill();
                let _ = child.wait();
                panic!("{args:?} waits on a FIFO");
            }
            std::thread::sleep(std::time::Duration::from_millis(50));
        }
    };
    let (code, stderr) = finished(&["chain", SOURCE, "--plan", &pipe]);
    assert_eq!(code, Some(1), "{stderr}");
    assert!(stderr.contains("not a regular file"), "{stderr}");
    let (code, stderr) = finished(&["convert", &pipe]);
    assert_eq!(code, Some(1), "{stderr}");
    assert!(stderr.contains("not a regular file"), "{stderr}");
    let (code, stderr) = finished(&["check", "tests/data/picard", "--preset", &pipe]);
    assert_ne!(code, Some(0), "{stderr}");
    // Over the cap: a plan file over 1 MiB, a preset over 1 MiB.
    let big = dir.join("big.toml");
    fs::write(&big, vec![b'#'; (1 << 20) + 10]).expect("big");
    let big = big.display().to_string();
    let (code, stderr) = finished(&["chain", SOURCE, "--plan", &big]);
    assert_eq!(code, Some(2), "{stderr}");
    assert!(stderr.contains("larger than 1 MiB"), "{stderr}");
    let (code, stderr) = finished(&["check", "tests/data/picard", "--preset", &big]);
    assert_eq!(code, Some(1), "{stderr}");
    assert!(stderr.contains("larger than 1 MiB"), "{stderr}");
}

/// One broken user recipe is listed with its reason; the rest still are.
#[test]
fn a_broken_user_recipe_does_not_hide_the_others() {
    let config = config_dir("broken", None);
    let recipes = config.join("bammetrics/recipes");
    fs::create_dir_all(&recipes).expect("recipes");
    fs::write(
        recipes.join("bad.toml"),
        "[recipe]\ndescription = \"bad\"\n[[step]]\nverb = \"insert-sise\"\n",
    )
    .expect("bad");
    fs::write(
        recipes.join("sort-sam.toml"),
        "[recipe]\ndescription = \"mine\"\n[[step]]\nverb = \"insert-size\"\n",
    )
    .expect("shadowed");
    let output = run_with(&["recipes"], &config, None);
    let listed = String::from_utf8(output.stdout).expect("text");
    assert_eq!(output.status.code(), Some(0), "{listed}");
    assert!(listed.contains("prep "), "{listed}");
    assert!(
        listed.contains("bad         (yours) not usable: "),
        "{listed}"
    );
    assert!(
        listed.contains("(yours; bammetrics sort-sam runs the verb"),
        "{listed}"
    );
    let help =
        String::from_utf8(run_with(&["prep", "--help"], &config, None).stdout).expect("text");
    assert!(help.starts_with("bammetrics prep: fix mates"), "{help}");
    assert!(
        help.contains("   3  sort-sam --sort-order=coordinate\n"),
        "{help}"
    );
}

/// `write -o FILE` and `split-sam-by-library -o DIR` in last place keep
/// their `-o`; `-o r.SAM` is refused.
#[test]
fn the_last_writer_keeps_its_output() {
    let config = config_dir("writers", None);
    let dir = fresh_dir("writers-run");
    let x = dir.join("x.bam").display().to_string();
    let p = dir.join("p").display().to_string();
    ok(&run_with(
        &[
            "chain",
            "tests/data/oxog.bam",
            "-o",
            &p,
            "mark-duplicates",
            "write",
            "-o",
            &x,
        ],
        &config,
        None,
    ));
    assert_eq!(names(&dir), ["p.marked.duplication_metrics", "x.bam"]);
    let split = dir.join("split").display().to_string();
    ok(&run_with(
        &[
            "chain",
            "tests/data/oxog.bam",
            "split-sam-by-library",
            "-o",
            &split,
        ],
        &config,
        None,
    ));
    assert_eq!(names(&dir.join("split")), ["L1.bam", "L2.bam"]);
    let sam = dir.join("s.SAM").display().to_string();
    let stderr = usage_error(&run_with(
        &[
            "chain",
            "tests/data/markdup.bam",
            "mark-duplicates",
            "-o",
            &sam,
        ],
        &config,
        None,
    ));
    assert!(
        stderr.contains("writes SAM text only for a name ending in .sam"),
        "{stderr}"
    );
    assert!(!dir.join("s.SAM").exists());
}

/// The binary in `dir`, with no config file and no `BAMMETRICS_REFERENCE`.
fn run_in(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_bammetrics"))
        .args(args)
        .current_dir(dir)
        .env("XDG_CONFIG_HOME", dir.join("no-config"))
        .env_remove("BAMMETRICS_REFERENCE")
        .output()
        .expect("run bammetrics")
}

fn markdup() -> String {
    root().join("tests/data/markdup.bam").display().to_string()
}

/// Without `-o`, the metrics files go beside the BAM of a `write` step
/// (`write -o d/out.bam` gives the prefix `d/out`) in the bare, `+` and
/// plan-file forms, and nothing lands in the current directory.
#[test]
fn without_o_the_metrics_follow_the_write_step() {
    let source = markdup();
    let plan_text = format!(
        "[chain]\nsource = \"{source}\"\n\n[[step]]\nverb = \"mark-duplicates\"\n\n\
         [[step]]\nverb = \"insert-size\"\n\n[[step]]\nverb = \"write\"\noutput = \"d/out.bam\"\n"
    );
    let forms: [(&str, Vec<&str>); 3] = [
        (
            "write-bare",
            vec![
                "chain",
                &source,
                "mark-duplicates",
                "insert-size",
                "write",
                "-o",
                "d/out.bam",
            ],
        ),
        (
            "write-plus",
            vec![
                "chain",
                &source,
                "+",
                "mark-duplicates",
                "+",
                "insert-size",
                "+",
                "write",
                "d/out.bam",
            ],
        ),
        ("write-plan", vec!["chain", "--plan", "plan.toml"]),
    ];
    let mut dirs = Vec::new();
    for (name, args) in forms {
        let dir = fresh_dir(name);
        fs::write(dir.join("plan.toml"), &plan_text).expect("plan file");
        let stderr = ok(&run_in(&dir, &args));
        assert!(
            stderr.contains("no -o, files go to d/out.*, beside the BAM of the write step"),
            "{name}: {stderr}"
        );
        assert_eq!(names(&dir), ["d", "plan.toml"], "{name}");
        assert_eq!(
            names(&dir.join("d")),
            [
                "out.bam",
                "out.insert_size_metrics",
                "out.marked.duplication_metrics"
            ],
            "{name}"
        );
        dirs.push(dir.join("d"));
    }
    same_files(&dirs[0], &dirs[1]);
    same_files(&dirs[0], &dirs[2]);
}

/// Without `-o` and without a `write` path, a split step's `-o DIR` names
/// the prefix: `DIR/<source name>`. A chain `-o` still wins.
#[test]
fn without_o_the_metrics_follow_the_split_directory_and_o_wins() {
    let source = markdup();
    let dir = fresh_dir("split-prefix");
    let stderr = ok(&run_in(
        &dir,
        &[
            "chain",
            &source,
            "insert-size",
            "split-sam-by-library",
            "-o",
            "s1",
        ],
    ));
    assert!(
        stderr.contains("no -o, files go to s1/markdup.*, in the directory of the split step"),
        "{stderr}"
    );
    assert_eq!(names(&dir), ["s1"]);
    assert_eq!(
        names(&dir.join("s1")),
        ["lib1.bam", "lib2.bam", "markdup.insert_size_metrics"]
    );
    let plus = fresh_dir("split-prefix-plus");
    ok(&run_in(
        &plus,
        &[
            "chain",
            &source,
            "+",
            "insert-size",
            "+",
            "split-sam-by-library",
            "-o",
            "s1",
        ],
    ));
    same_files(&dir.join("s1"), &plus.join("s1"));
    // An explicit -o names the metrics; the write step keeps its BAM.
    let given = fresh_dir("write-prefix-given");
    let stderr = ok(&run_in(
        &given,
        &[
            "chain",
            &source,
            "-o",
            "p/x",
            "+",
            "mark-duplicates",
            "+",
            "insert-size",
            "+",
            "write",
            "d/out.bam",
        ],
    ));
    assert!(!stderr.contains("no -o"), "{stderr}");
    assert_eq!(names(&given.join("d")), ["out.bam"]);
    assert_eq!(
        names(&given.join("p")),
        ["x.insert_size_metrics", "x.marked.duplication_metrics"]
    );
}

/// `--dry-run` after the last step of the `+` form is the chain's: the plan
/// prints and nothing is written. Another chain option there keeps its
/// error.
#[test]
fn dry_run_after_the_last_plus_step_prints_the_plan() {
    let source = markdup();
    let dir = fresh_dir("dry-run-last");
    let output = run_in(
        &dir,
        &[
            "chain",
            &source,
            "+",
            "quality-yield",
            "+",
            "write",
            "x.bam",
            "--index",
            "--dry-run",
        ],
    );
    ok(&output);
    let stdout = String::from_utf8_lossy(&output.stdout);
    assert!(stdout.starts_with("chain plan for "), "{stdout}");
    assert!(
        stdout.contains("prefix    x (from the write step's path, no -o)"),
        "{stdout}"
    );
    assert!(stdout.contains("nothing ran: this is a plan"), "{stdout}");
    assert!(names(&dir).is_empty(), "{:?}", names(&dir));
    let stderr = usage_error(&run_in(
        &dir,
        &["chain", &source, "+", "insert-size", "--also", "json"],
    ));
    assert!(stderr.contains("--also belongs to the chain"), "{stderr}");
}
