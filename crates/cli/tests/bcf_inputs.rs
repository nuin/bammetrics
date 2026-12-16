//! Wave W20: a BCF as the input of the VCF tools and the source of a chain.
//! A chain from a BCF writes the bytes the tool writes on its own (chained
//! equals staged), `-o r.bcf` included; the side record of each record
//! (stored floats, uncapped `GQ`) reaches the tools that compute on it; a
//! tool Picard runs with `VCFCodec` alone fails on a BCF.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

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
        "bammetrics-bcf-inputs-{}-{name}",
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

fn ok(run: &Output) {
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
}

fn read(path: &Path) -> Vec<u8> {
    fs::read(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// The record lines of a VCF or BCF, as bammetrics reads them.
fn records(path: &Path) -> Vec<String> {
    let mut lines = bammetrics_core::vcf::VcfLines::open(path).expect("opens");
    let mut out = Vec::new();
    let mut line = String::new();
    while lines.next_line(&mut line).expect("reads") {
        out.push(line.clone());
    }
    out
}

/// `chain X.bcf + make-sites-only-vcf + write s.bcf` writes the bytes of
/// `MakeSitesOnlyVcf I=X.bcf O=s.bcf`, and so does the short form with
/// `-o r.bcf`; the floats are the ones the BCF stores.
#[test]
fn sites_only_bcf_chained_equals_staged() {
    let dir = fresh_dir("sites");
    for name in ["calls", "ifloat", "u", "edge"] {
        let source = format!("tests/data/bcf/{name}.bcf");
        let staged = dir.join(format!("{name}.staged.bcf"));
        ok(&bammetrics(&[
            "MakeSitesOnlyVcf",
            &format!("I={source}"),
            &format!("O={}", staged.display()),
        ]));
        let chained = dir.join(format!("{name}.chained.bcf"));
        ok(&bammetrics(&[
            "chain",
            &source,
            "+",
            "make-sites-only-vcf",
            "+",
            "write",
            &chained.display().to_string(),
        ]));
        assert_eq!(read(&chained), read(&staged), "{name}: + write");
        let short = dir.join(format!("{name}.short.bcf"));
        ok(&bammetrics(&[
            "chain",
            &source,
            "make-sites-only-vcf",
            "-o",
            &short.display().to_string(),
        ]));
        assert_eq!(read(&short), read(&staged), "{name}: -o r.bcf");
        // The same records as the VCF the tool writes from the BCF (`edge`
        // holds a string the VCF text prints as `?`, ISO-8859-1).
        if name == "edge" {
            continue;
        }
        let text = dir.join(format!("{name}.vcf"));
        ok(&bammetrics(&[
            "MakeSitesOnlyVcf",
            &format!("I={source}"),
            &format!("O={}", text.display()),
        ]));
        assert_eq!(records(&staged), records(&text), "{name}: records");
    }
    fs::remove_dir_all(dir).expect("clean");
}

/// FilterVcf reads `QD=1.9999999` as the stored float 1.99999988, under
/// `MIN_QD=2`, chained and staged; the printed `QD=2.00` would pass.
#[test]
fn filter_vcf_reads_the_stored_float() {
    let dir = fresh_dir("filter");
    let staged = dir.join("staged.vcf");
    ok(&bammetrics(&[
        "FilterVcf",
        "I=tests/data/bcf/qd.bcf",
        "MIN_QD=2",
        &format!("O={}", staged.display()),
    ]));
    let chained = dir.join("chained.vcf");
    ok(&bammetrics(&[
        "chain",
        "tests/data/bcf/qd.bcf",
        "+",
        "filter-vcf",
        "--min-qd",
        "2",
        "+",
        "write",
        &chained.display().to_string(),
    ]));
    let staged_records = records(&staged);
    assert_eq!(records(&chained), staged_records);
    assert!(
        staged_records
            .iter()
            .any(|r| r.split('\t').nth(6).is_some_and(|f| f.contains("LowQD"))),
        "{staged_records:?}"
    );
    fs::remove_dir_all(dir).expect("clean");
}

/// RenameSampleInVcf on a BCF: htsjdk's decoded genotype keeps the BCF's
/// name, so the renamed sample is written missing, chained and staged.
#[test]
fn rename_sample_of_a_bcf_writes_missing_genotypes() {
    let dir = fresh_dir("rename");
    let staged = dir.join("staged.vcf");
    ok(&bammetrics(&[
        "RenameSampleInVcf",
        "I=tests/data/bcf/truth.bcf",
        "NEW_SAMPLE_NAME=X",
        &format!("O={}", staged.display()),
    ]));
    let chained = dir.join("chained.vcf");
    ok(&bammetrics(&[
        "chain",
        "tests/data/bcf/truth.bcf",
        "+",
        "rename-sample-in-vcf",
        "--new-sample-name",
        "X",
        "+",
        "write",
        &chained.display().to_string(),
    ]));
    let lines = records(&staged);
    assert_eq!(records(&chained), lines);
    assert!(
        lines.iter().all(|r| r
            .split('\t')
            .nth(9)
            .is_some_and(|s| s.starts_with("./.") || s.starts_with('.'))),
        "{lines:?}"
    );
    fs::remove_dir_all(dir).expect("clean");
}

/// MakeVcfSampleNameMap reads every input with `VCFCodec` in Picard: a BCF
/// has no `#CHROM` line to it. Exit 1, no file.
#[test]
fn make_vcf_sample_name_map_fails_on_a_bcf() {
    let dir = fresh_dir("map");
    let out = dir.join("map.txt");
    let run = bammetrics(&[
        "MakeVcfSampleNameMap",
        "INPUT=tests/data/bcf/truth.bcf",
        &format!("OUTPUT={}", out.display()),
    ]);
    assert_eq!(run.status.code(), Some(1), "{run:?}");
    let stderr = String::from_utf8_lossy(&run.stderr);
    assert!(
        stderr.contains("Failed to create reader from file://"),
        "{stderr}"
    );
    assert!(
        stderr.contains("We never saw the required CHROM header line"),
        "{stderr}"
    );
    assert!(listing(&dir).is_empty());
    fs::remove_dir_all(dir).expect("clean");
}

/// Each VCF tool that refused a `.bcf` name before wave W20 reads one.
#[test]
fn every_vcf_tool_reads_a_bcf() {
    let dir = fresh_dir("tools");
    let o = |name: &str| format!("O={}", dir.join(name).display());
    let runs: Vec<Vec<String>> = vec![
        vec![
            "SortVcf".into(),
            "I=tests/data/bcf/ooo.bcf".into(),
            o("sort.vcf"),
        ],
        vec![
            "MergeVcfs".into(),
            "I=tests/data/bcf/calls.bcf".into(),
            o("merge.vcf"),
        ],
        vec![
            "GatherVcfs".into(),
            "I=tests/data/bcf/calls.bcf".into(),
            o("gather.vcf"),
        ],
        vec![
            "FixVcfHeader".into(),
            "I=tests/data/bcf/calls.bcf".into(),
            o("fix.vcf"),
        ],
        vec![
            "UpdateVcfSequenceDictionary".into(),
            "I=tests/data/bcf/calls.bcf".into(),
            "SD=tests/data/bcf/calls.bcf".into(),
            o("update.vcf"),
        ],
        vec![
            "SplitVcfs".into(),
            "I=tests/data/bcf/types.bcf".into(),
            format!("SNP_OUTPUT={}", dir.join("snp.vcf").display()),
            format!("INDEL_OUTPUT={}", dir.join("indel.vcf").display()),
            "STRICT=false".into(),
        ],
        vec![
            "VcfToIntervalList".into(),
            "I=tests/data/bcf/calls.bcf".into(),
            o("calls.interval_list"),
        ],
    ];
    for args in &runs {
        let args: Vec<&str> = args.iter().map(String::as_str).collect();
        ok(&bammetrics(&args));
    }
    // The records of a BCF sorted equal the records of its VCF sorted.
    let from_vcf = dir.join("sort_text.vcf");
    ok(&bammetrics(&[
        "SortVcf",
        "I=tests/data/bcf/ooo.pk.vcf",
        &format!("O={}", from_vcf.display()),
    ]));
    assert_eq!(records(&dir.join("sort.vcf")), records(&from_vcf));
    fs::remove_dir_all(dir).expect("clean");
}

/// The stored values of each record of a BCF by its `ID`: the `QUAL`
/// bits and each `Float` value's bits, `INFO` by key and `FORMAT` by key
/// and sample name.
fn stored(path: &Path) -> std::collections::BTreeMap<String, Vec<(String, Vec<u32>)>> {
    let mut reader = bammetrics_core::bcf::BcfReader::open(path).expect("opens");
    let samples = reader.header().samples().to_vec();
    let mut out = std::collections::BTreeMap::new();
    let (mut line, mut side) = (String::new(), None);
    while reader.next_line(&mut line, &mut side).expect("reads") {
        let side = side.as_ref().expect("a side record");
        let bits = |values: &[f32]| values.iter().map(|f| f.to_bits()).collect::<Vec<_>>();
        let mut values = vec![("QUAL".to_owned(), side.qual.into_iter().collect())];
        for (key, floats) in &side.info_floats {
            values.push((format!("INFO/{key}"), bits(floats)));
        }
        for (key, sample, floats) in &side.format_floats {
            values.push((format!("{}/{key}", samples[*sample]), bits(floats)));
        }
        values.sort();
        let fields: Vec<&str> = line.split('\t').collect();
        let id = if fields[2] == "." {
            format!("{}:{}:{}", fields[0], fields[1], fields[4])
        } else {
            fields[2].to_owned()
        };
        assert!(out.insert(id, values).is_none(), "one record per key");
    }
    out
}

/// A BCF of `vcf` as bammetrics writes one: each float the `f32` of its
/// text.
fn bcf_of(vcf: &str, bcf: &Path) {
    ok(&bammetrics(&[
        "GatherVcfs",
        &format!("I={vcf}"),
        &format!("O={}", bcf.display()),
    ]));
}

/// SortVcf, MergeVcfs and LiftoverVcf write a `.bcf` OUTPUT with the
/// floats the input BCF stores (`QD` 1.99999988, which prints `2.00`;
/// `QUAL` 12.345, which prints `12.35`), as Picard's `VariantContext`
/// keeps them, through the sort's spill files too. Past
/// `MAX_RECORDS_IN_RAM` Picard's sort writes each record as VCF text and
/// reads it back: the floats are then the printed ones.
#[test]
fn sort_merge_and_liftover_keep_the_stored_floats_in_a_bcf() {
    let dir = fresh_dir("floats");
    let qd = Path::new("tests/data/bcf/qd.bcf");
    let input = stored(&root().join(qd));
    let two = 2.0f32.to_bits();
    assert!(
        input
            .values()
            .flatten()
            .any(|(k, v)| k == "INFO/QD" && v[0] != two),
        "{input:?}"
    );
    for (name, args) in [
        ("sort", vec!["SortVcf", "I=tests/data/bcf/qd.bcf"]),
        ("merge", vec!["MergeVcfs", "I=tests/data/bcf/qd.bcf"]),
    ] {
        let out = dir.join(format!("{name}.bcf"));
        let mut args = args.clone();
        let o = format!("O={}", out.display());
        args.push(&o);
        ok(&bammetrics(&args));
        assert_eq!(stored(&out), input, "{name}");
    }
    // Spilled by bammetrics (one record a run) but held by Picard.
    let held = dir.join("held.bcf");
    ok(&bammetrics(&[
        "SortVcf",
        "I=tests/data/bcf/qd.bcf",
        "MAX_RECORDS_IN_RAM=2",
        &format!("O={}", held.display()),
    ]));
    assert_eq!(stored(&held), input, "held");
    let spilled = dir.join("spilled.bcf");
    ok(&bammetrics(&[
        "SortVcf",
        "I=tests/data/bcf/qd.bcf",
        "MAX_RECORDS_IN_RAM=1",
        &format!("O={}", spilled.display()),
    ]));
    let printed = stored(&spilled);
    assert!(
        printed
            .values()
            .flatten()
            .all(|(k, v)| k != "INFO/QD" || v[0] == two),
        "{printed:?}"
    );
    // The chain's sort step keeps them too.
    let chained = dir.join("chained.bcf");
    ok(&bammetrics(&[
        "chain",
        "tests/data/bcf/qd.bcf",
        "sort-vcf",
        "-o",
        &chained.display().to_string(),
    ]));
    assert_eq!(stored(&chained), input, "chained sort");

    // The sites alone: htsjdk cannot read back the genotypes of this
    // file once it is a BCF (an empty `GT`).
    let text = fs::read_to_string(root().join("tests/data/liftover/calls.vcf")).expect("fixture");
    let sites: String = text
        .lines()
        .map(|l| {
            if l.starts_with("##") {
                format!("{l}\n")
            } else {
                format!("{}\n", l.split('\t').take(8).collect::<Vec<_>>().join("\t"))
            }
        })
        .collect();
    let sites_vcf = dir.join("sites.vcf");
    fs::write(&sites_vcf, sites).expect("sites");
    let source = dir.join("calls.bcf");
    bcf_of(&sites_vcf.display().to_string(), &source);
    let input = stored(&source);
    assert_eq!(
        input["snp_lowqual"][0],
        ("QUAL".to_owned(), vec![12.345f32.to_bits()])
    );
    for sort in ["false", "true"] {
        let (lifted, rejected) = (dir.join("l.bcf"), dir.join("r.bcf"));
        ok(&bammetrics(&[
            "LiftoverVcf",
            &format!("I={}", source.display()),
            &format!("O={}", lifted.display()),
            &format!("REJECT={}", rejected.display()),
            "C=tests/data/liftover/chain.txt",
            "R=tests/data/liftover/tgt.fa",
            &format!("DISABLE_SORT={sort}"),
        ]));
        let mut out = stored(&lifted);
        assert!(!out.is_empty(), "lifted records");
        out.extend(stored(&rejected));
        for (id, values) in &out {
            let qual = |v: &Vec<(String, Vec<u32>)>| v[0].clone();
            assert_eq!(qual(values), qual(&input[id]), "DISABLE_SORT={sort}: {id}");
        }
        fs::remove_file(lifted).expect("clean");
        fs::remove_file(rejected).expect("clean");
    }
    fs::remove_dir_all(dir).expect("clean");
}

/// CombineGenotypingArrayVcfs writes a `.bcf` with each input's stored
/// `FORMAT` floats (`BAF` 0.0419, which prints `0.042`) in the column its
/// sample takes, and `AF` as the `float` of `AC / AN`, which Picard's
/// `calculateChromosomeCounts` holds as a `Double`.
#[test]
fn combine_keeps_the_stored_floats_in_a_bcf() {
    let dir = fresh_dir("combine");
    // The SNPs alone: Picard's BCF writer fails on a later input's allele
    // of more than one base in a biallelic record.
    let snps = |name: &str| -> PathBuf {
        let text = fs::read_to_string(root().join(format!("tests/data/vcf_combine/{name}.vcf")))
            .expect("fixture");
        let kept: String = text
            .lines()
            .filter(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                l.starts_with('#') || (f[3].len() == 1 && f[4].len() == 1)
            })
            .map(|l| format!("{l}\n"))
            .collect();
        let path = dir.join(format!("{name}.vcf"));
        fs::write(&path, kept).expect("snps");
        path
    };
    let (a, b) = (dir.join("well_0.bcf"), dir.join("well_1.bcf"));
    bcf_of(&snps("well_0").display().to_string(), &a);
    bcf_of(&snps("well_1").display().to_string(), &b);
    let out = dir.join("c.bcf");
    ok(&bammetrics(&[
        "CombineGenotypingArrayVcfs",
        &format!("I={}", a.display()),
        &format!("I={}", b.display()),
        &format!("O={}", out.display()),
    ]));
    let combined = stored(&out);
    let mut inputs = stored(&a);
    for (id, values) in stored(&b) {
        inputs.entry(id).or_default().extend(values);
    }
    let baf = 0.0419f32.to_bits();
    let mut seen = false;
    for (id, values) in &combined {
        for (key, bits) in values {
            if key.starts_with("INFO/") || key == "QUAL" {
                continue;
            }
            let given = inputs[id].iter().find(|(k, _)| k == key);
            assert_eq!(Some(bits), given.map(|(_, b)| b), "{id} {key}");
            seen |= bits.contains(&baf);
        }
    }
    assert!(seen, "a BAF that prints otherwise: {combined:?}");
    // `AF` of each record against `AC` and `AN` of its line.
    let mut reader = bammetrics_core::bcf::BcfReader::open(&out).expect("opens");
    let (mut line, mut side) = (String::new(), None);
    let mut thirds = 0;
    while reader.next_line(&mut line, &mut side).expect("reads") {
        let info = line.split('\t').nth(7).expect("INFO");
        let get = |key: &str| {
            info.split(';')
                .find_map(|e| e.strip_prefix(&format!("{key}=")))
                .map(str::to_owned)
        };
        let (Some(ac), Some(an)) = (get("AC"), get("AN")) else {
            continue;
        };
        let an: f64 = an.parse().expect("AN");
        let expected: Vec<f32> = ac
            .split(',')
            .map(|c| (c.parse::<f64>().expect("AC") / an) as f32)
            .collect();
        let af = side.as_ref().expect("side").float("AF", None, 0);
        assert_eq!(af.map(f32::to_bits), Some(expected[0].to_bits()), "{line}");
        thirds += usize::from(an == 3.0 || an == 6.0);
    }
    assert!(thirds > 0, "an AN whose AF prints otherwise");
    fs::remove_dir_all(dir).expect("clean");
}

/// `chain X.bcf + rename-sample-in-vcf + write r.bcf` writes the bytes the
/// staged tool writes into a BCF: Picard's missing genotype under the
/// decoded genotype's keys (`GT`, `DP`, `GQ` all missing), not the `GT`
/// alone of the line the rename hands on.
#[test]
fn rename_sample_bcf_to_bcf_chained_equals_staged() {
    let dir = fresh_dir("rename-bcf");
    let staged = dir.join("staged.bcf");
    ok(&bammetrics(&[
        "RenameSampleInVcf",
        "I=tests/data/bcf/truth.bcf",
        "NEW_SAMPLE_NAME=X",
        &format!("O={}", staged.display()),
    ]));
    let chained = dir.join("chained.bcf");
    ok(&bammetrics(&[
        "chain",
        "tests/data/bcf/truth.bcf",
        "+",
        "rename-sample-in-vcf",
        "--new-sample-name",
        "X",
        "+",
        "write",
        &chained.display().to_string(),
    ]));
    assert_eq!(read(&chained), read(&staged), "+ write");
    let short = dir.join("short.bcf");
    ok(&bammetrics(&[
        "chain",
        "tests/data/bcf/truth.bcf",
        "rename-sample-in-vcf",
        "--new-sample-name",
        "X",
        "-o",
        &short.display().to_string(),
    ]));
    assert_eq!(read(&short), read(&staged), "-o r.bcf");
    fs::remove_dir_all(dir).expect("clean");
}

/// The lines of a metrics file after its `#` header lines.
fn metrics_body(path: &Path) -> String {
    fs::read_to_string(path)
        .expect("metrics file")
        .lines()
        .filter(|line| !line.starts_with('#'))
        .collect::<Vec<_>>()
        .join("\n")
}

/// `MIN_GQ=110` reads the `GQ` a BCF stores (120), which its line prints
/// as 99: `FindMendelianViolations` and `GenotypeConcordance` on the BCF,
/// staged and as chain taps, count what they count on the VCF text. A
/// BCF writer of htsjdk or bammetrics stores at most 99, so the test sets
/// the stored bytes ([`raise_stored_gq`]).
#[test]
fn min_gq_reads_the_stored_gq_of_a_bcf() {
    let dir = fresh_dir("high_gq");
    let text = fs::read_to_string(root().join("tests/data/mendelian/trio.vcf")).expect("trio");
    let high: String = text
        .lines()
        // GenotypeConcordance fails on a haploid call.
        .filter(|line| {
            line.starts_with('#')
                || line.split('\t').skip(9).all(|sample| {
                    let gt = sample.split(':').next().unwrap_or_default();
                    gt.contains('/') || gt.contains('|')
                })
        })
        .map(|line| {
            if line.starts_with('#') {
                line.to_string()
            } else {
                // INFO dropped: `AF` on a record with no ALT fails a BCF.
                let mut fields: Vec<&str> = line.split('\t').collect();
                fields[7] = ".";
                let gq = fields[8].split(':').position(|k| k == "GQ");
                let samples: Vec<String> = fields[9..]
                    .iter()
                    .map(|sample| {
                        let mut values: Vec<&str> = sample.split(':').collect();
                        if let Some(v) = gq.and_then(|g| values.get_mut(g))
                            && *v != "."
                        {
                            *v = "120";
                        }
                        values.join(":")
                    })
                    .collect();
                fields.truncate(9);
                let mut line = fields.join("\t");
                for sample in samples {
                    line.push('\t');
                    line.push_str(&sample);
                }
                line
            }
        })
        .map(|line| line + "\n")
        .collect();
    let vcf = dir.join("high.vcf");
    fs::write(&vcf, high).expect("write");
    let vcf = vcf.display().to_string();
    let bcf = dir.join("high.bcf");
    bcf_of(&vcf, &bcf);
    raise_stored_gq(&bcf, 120);
    let bcf = bcf.display().to_string();
    let d = |name: &str| dir.join(name).display().to_string();
    let ped = "tests/data/mendelian/families.ped";

    let mendel = |input: &str, name: &str| {
        let out = d(name);
        ok(&bammetrics(&[
            "find-mendelian-violations",
            input,
            "--trios",
            ped,
            "--min-gq",
            "110",
            "-o",
            &out,
        ]));
        metrics_body(Path::new(&out))
    };
    let on_text = mendel(&vcf, "text.txt");
    assert_ne!(
        on_text,
        mendel("tests/data/mendelian/trio.vcf", "gq40.txt"),
        "GQ 120 passes MIN_GQ=110, GQ 40 does not"
    );
    assert_eq!(mendel(&bcf, "bcf.txt"), on_text, "staged BCF");
    let prefix = d("m");
    ok(&bammetrics(&[
        "chain",
        &bcf,
        "-q",
        "-o",
        &prefix,
        "+",
        "find-mendelian-violations",
        "--trios",
        ped,
        "--min-gq",
        "110",
    ]));
    let chained = fs::read_dir(&dir)
        .expect("dir")
        .map(|e| e.expect("entry").path())
        .find(|p| {
            p.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n.starts_with("m.") && n.contains("mendelian"))
        })
        .expect("chained mendelian metrics");
    assert_eq!(metrics_body(&chained), on_text, "chained BCF");

    let concordance = |args: &[&str], prefix: &str| {
        ok(&bammetrics(args));
        let summary = format!("{prefix}.genotype_concordance_summary_metrics");
        metrics_body(Path::new(&summary))
    };
    let common = [
        "--truth-vcf",
        vcf.as_str(),
        "--truth-sample",
        "kid",
        "--call-sample",
        "kid",
        "--min-gq",
        "110",
    ];
    let staged = |call: &str, prefix: &str| {
        let mut args = vec!["genotype-concordance", "--call-vcf", call];
        args.extend(common);
        args.extend(["-o", prefix]);
        concordance(&args, prefix)
    };
    let on_text = staged(&vcf, &d("gt"));
    assert_eq!(staged(&bcf, &d("gb")), on_text, "staged BCF");
    let prefix = d("gc");
    let mut args = vec!["chain", bcf.as_str(), "-q", "-o", &prefix, "+"];
    args.push("genotype-concordance");
    args.extend(common);
    assert_eq!(concordance(&args, &prefix), on_text, "chained BCF");
    fs::remove_dir_all(dir).expect("clean");
}

/// Set to `gq` every `GQ` of 99 the BCF at `path` stores. The `GQ` key
/// is its index in the string dictionary (`PASS`, then each `FILTER`,
/// `INFO` and `FORMAT` ID in header order); each genotype field is walked
/// as `BCF2Codec` reads it.
fn raise_stored_gq(path: &Path, gq: u8) {
    let mut bytes = fs::read(path).expect("bcf");
    let int =
        |b: &[u8], at: usize| u32::from_le_bytes(b[at..at + 4].try_into().expect("4")) as usize;
    let header_len = int(&bytes, 5);
    let text = String::from_utf8_lossy(&bytes[9..9 + header_len]).into_owned();
    let mut dictionary = vec!["PASS".to_string()];
    for line in text.lines() {
        for kind in ["##FILTER=<ID=", "##INFO=<ID=", "##FORMAT=<ID="] {
            if let Some(rest) = line.strip_prefix(kind) {
                let id = rest
                    .split([',', '>'])
                    .next()
                    .unwrap_or_default()
                    .to_string();
                if !dictionary.contains(&id) {
                    dictionary.push(id);
                }
            }
        }
    }
    let gq_key = dictionary.iter().position(|k| k == "GQ").expect("GQ") as u8;
    let mut at = 9 + header_len;
    let mut raised = 0;
    while at < bytes.len() {
        let (shared, indiv) = (int(&bytes, at), int(&bytes, at + 4));
        let site = at + 8;
        let samples = int(&bytes, site + 20) & 0xFF_FFFF;
        let formats = bytes[site + 23] as usize;
        let mut i = site + shared;
        for _ in 0..formats {
            assert_eq!(bytes[i], 0x11, "an INT8 key");
            let key = bytes[i + 1];
            let mut count = (bytes[i + 2] >> 4) as usize;
            let kind = bytes[i + 2] & 0x0F;
            i += 3;
            if count == 15 {
                assert_eq!(bytes[i], 0x11, "an INT8 count");
                count = bytes[i + 1] as usize;
                i += 2;
            }
            let width = match kind {
                1 | 7 => 1,
                2 => 2,
                _ => 4,
            };
            let size = count * width * samples;
            if key == gq_key && kind == 1 {
                for v in &mut bytes[i..i + size] {
                    if *v == 99 {
                        *v = gq;
                        raised += 1;
                    }
                }
            }
            i += size;
        }
        at = site + shared + indiv;
    }
    assert!(raised > 0, "no GQ of 99 in {}", path.display());
    fs::write(path, bytes).expect("write bcf");
}
