//! CalculateFingerprintMetrics against Picard 3.5.0 on the committed
//! fixtures. Picard orders the rows by a hash of each input's file URI and
//! prints the URI, so every run reads its inputs from [`FIXED`], where the
//! Picard runs of `picard/` read them; each `picard/NAME.txt` is Picard's
//! file from its `## METRICS CLASS` line on.

use std::path::{Path, PathBuf};

use super::*;
use crate::fingerprint::BlockOrder;
use crate::fingerprint::Probs;
use crate::picard_math::set_log_likelihoods;

/// The directory the Picard runs read their inputs from.
const FIXED: &str = "/tmp/bammetrics-calculate-fingerprint";

const HEAD: &str = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100000>\n##FORMAT=<ID=GT,\
                    Number=1,Type=String,Description=\"Genotype\">\n##FORMAT=<ID=PL,Number=G,\
                    Type=Integer,Description=\"PL\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\t\
                    INFO\tFORMAT\tP0\n";

/// The text of the inputs the tests write themselves (the Picard runs read
/// the same bytes).
fn written(name: &str) -> Option<String> {
    let map_head = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100000\n#CHROMOSOME\tPOSITION\tNAME\t\
                    MAJOR_ALLELE\tMINOR_ALLELE\tMAF\tANCHOR_SNP\tPANELS\n";
    Some(match name {
        "one_het.vcf" => format!("{HEAD}chr1\t2427\trs1\tT\tA\t50\tPASS\t.\tGT:PL\t0/1:30,0,30\n"),
        "one_hom.vcf" => format!("{HEAD}chr1\t10529\trs2\tA\tG\t50\tPASS\t.\tGT:PL\t1/1:40,20,0\n"),
        "two.vcf" => format!(
            "{HEAD}chr1\t2427\trs1\tT\tA\t50\tPASS\t.\tGT:PL\t0/1:30,0,30\nchr1\t35797\trs12\tC\t\
             T\t50\tPASS\t.\tGT:PL\t1/1:50,10,0\n"
        ),
        "maf0_all.haplotype_map.txt" => "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100000\t\
             M5:45cf6d7380b910e1541ebad795fe3e49\n#CHROMOSOME\tPOSITION\tNAME\tMAJOR_ALLELE\t\
             MINOR_ALLELE\tMAF\tANCHOR_SNP\tPANELS\nchr1\t2427\tmf0\tT\tA\t0.0\nchr1\t10529\t\
             mf1\tA\tC\t0.0\n"
            .to_owned(),
        "het60.haplotype_map.txt" => {
            let mut text = map_head.to_owned();
            for i in 0..60 {
                text.push_str(&format!("chr1\t{}\ts{i}\tA\tC\t0.01\n", 1000 + 1000 * i));
            }
            text
        }
        "het60.vcf" => {
            let mut text = HEAD.to_owned();
            for i in 0..60 {
                text.push_str(&format!(
                    "chr1\t{}\ts{i}\tA\tC\t50\tPASS\t.\tGT:PL\t0/1:50,0,50\n",
                    1000 + 1000 * i
                ));
            }
            text
        }
        _ => return None,
    })
}

/// `name` under [`FIXED`]: a committed fixture copied there, or a file
/// [`written`]; under a name of this process, renamed into place, so
/// parallel tests never see half a file.
fn fixed(name: &str) -> PathBuf {
    let path = Path::new(FIXED).join(name);
    let bytes = match written(name) {
        Some(text) => text.into_bytes(),
        None => std::fs::read(
            Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("../../tests/data/fingerprint")
                .join(name),
        )
        .unwrap(),
    };
    if std::fs::read(&path).is_ok_and(|held| held == bytes) {
        return path;
    }
    std::fs::create_dir_all(FIXED).unwrap();
    let partial = Path::new(FIXED).join(format!(
        "{name}.part{}-{:?}",
        std::process::id(),
        std::thread::current().id()
    ));
    std::fs::write(&partial, &bytes).unwrap();
    std::fs::rename(&partial, &path).unwrap();
    path
}

fn scratch(name: &str) -> PathBuf {
    static CALLS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let call = CALLS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-cfm-{name}-{}-{call}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// Run the tool on `inputs` (fixed fixtures) with `map` and `extra`; the
/// output from its `## METRICS CLASS` line on, or the error.
fn run(inputs: &[&str], map: &str, extra: &[&str]) -> Result<String> {
    let out = scratch("run").join("m.txt");
    let mut args: Vec<String> = inputs
        .iter()
        .map(|i| format!("I={}", fixed(i).display()))
        .collect();
    args.push(format!("H={}", fixed(map).display()));
    args.push(format!("O={}", out.display()));
    args.extend(extra.iter().map(|a| (*a).to_owned()));
    TOOL.run_cli(&args)?;
    let text = std::fs::read_to_string(&out).unwrap();
    Ok(text
        .split_once("## METRICS CLASS")
        .map(|(_, body)| format!("## METRICS CLASS{body}"))
        .unwrap_or(text))
}

/// Picard's file `name` of `picard/`.
fn picard(name: &str) -> String {
    std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("src/calculate_fingerprint_metrics/picard")
            .join(format!("{name}.txt")),
    )
    .unwrap()
}

const MAP: &str = "map.haplotype_map.txt";

fn check(name: &str, inputs: &[&str], extra: &[&str]) {
    let ours = run(inputs, MAP, extra).unwrap_or_else(|e| panic!("{name}: {e}"));
    assert_eq!(ours, picard(name), "{name}");
}

#[test]
fn merge_uncapped_sample_row() {
    check("mix_3rg_SAMPLE", &["mix_3rg.bam"], &["CALCULATE_BY=SAMPLE"]);
    check("mix_3rg_FILE", &["mix_3rg.bam"], &["CALCULATE_BY=FILE"]);
    check("mix_SAMPLE", &["mix.bam"], &["CALCULATE_BY=SAMPLE"]);
    check(
        "two_samples_SAMPLE",
        &["two_samples.bam"],
        &["CALCULATE_BY=SAMPLE"],
    );
    check("rg20_SAMPLE", &["rg20.bam"], &["CALCULATE_BY=SAMPLE"]);
    check("lanes_SAMPLE", &["lanes.bam"], &["CALCULATE_BY=SAMPLE"]);
    check(
        "two_files_SAMPLE",
        &["p0.bam", "p1.bam"],
        &["CALCULATE_BY=SAMPLE"],
    );
}

#[test]
fn randomize_first_block() {
    let map = HaplotypeMap::read(&fixed(MAP)).unwrap();
    let order = BlockOrder::new(&map);
    let key = (0..map.blocks.len()).map(|b| order.key(b)).min().unwrap();
    let ll = [-0.0, -1.25, -3.5];
    let mut fp = Fingerprint::new(Some("S".to_owned()));
    fp.blocks.insert(key, Probs::FromGenotypeLikelihoods { ll });
    let mut rg = MersenneTwister::new_int(42);
    let random = randomize(&fp, &mut rg);
    // permutation.tsv row 0: {2, 1, 0}.
    let mut expected = [0.0 + ll[2], 0.0 + ll[1], 0.0 + ll[0]];
    set_log_likelihoods(&mut expected);
    assert_eq!(
        random.blocks[&key],
        Probs::FromGenotypeLikelihoods { ll: expected }
    );
    assert_eq!(random.sample, None);
    // Row 1, {1, 0, 2}, is the next block's.
    let random = randomize(&fp, &mut rg);
    let mut expected = [0.0 + ll[1], 0.0 + ll[0], 0.0 + ll[2]];
    set_log_likelihoods(&mut expected);
    assert_eq!(
        random.blocks[&key],
        Probs::FromGenotypeLikelihoods { ll: expected }
    );
    // A -0.0 is added to 0.0 first.
    assert!(expected[0].is_sign_positive() || expected[0] != 0.0);
}

#[test]
fn mix_rows() {
    check("p0_READGROUP", &["p0.bam"], &[]);
    check("mix_READGROUP", &["mix.bam"], &[]);
    check("mix_rate_READGROUP", &["mix_rate.bam"], &[]);
    check("mix_3rg_READGROUP", &["mix_3rg.bam"], &[]);
    check(
        "mix_3rg_LIBRARY",
        &["mix_3rg.bam"],
        &["CALCULATE_BY=LIBRARY"],
    );
    check("two_samples_READGROUP", &["two_samples.bam"], &[]);
    check("rg20_READGROUP", &["rg20.bam"], &[]);
    check("deep_READGROUP", &["deep.bam"], &[]);
    check("nopu_READGROUP", &["nopu.bam"], &[]);
    check("empty_rg_READGROUP", &["empty_rg.bam"], &[]);
    check("two_files_RG", &["p0.bam", "p1.bam"], &[]);
    check("dups_tir", &["dups.bam"], &["TEST_INPUT_READABILITY=false"]);
}

#[test]
fn vcf_rows() {
    check("people_READGROUP", &["people.vcf"], &[]);
    check("people_SAMPLE", &["people.vcf"], &["CALCULATE_BY=SAMPLE"]);
    check("people_FILE", &["people.vcf"], &["CALCULATE_BY=FILE"]);
    check("people_LIBRARY", &["people.vcf"], &["CALCULATE_BY=LIBRARY"]);
    fixed("people_pl.vcf.gz.tbi");
    check("people_pl_READGROUP", &["people_pl.vcf.gz"], &[]);
    check("bam_vcf", &["p0.bam", "people.vcf"], &[]);
    check("two_READGROUP", &["two.vcf"], &[]);
    check("one_hom_READGROUP", &["one_hom.vcf"], &[]);
}

#[test]
fn row_order_multi_vcf() {
    check(
        "three_LIBRARY",
        &["p0.bam", "people.vcf", "mix.bam"],
        &["CALCULATE_BY=LIBRARY"],
    );
    check(
        "three_FILE",
        &["p0.bam", "people.vcf", "mix.bam"],
        &["CALCULATE_BY=FILE"],
    );
}

#[test]
fn num_hom_any_is_het() {
    let text = run(&["rg20.bam"], MAP, &[]).unwrap();
    let mut rows = 0;
    for line in text.lines().skip(2).filter(|l| !l.is_empty()) {
        let f: Vec<&str> = line.split('\t').collect();
        assert_eq!(f[8], f[9], "{line}");
        rows += 1;
    }
    assert_eq!(rows, 20);
}

#[test]
fn one_het_nan_and_minus_zero() {
    let text = run(&["one_het.vcf"], MAP, &[]).unwrap();
    assert_eq!(text, picard("one_het_READGROUP"));
    let row: Vec<&str> = text.lines().nth(2).unwrap().split('\t').collect();
    assert_eq!(&row[19..22], ["?", "?", "-0"]);
}

#[test]
fn p_zero_row() {
    let text = run(&["het60.vcf"], "het60.haplotype_map.txt", &[]).unwrap();
    assert_eq!(text, picard("het60"));
    let row: Vec<&str> = text.lines().nth(2).unwrap().split('\t').collect();
    assert_eq!(&row[13..15], ["0", "-?"]);
}

#[test]
fn maf0_block_runs() {
    let text = run(&["p0.bam"], "maf0.haplotype_map.txt", &[]).unwrap();
    assert_eq!(text, picard("maf0"));
}

#[test]
fn empty_fingerprint_sentence() {
    let error = run(&["empty_people.vcf"], MAP, &[]).unwrap_err();
    assert_eq!(
        error.to_string(),
        "Fingerprint P0 has an expected count of 0 in a chi-squared test: Picard 3.5.0 fails \
         with NotStrictlyPositiveException (0 is smaller than, or equal to, the minimum (0))"
    );
}

#[test]
fn maf0_sentence() {
    let error = run(&["p0.bam"], "maf0_all.haplotype_map.txt", &[]).unwrap_err();
    assert_eq!(
        error.to_string(),
        "Fingerprint P0 has an expected count of 0 in a chi-squared test: Picard 3.5.0 fails \
         with NotStrictlyPositiveException (0 is smaller than, or equal to, the minimum (0))"
    );
}

#[test]
fn no_input_refused() {
    let error = TOOL
        .parse(&["H=m.txt".to_owned(), "O=o.txt".to_owned()])
        .unwrap_err();
    assert_eq!(
        error.to_string(),
        "CalculateFingerprintMetrics: INPUT is required"
    );
}

#[test]
fn ignored_rows_parse() {
    let parse = |extra: &[&str]| {
        let mut args = vec![
            "I=a.bam".to_owned(),
            "H=m.txt".to_owned(),
            "O=o.txt".to_owned(),
        ];
        args.extend(extra.iter().map(|a| (*a).to_owned()));
        Options::from_invocation(&TOOL.parse(&args)?)
    };
    let sentence = |extra: &[&str]| parse(extra).unwrap_err().to_string();
    assert_eq!(
        sentence(&["NUMBER_OF_SAMPLING=abc", "GENOTYPE_LOD_THRESHOLD=x"]),
        "ERROR: Problem constructing Integer from the string 'abc'."
    );
    assert_eq!(
        sentence(&["GENOTYPE_LOD_THRESHOLD=x", "NUMBER_OF_SAMPLING=abc"]),
        "ERROR: Problem constructing Double from the string 'x'."
    );
    assert_eq!(
        sentence(&["NUMBER_OF_SAMPLING=99999999999"]),
        "ERROR: Problem constructing Integer from the string '99999999999'."
    );
    assert_eq!(
        sentence(&["CALCULATE_BY=sample", "NUMBER_OF_SAMPLING=abc"]),
        "ERROR: 'sample' is not a valid value for DataType."
    );
    for good in [
        &["NUMBER_OF_SAMPLING=+5"][..],
        &["GENOTYPE_LOD_THRESHOLD=1d"],
        &["NUMBER_OF_SAMPLING=-3", "GENOTYPE_LOD_THRESHOLD=Infinity"],
    ] {
        parse(good).unwrap();
    }
    let base = run(&["p0.bam"], MAP, &[]).unwrap();
    for extra in [
        "NUMBER_OF_SAMPLING=0",
        "NUMBER_OF_SAMPLING=1",
        "NUMBER_OF_SAMPLING=5",
        "NUMBER_OF_SAMPLING=-3",
        "GENOTYPE_LOD_THRESHOLD=100",
    ] {
        assert_eq!(run(&["p0.bam"], MAP, &[extra]).unwrap(), base, "{extra}");
    }
}

#[test]
fn null_sample_under_lenient() {
    check(
        "nosm_lenient",
        &["nosm.bam"],
        &["VALIDATION_STRINGENCY=LENIENT"],
    );
    check(
        "nosm_lenient_SAMPLE",
        &["nosm.bam"],
        &["VALIDATION_STRINGENCY=LENIENT", "CALCULATE_BY=SAMPLE"],
    );
    let error = run(&["nosm.bam"], MAP, &[]).unwrap_err().to_string();
    assert!(
        error.starts_with("Error parsing SAM header. @RG line missing SM tag."),
        "{error}"
    );
}

#[test]
fn mixed_kinds_refused() {
    let error = run(&["p0.bam", "people.vcf"], MAP, &["CALCULATE_BY=SAMPLE"])
        .unwrap_err()
        .to_string();
    assert_eq!(
        error,
        "Can only merge HaplotypeProbabilities of same class. Found class \
         picard.fingerprint.HaplotypeProbabilitiesFromSequence and class \
         picard.fingerprint.HaplotypeProbabilitiesFromGenotype"
    );
}

#[test]
fn cram_refused() {
    let error = run(
        &["p0.cram"],
        MAP,
        &[&format!("R={}", fixed("ref.fa").display())],
    )
    .unwrap_err()
    .to_string();
    assert_eq!(error, cram_refusal("chr1"));
}

#[test]
fn missing_input_sentence() {
    let out = scratch("missing").join("m.txt");
    let args = [
        "I=/nonexistent.bam".to_owned(),
        format!("H={}", fixed(MAP).display()),
        format!("O={}", out.display()),
    ];
    let error = (TOOL.run)(&TOOL.parse(&args).unwrap()).unwrap_err();
    assert_eq!(
        error.to_string(),
        "Cannot read non-existent file: file:///nonexistent.bam"
    );
    assert!(!out.exists());
}

#[test]
fn tap_refuses_further_input() {
    let args = [
        "I=a.bam".to_owned(),
        "I=b.bam".to_owned(),
        "H=m.txt".to_owned(),
        "O=o.txt".to_owned(),
    ];
    let error = check_tap(&TOOL.parse(&args).unwrap()).unwrap_err();
    assert_eq!(
        error.to_string(),
        "calculate-fingerprint as a chain step reads the chain's stream alone: INPUT names \
         further files; run it on its own"
    );
}

/// Picard's checker keeps its own `STRICT`: a read without a read group
/// fails under `LENIENT` too, where the crosscheck tools add `<UNKNOWN>`.
#[test]
fn read_without_group_fails_under_lenient() {
    let error = run(&["norg.bam"], MAP, &["VALIDATION_STRINGENCY=LENIENT"])
        .unwrap_err()
        .to_string();
    assert!(
        error.starts_with("Found read with no readgroup: norg_1 in file: "),
        "{error}"
    );
}

/// `null` for a primitive field fails in Picard's parser with the
/// reflection error, in command-line order; `CALCULATE_BY=null` fails once
/// the files are read.
#[test]
fn null_values() {
    let parse = |extra: &[&str]| {
        let mut args = vec![
            "I=a.bam".to_owned(),
            "H=m.txt".to_owned(),
            "O=o.txt".to_owned(),
        ];
        args.extend(extra.iter().map(|a| (*a).to_owned()));
        Options::from_invocation(&TOOL.parse(&args)?).map(drop)
    };
    let sentence = |extra: &[&str]| parse(extra).unwrap_err().to_string();
    assert_eq!(
        sentence(&["NUMBER_OF_SAMPLING=null", "CALCULATE_BY=bad"]),
        "Can not set final int field picard.fingerprint.CalculateFingerprintMetrics.\
         NUMBER_OF_SAMPLING to null value"
    );
    assert_eq!(
        sentence(&["CALCULATE_BY=bad", "NUMBER_OF_SAMPLING=null"]),
        "ERROR: 'bad' is not a valid value for DataType."
    );
    assert_eq!(
        sentence(&["GENOTYPE_LOD_THRESHOLD=null"]),
        "Can not set final double field picard.fingerprint.CalculateFingerprintMetrics.\
         GENOTYPE_LOD_THRESHOLD to null value"
    );
    assert_eq!(
        sentence(&["TEST_INPUT_READABILITY=null"]),
        "Can not set boolean field picard.fingerprint.CalculateFingerprintMetrics.\
         TEST_INPUT_READABILITY to null value"
    );
    parse(&["CALCULATE_BY=null"]).unwrap();
    let error = run(&["p0.bam"], MAP, &["CALCULATE_BY=null"]).unwrap_err();
    assert!(
        error
            .to_string()
            .starts_with("CALCULATE_BY=null: Picard 3.5.0 fails with a NullPointerException"),
        "{error}"
    );
}
