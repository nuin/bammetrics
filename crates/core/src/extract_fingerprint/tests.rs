//! ExtractFingerprint and IdentifyContaminant against Picard 3.5.0 probes
//! on the committed fixtures, and the refusals that replace Picard's
//! crashes and swallowed writer failures.

use std::path::{Path, PathBuf};

use super::*;
use crate::fingerprint::vcf_out::{MISSING_REFERENCE_ALLELE, NO_DICTIONARY, SWALLOWED};

fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data/fingerprint")
        .join(name)
}

fn scratch(name: &str) -> PathBuf {
    static CALLS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let call = CALLS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-extract-{name}-{}-{call}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn tool(identify: bool) -> &'static Tool {
    if identify { &IDENTIFY } else { &TOOL }
}

const BASE: [&str; 4] = ["I=in.bam", "O=o.vcf", "H=m.txt", "R=r.fa"];

/// The options of `BASE` plus `extra`.
fn options(identify: bool, extra: &[&str]) -> Result<Options> {
    let args: Vec<String> = BASE.iter().chain(extra).map(|a| (*a).to_owned()).collect();
    Options::from_invocation(&tool(identify).parse(&args).unwrap(), identify)
}

/// Run the tool on `input` with the map, the reference and `extra` (a
/// later `H=` replaces the map); the VCF's text, or the error.
fn run(identify: bool, input: &Path, out: &Path, extra: &[&str]) -> Result<String> {
    let mut args = vec![
        format!("I={}", input.display()),
        format!("O={}", out.display()),
        format!("R={}", data("ref.fa").display()),
    ];
    if !extra.iter().any(|a| a.starts_with("H=")) {
        args.push(format!("H={}", data("map.haplotype_map.txt").display()));
    }
    args.extend(extra.iter().map(|a| (*a).to_owned()));
    let inv = tool(identify).parse(&args)?;
    (tool(identify).run)(&inv)?;
    Ok(std::fs::read_to_string(out).unwrap())
}

/// The record lines as CHROM, POS, REF, ALT and the sample column; the
/// columns Picard writes as `.` checked.
fn records(text: &str) -> Vec<String> {
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            assert_eq!(&f[5..9], [".", ".", ".", "AD:DP:PL"]);
            assert_eq!(f[2], ".");
            format!("{} {} {} {} {}", f[0], f[1], f[3], f[4], f[9])
        })
        .collect()
}

/// Picard 3.5.0 `ExtractFingerprint I=p0.bam` (probe `run/ex.vcf`).
const EX_P0: &[&str] = &[
    "chr1 2427 T A 3,3:6:102,0,102",
    "chr1 10529 A G 0,13:13:520,39,0",
    "chr1 18647 A G 0,22:22:880,66,0",
    "chr1 26040 A C 7,0:7:0,21,280",
    "chr1 30923 C G 25,0:25:0,75,1000",
    "chr1 35797 C T 7,8:15:275,0,235",
    "chr1 50284 G A 1,6:7:219,0,19",
    "chr1 57950 A C 21,0:21:0,63,840",
    "chr1 62412 G C 0,12:12:480,36,0",
    "chr1 75750 T G 0,6:6:240,18,0",
    "chr1 89899 A G 17,0:17:0,51,680",
    "chr1 96153 A G 10,6:16:192,0,352",
];

/// Picard 3.5.0 `IdentifyContaminant I=mix.bam C=0.3` (probe `run/ic.vcf`).
const IC_MIX: &[&str] = &[
    "chr1 2427 T A 1,5:6:5,2,0",
    "chr1 10529 A G 0,12:12:19,8,0",
    "chr1 18647 A G 0,23:23:36,16,0",
    "chr1 26040 A C 5,3:8:0,0,1",
    "chr1 30923 C G 23,5:28:10,0,4",
    "chr1 35797 C T 2,12:14:5,1,0",
    "chr1 50284 G A 7,1:8:3,0,3",
    "chr1 57950 A C 16,5:21:0,3,3",
    "chr1 62412 G C 7,8:15:1,0,1",
    "chr1 75750 T G 3,3:6:0,1,2",
    "chr1 89899 A G 22,0:22:0,16,34",
    "chr1 96153 A G 6,10:16:2,2,0",
];

#[test]
fn extract_p0_equals_picard() {
    let dir = scratch("p0");
    let out = dir.join("ex.vcf");
    let text = run(false, &data("p0.bam"), &out, &[]).unwrap();
    assert_eq!(records(&text), EX_P0);
    let header: Vec<&str> = text.lines().filter(|l| l.starts_with('#')).collect();
    assert_eq!(header.len(), 9, "{header:?}");
    assert_eq!(header[0], "##fileformat=VCFv4.2");
    assert_eq!(
        header[1],
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths for the ref and alt \
         alleles in the order listed\">"
    );
    assert_eq!(header[4], "##contig=<ID=chr1,length=100000>");
    assert!(header[5].starts_with("##fileDate=") && header[5].contains(" UTC "));
    assert_eq!(
        header[6],
        format!("##reference={}", data("ref.fa").display())
    );
    assert_eq!(
        header[7],
        format!(
            "##source=PLs derived from {} using an assumed contamination of 1.0",
            data("p0.bam").display()
        )
    );
    assert_eq!(
        header[8],
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP0"
    );
    assert!(dir.join("ex.vcf.idx").is_file());
    assert!(!dir.join("ex.vcf.md5").exists());
}

#[test]
fn identify_mix_equals_picard() {
    let dir = scratch("mix");
    let out = dir.join("ic.vcf");
    let text = run(true, &data("mix.bam"), &out, &["C=0.3"]).unwrap();
    assert_eq!(records(&text), IC_MIX);
    assert!(text.contains("assumed contamination of 0.3\n"));
    assert!(text.contains("\tFORMAT\tP0-contaminant\n"));
}

/// `draw.bam` against `draw_expected.tsv`, the `Random(42)` model Picard
/// matched at 28 of 28 loci: AD per SNP at caps 0, 1, 7, 10 and 50, and at
/// cap 10 for IdentifyContaminant. `chr1:5040` holds reads already used at
/// `chr1:5000`: they take their draws there and add nothing, so the draw
/// comes before the read-name test.
#[test]
fn random_sublist_matches_model() {
    let expected = std::fs::read_to_string(data("draw_expected.tsv")).unwrap();
    let dir = scratch("draw");
    let mut checked = 0;
    for (identify, cap) in [
        (false, 0),
        (false, 1),
        (false, 7),
        (false, 10),
        (false, 50),
        (true, 10),
    ] {
        let out = dir.join(format!("{identify}_{cap}.vcf"));
        let text = run(
            identify,
            &data("draw.bam"),
            &out,
            &[
                &format!("H={}", data("draw.haplotype_map.txt").display()),
                &format!("LOCUS_MAX_READS={cap}"),
            ],
        )
        .unwrap();
        let ad: std::collections::HashMap<String, String> = text
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                let ad = f[9].split(':').next().unwrap().to_owned();
                (format!("{}:{}", f[0], f[1]), ad)
            })
            .collect();
        for line in expected.lines().skip(1) {
            let f: Vec<&str> = line.split('\t').collect();
            if f[0] != cap.to_string() {
                continue;
            }
            assert_eq!(
                ad[f[1]],
                format!("{},{}", f[2], f[3]),
                "cap {cap}, identify {identify}, {}",
                f[1]
            );
            checked += 1;
        }
    }
    assert!(checked >= 28 * 5, "{checked}");
}

#[test]
fn flip_and_source_text() {
    let opts = options(false, &["C=0.07"]).unwrap();
    assert_eq!(opts.contamination.to_bits(), (1.0f64 - 0.07).to_bits());
    assert_eq!(
        opts.source(),
        "PLs derived from in.bam using an assumed contamination of 0.9299999999999999"
    );
    let opts = options(false, &["EXTRACT_CONTAMINATION=true", "C=0.07"]).unwrap();
    assert_eq!(
        opts.source(),
        "PLs derived from in.bam using an assumed contamination of 0.07"
    );
    let opts = options(true, &[]).unwrap();
    assert_eq!(
        opts.source(),
        "PLs derived from in.bam using an assumed contamination of 0.0"
    );
    assert_eq!(opts.locus_max_reads, 200);
    let opts = options(false, &[]).unwrap();
    assert_eq!(
        opts.source(),
        "PLs derived from in.bam using an assumed contamination of 1.0"
    );
    assert_eq!(opts.locus_max_reads, 50);
    let opts = options(true, &["EXTRACT_CONTAMINATED=true", "C=0.2"]).unwrap();
    assert_eq!(opts.contamination.to_bits(), (1.0f64 - 0.2).to_bits());
    assert!(!opts.extract_contamination);
}

#[test]
fn range_sentences() {
    let error = |identify: bool, c: &str| options(identify, &[c]).unwrap_err().to_string();
    assert!(error(false, "C=1.5").contains("contamination must be >=0, found -0.5"));
    assert!(error(false, "C=-0.1").contains("contamination must be <=1, found 1.1"));
    assert!(error(true, "C=1.5").contains("contamination must be <=1, found 1.5"));
    assert!(error(true, "C=-0.25").contains("contamination must be >=0, found -0.25"));
    assert!(error(true, "C=NaN").contains("contamination must be <=1, found NaN"));
}

#[test]
fn negative_cap_sentence() {
    let message = options(false, &["LOCUS_MAX_READS=-5"])
        .unwrap_err()
        .to_string();
    assert!(
        message.contains(
            "LOCUS_MAX_READS must be at least 0: Picard 3.5.0 fails with \
             IllegalArgumentException (Illegal Capacity: -5) at the first locus"
        ),
        "{message}"
    );
}

/// The five writer failures Picard logs and exits 0 on, each found before
/// the read; through the tool no file is left.
#[test]
fn writer_causes_before_read() {
    let dir = scratch("causes");
    let map = |name: &str| HaplotypeMap::read(&data(name)).unwrap();
    let reference = data("ref.fa");
    let out = dir.join("o.vcf");
    let check = |map: &HaplotypeMap, reference: &Path, out: &Path, reps: bool| {
        vcf_out::check_writable("ExtractFingerprint", map, reference, out, reps)
            .unwrap_err()
            .to_string()
    };
    let missing = check(
        &map("ref_noallele.haplotype_map.txt"),
        &reference,
        &out,
        true,
    );
    assert!(
        missing.contains(&format!("{MISSING_REFERENCE_ALLELE}{SWALLOWED}")),
        "{missing}"
    );
    let twice = check(&map("dup_name.haplotype_map.txt"), &reference, &out, true);
    assert!(twice.contains("Found same SNP name twice ("), "{twice}");
    assert!(twice.ends_with(&format!("in fingerprint. Cannot create a VCF.{SWALLOWED}")));
    let nofai = dir.join("nofai");
    std::fs::create_dir_all(&nofai).unwrap();
    std::fs::copy(data("ref.fa"), nofai.join("ref.fa")).unwrap();
    std::fs::copy(data("ref.dict"), nofai.join("ref.dict")).unwrap();
    let message = check(
        &map("map.haplotype_map.txt"),
        &nofai.join("ref.fa"),
        &out,
        true,
    );
    assert_eq!(
        message,
        format!(
            "Index does not appear to exist for {}.  samtools faidx can be used to create an \
             index{SWALLOWED}",
            nofai.join("ref.fa").display()
        )
    );
    let nodict = dir.join("nodict");
    std::fs::create_dir_all(&nodict).unwrap();
    std::fs::copy(data("ref.fa"), nodict.join("ref.fa")).unwrap();
    std::fs::copy(data("ref.fa.fai"), nodict.join("ref.fa.fai")).unwrap();
    let message = check(
        &map("map.haplotype_map.txt"),
        &nodict.join("ref.fa"),
        &out,
        true,
    );
    assert_eq!(message, format!("{NO_DICTIONARY}{SWALLOWED}"));
    let message = check(
        &map("map.haplotype_map.txt"),
        &reference,
        &dir.join("o.txt"),
        true,
    );
    assert!(
        message.starts_with("Output format type is not set"),
        "{message}"
    );
    assert!(message.ends_with(SWALLOWED));
    let failed = run(
        false,
        &data("p0.bam"),
        &out,
        &[&format!(
            "H={}",
            data("ref_noallele.haplotype_map.txt").display()
        )],
    );
    assert!(failed.is_err());
    assert!(!out.exists() && !dir.join("o.vcf.idx").exists());
}

#[test]
fn identify_cram_refused() {
    let dir = scratch("cram");
    let out = dir.join("o.vcf");
    let message = run(true, &data("p0.cram"), &out, &[])
        .unwrap_err()
        .to_string();
    assert!(message.contains(&cram_refusal("chr1")), "{message}");
    assert!(!out.exists());
    // ExtractFingerprint reads the CRAM as Picard does: the BAM's records.
    let text = run(false, &data("p0.cram"), &out, &[]).unwrap();
    assert_eq!(records(&text), EX_P0);
}

#[test]
fn bcf_and_stdout_refused() {
    let map = HaplotypeMap::read(&data("map.haplotype_map.txt")).unwrap();
    let reference = data("ref.fa");
    let bcf = vcf_out::check_writable(
        "IdentifyContaminant",
        &map,
        &reference,
        Path::new("x.bcf"),
        true,
    )
    .unwrap_err();
    assert!(matches!(bcf, Error::Usage(_)));
    assert!(
        bcf.to_string()
            .contains("IdentifyContaminant writes VCF text")
    );
    let stdout = vcf_out::check_writable(
        "ExtractFingerprint",
        &map,
        &reference,
        Path::new("/dev/stdout"),
        true,
    )
    .unwrap_err();
    assert!(
        stdout
            .to_string()
            .contains("/dev/stdout is not a regular file"),
        "{stdout}"
    );
}

#[test]
fn sample_name_rules() {
    let opts = options(false, &[]).unwrap();
    assert_eq!(opts.sample_name(Some("P0")), "P0");
    assert_eq!(opts.sample_name(None), "null");
    let opts = options(true, &[]).unwrap();
    assert_eq!(opts.sample_name(Some("P0")), "P0-contaminant");
    assert_eq!(opts.sample_name(None), "null-contaminant");
    let opts = options(true, &["SAMPLE_ALIAS=ZZ"]).unwrap();
    assert_eq!(opts.sample_name(Some("P0")), "ZZ");
    let opts = options(false, &["SAMPLE_ALIAS=null"]).unwrap();
    assert_eq!(opts.sample_name(Some("P0")), "P0");
}

#[test]
fn found_n_sentence() {
    let dir = scratch("two");
    let out = dir.join("o.vcf");
    let message = run(false, &data("two_samples.bam"), &out, &[])
        .unwrap_err()
        .to_string();
    assert!(
        message.contains("Expected exactly 1 fingerprint in Input file, found 2"),
        "{message}"
    );
    assert!(!out.exists());
}

/// Three read groups of one sample merge into one fingerprint.
#[test]
fn read_groups_of_one_sample_merge() {
    let dir = scratch("rg3");
    let out = dir.join("o.vcf");
    let text = run(false, &data("mix_3rg.bam"), &out, &["C=0.2"]).unwrap();
    assert_eq!(text.lines().filter(|l| !l.starts_with('#')).count(), 12);
}

/// `EXTRACT_NON_REPRESENTATIVES_TOO`: one record per SNP, each with its
/// block's counts and likelihoods; IdentifyContaminant has no such option.
#[test]
fn non_representatives_one_record_per_snp() {
    let map = HaplotypeMap::read(&data("map.haplotype_map.txt")).unwrap();
    let snps: usize = map.blocks.iter().map(|b| b.len()).sum();
    let dir = scratch("nonrep");
    let out = dir.join("o.vcf");
    let text = run(
        false,
        &data("p0.bam"),
        &out,
        &["EXTRACT_NON_REPRESENTATIVES_TOO=true"],
    )
    .unwrap();
    assert_eq!(text.lines().filter(|l| !l.starts_with('#')).count(), snps);
    let refused = IDENTIFY.parse(&["EXTRACT_NON_REPRESENTATIVES_TOO=true".to_owned()]);
    assert!(refused.is_err());
}
