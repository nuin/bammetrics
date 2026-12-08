//! Each case against Picard 3.5.0's output for the same input (the W26
//! probes of spec-HaplotypeMap section 5, copied here as literals), or
//! against the sentence Picard prints.

use std::path::{Path, PathBuf};

use super::*;
use crate::registry::Tool;

/// The probe map: two blocks of three, a block of two, three singletons.
const GOOD_TXT: &str = "@HD\tVN:1.5\tSO:coordinate\n@SQ\tSN:chrA\tLN:200\n@SQ\tSN:chrB\tLN:100\n@CO\tsynthetic map\n#CHROMOSOME\tPOSITION\tNAME\tMAJOR_ALLELE\tMINOR_ALLELE\tMAF\tANCHOR_SNP\tPANELS\nchrA\t30\trs2\tA\tG\t0.3\trs1\tp2,p1\nchrA\t10\trs1\tA\tT\t0.3\trs1\nchrA\t20\trs3\tT\tc\t0.25\trs1\tp1\n\nchrA\t50\trs4\tG\tA\t0.1\nchrB\t5\trs5\tC\tT\t0.45\t\t\nchrB\t45\trs6\tA\tG\t0.005\trs6\tp3\nchrB\t70\trs7\tA\tG\t0.123456789\trs6\nchrA\t100\trs9\tG\tC\t0.0000123\n";

/// Picard's VCF form of `GOOD_TXT`.
const GOOD_VCF: &str = "##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n##FORMAT=<ID=PS,Number=1,Type=String,Description=\"Phase-set identifier for phased genotypes.\">\n##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele Frequency, for each ALT allele, in the same order as listed\">\n##contig=<ID=chrA,length=200>\n##contig=<ID=chrB,length=100>\n##reference=file:///private/tmp/claude-501/w26probe/ref.fa\n##source=HaplotypeMap::writeAsVcf\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHetGenotypeForPhasing\nchrA\t10\trs1\tT\tA\t.\t.\tAF=0.700\tGT:PS\t1|0:10\nchrA\t20\trs3\tT\tC\t.\t.\tAF=0.250\tGT:PS\t0|1:10\nchrA\t30\trs2\tG\tA\t.\t.\tAF=0.700\tGT:PS\t1|0:10\nchrA\t50\trs4\tG\tA\t.\t.\tAF=0.100\tGT\t0/1\nchrA\t100\trs9\tC\tG\t.\t.\tAF=1.000\tGT\t0/1\nchrB\t5\trs5\tT\tC\t.\t.\tAF=0.550\tGT\t0/1\nchrB\t45\trs6\tG\tA\t.\t.\tAF=0.995\tGT:PS\t1|0:45\nchrB\t70\trs7\tA\tG\t.\t.\tAF=0.123\tGT:PS\t0|1:45\n";

/// chrA to chrA with a 10-base gap at 46 to 55; chrB to chrC on the minus strand.
const CHAIN_TXT: &str = "chain 1000 chrA 200 + 0 200 chrA 200 + 0 200 1\n45\t10\t10\n145\n\nchain 900 chrB 100 + 0 100 chrC 150 - 0 100 2\n100\n\n";

/// chrA 1-100 to chrB, chrA 101-200 to chrC.
const SPLIT_CHAIN: &str = "chain 1 chrA 200 + 0 100 chrB 100 + 0 100 1\n100\n\nchain 1 chrA 200 + 100 200 chrC 150 + 0 100 2\n100\n\nchain 1 chrB 100 + 0 100 chrB 100 + 0 100 3\n100\n\n";

/// A chain whose last block ends before its header says.
const XCHROM_CHAIN: &str = "chain 1 chrA 200 + 0 200 chrB 100 + 0 100 1\n100\n\nchain 1 chrB 100 + 0 100 chrA 200 + 100 200 2\n100\n\n";

/// chrA to chrA, no gap; nothing for chrB.
const ID_A_CHAIN: &str = "chain 1 chrA 200 + 0 200 chrA 200 + 0 200 1\n200\n\n";

/// The target dictionary of `CHAIN_TXT`.
const NEW_DICT: &str =
    "@HD\tVN:1.6\n@SQ\tSN:chrA\tLN:200\n@SQ\tSN:chrB\tLN:100\n@SQ\tSN:chrC\tLN:150\n";

/// The `.dict` beside the probe FASTA, with `M5` and `UR`.
const REF_DICT: &str = "@HD\tVN:1.0\tSO:unsorted\n@SQ\tSN:chrA\tLN:200\tM5:659a405aa9459101124f6ad4b81cb717\tUR:file:///private/tmp/claude-501/w26probe/ref.fa\n@SQ\tSN:chrB\tLN:100\tM5:2984012682daf9107a91eee7e5a56ce8\tUR:file:///private/tmp/claude-501/w26probe/ref.fa\n";

/// One block over chrA 10, 150 and 160.
const SPLITBLOCK_TXT: &str = "@HD\tVN:1.6\n@SQ\tSN:chrA\tLN:200\n@SQ\tSN:chrB\tLN:100\nchrA\t10\trsA\tA\tT\t0.3\nchrA\t150\trsB\tA\tT\t0.3\trsA\nchrA\t160\trsC\tA\tT\t0.3\trsA\n";

/// Picard's lift of `GOOD_TXT` through `CHAIN_TXT` onto `NEW_DICT` (exit 101).
const LIFTED_TXT: &str = "@HD\tVN:1.6\n@SQ\tSN:chrA\tLN:200\n@SQ\tSN:chrB\tLN:100\n@SQ\tSN:chrC\tLN:150\n#CHROMOSOME\tPOSITION\tNAME\tMAJOR_ALLELE\tMINOR_ALLELE\tMAF\tANCHOR_SNP\tPANELS\nchrA\t10\trs1\tA\tT\t0.3\t\t\nchrA\t20\trs3\tT\tC\t0.25\trs1\tp1\nchrA\t30\trs2\tA\tG\t0.3\trs1\tp1,p2\nchrA\t100\trs9\tG\tC\t0.000012\t\t\nchrC\t81\trs7\tA\tG\t0.123457\t\t\nchrC\t106\trs6\tA\tG\t0.005\trs7\tp3\nchrC\t146\trs5\tC\tT\t0.45\t\t\n";

/// Picard's lift of `GOOD_VCF` through `CHAIN_TXT` onto `NEW_DICT`.
const FROMVCF_TXT: &str = "@HD\tVN:1.6\n@SQ\tSN:chrA\tLN:200\n@SQ\tSN:chrB\tLN:100\n@SQ\tSN:chrC\tLN:150\n#CHROMOSOME\tPOSITION\tNAME\tMAJOR_ALLELE\tMINOR_ALLELE\tMAF\tANCHOR_SNP\tPANELS\nchrA\t10\trs1\tA\tT\t0.3\t\t\nchrA\t20\trs3\tT\tC\t0.25\trs1\t\nchrA\t30\trs2\tA\tG\t0.3\trs1\t\nchrA\t100\trs9\tC\tG\t1\t\t\nchrC\t81\trs7\tA\tG\t0.123\t\t\nchrC\t106\trs6\tA\tG\t0.005\trs7\t\nchrC\t146\trs5\tT\tC\t0.55\t\t\n";

/// Picard's lift of `GOOD_TXT` through `ID_A_CHAIN` with `SD` the FASTA beside `REF_DICT`.
const X2_TXT: &str = "@HD\tVN:1.6\n@SQ\tSN:chrA\tLN:200\tM5:659a405aa9459101124f6ad4b81cb717\tUR:file:///private/tmp/claude-501/w26probe/ref.fa\n@SQ\tSN:chrB\tLN:100\tM5:2984012682daf9107a91eee7e5a56ce8\tUR:file:///private/tmp/claude-501/w26probe/ref.fa\n#CHROMOSOME\tPOSITION\tNAME\tMAJOR_ALLELE\tMINOR_ALLELE\tMAF\tANCHOR_SNP\tPANELS\nchrA\t10\trs1\tA\tT\t0.3\t\t\nchrA\t20\trs3\tT\tC\t0.25\trs1\tp1\nchrA\t30\trs2\tA\tG\t0.3\trs1\tp1,p2\nchrA\t50\trs4\tG\tA\t0.1\t\t\nchrA\t100\trs9\tG\tC\t0.000012\t\t\n";

/// Picard's lift of `GOOD_TXT` through `ID_A_CHAIN` with `SD` `GOOD_VCF`.
const SAME_TXT: &str = "@HD\tVN:1.6\n@SQ\tSN:chrA\tLN:200\n@SQ\tSN:chrB\tLN:100\n#CHROMOSOME\tPOSITION\tNAME\tMAJOR_ALLELE\tMINOR_ALLELE\tMAF\tANCHOR_SNP\tPANELS\nchrA\t10\trs1\tA\tT\t0.3\t\t\nchrA\t20\trs3\tT\tC\t0.25\trs1\tp1\nchrA\t30\trs2\tA\tG\t0.3\trs1\tp1,p2\nchrA\t50\trs4\tG\tA\t0.1\t\t\nchrA\t100\trs9\tG\tC\t0.000012\t\t\n";
/// A fresh directory per call: tests run on parallel threads, so two
/// calls with one name must not remove each other's files.
fn scratch(name: &str) -> PathBuf {
    static CALLS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let call = CALLS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-lift-haplotype-map-{name}-{}-{call}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn put(dir: &Path, name: &str, text: &str) -> PathBuf {
    let path = dir.join(name);
    std::fs::write(&path, text).unwrap();
    path
}

/// The Picard face on `map`, `chain` and `dict` (each a file name in `dir`
/// or written there from the text) into `dir/output`: the exit code, or
/// the error's text.
fn face(dir: &Path, map: &str, chain: &str, dict: &str, output: &str) -> Result<u8> {
    let args = vec![
        format!("I={}", dir.join(map).display()),
        format!("CHAIN={}", dir.join(chain).display()),
        format!("SD={}", dir.join(dict).display()),
        format!("O={}", dir.join(output).display()),
    ];
    let tool: &Tool = &TOOL;
    tool.run_cli(&args)
}

/// `dir` with the probe inputs under their probe names.
fn probes(name: &str) -> PathBuf {
    let dir = scratch(name);
    for (file, text) in [
        ("good.txt", GOOD_TXT),
        ("good.vcf", GOOD_VCF),
        ("chain.txt", CHAIN_TXT),
        ("split.chain", SPLIT_CHAIN),
        ("xchrom.chain", XCHROM_CHAIN),
        ("idA.chain", ID_A_CHAIN),
        ("new.dict", NEW_DICT),
        ("ref.dict", REF_DICT),
        ("ref.fa", ">chrA\nA\n>chrB\nA\n"),
        ("splitblock.txt", SPLITBLOCK_TXT),
    ] {
        put(&dir, file, text);
    }
    dir
}

fn read(path: &Path) -> String {
    std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

fn lifted_probe() -> Lifted {
    let dir = probes("lifted_map");
    let map = HaplotypeMap::read(&dir.join("good.txt")).unwrap();
    let chains = ChainSet::read(&dir.join("chain.txt")).unwrap();
    let dictionary = dictionary(&dir.join("new.dict"), Stringency::Strict).unwrap();
    lift(&map, &chains, dictionary).unwrap()
}

#[test]
fn lifted_equals_probe() {
    let dir = probes("lifted");
    assert_eq!(
        face(&dir, "good.txt", "chain.txt", "new.dict", "o.txt").unwrap(),
        101
    );
    assert_eq!(read(&dir.join("o.txt")), LIFTED_TXT);
    assert_eq!(lifted_probe().failed, 1);
}

#[test]
fn minus_strand_keeps_alleles() {
    let lifted = lifted_probe();
    let snp = lifted
        .map
        .snp(lifted.map.snp_at("chrC", 81).expect("rs7 at chrC:81"));
    assert_eq!(snp.name, "rs7");
    assert_eq!((snp.allele1, snp.allele2), (b'A', b'G'));
    let rs5 = lifted.map.snp(lifted.map.snp_at("chrC", 146).expect("rs5"));
    assert_eq!((rs5.allele1, rs5.allele2), (b'C', b'T'));
}

#[test]
fn anchor_recomputed() {
    let text = lifted_probe().map.text();
    assert!(
        text.contains("chrC\t81\trs7\tA\tG\t0.123457\t\t\n"),
        "{text}"
    );
    assert!(
        text.contains("chrC\t106\trs6\tA\tG\t0.005\trs7\tp3\n"),
        "{text}"
    );
}

#[test]
fn split_block_fails_in_name_order() {
    let dir = probes("split");
    let error = face(&dir, "splitblock.txt", "split.chain", "new.dict", "o.txt").unwrap_err();
    assert_eq!(
        error.to_string(),
        "Snp chromosome chrB does not agree with chromosome of existing snp(s): chrC"
    );
    assert!(!dir.join("o.txt").exists());
}

#[test]
fn two_lifts_one_locus_fails() {
    let dir = probes("two_lifts");
    put(
        &dir,
        "two.txt",
        "@HD\tVN:1.6\n@SQ\tSN:chrA\tLN:200\n@SQ\tSN:chrB\tLN:100\n\
         chrA\t10\trsA\tA\tT\t0.3\nchrB\t10\trsB\tC\tG\t0.2\n",
    );
    put(
        &dir,
        "two.chain",
        "chain 1 chrA 200 + 0 50 chrC 150 + 0 50 1\n50\n\n\
         chain 1 chrB 100 + 0 50 chrC 150 + 0 50 2\n50\n\n",
    );
    let error = face(&dir, "two.txt", "two.chain", "new.dict", "o.txt").unwrap_err();
    assert_eq!(
        error.to_string(),
        "Same snp name cannot be used twicechrC:10"
    );
    assert!(!dir.join("o.txt").exists());
}

#[test]
fn chain_target_missing() {
    let dir = probes("missing_target");
    put(
        &dir,
        "x1.chain",
        "chain 1 chrA 200 + 0 200 x1 200 + 0 200 1\n200\n\n",
    );
    let error = face(&dir, "good.txt", "x1.chain", "new.dict", "o.txt").unwrap_err();
    assert_eq!(
        error.to_string(),
        "Sequence x1 from chain file is not found in sequence dictionary."
    );
    assert!(!dir.join("o.txt").exists());
}

#[test]
fn bad_chain_message() {
    let dir = probes("bad_chain");
    let error = face(&dir, "good.txt", "xchrom.chain", "new.dict", "o.txt").unwrap_err();
    assert!(
        error
            .to_string()
            .contains("Last block from end != chain from end for chain 1"),
        "{error}"
    );
    assert!(!dir.join("o.txt").exists());
}

#[test]
fn sd_as_fasta_and_vcf() {
    let dir = probes("sd_forms");
    assert_eq!(
        face(&dir, "good.txt", "idA.chain", "ref.fa", "x2.txt").unwrap(),
        101
    );
    assert_eq!(read(&dir.join("x2.txt")), X2_TXT);
    assert_eq!(
        face(&dir, "good.txt", "idA.chain", "good.vcf", "same.txt").unwrap(),
        101
    );
    assert_eq!(read(&dir.join("same.txt")), SAME_TXT);
}

#[test]
fn vcf_without_contigs_refused() {
    let dir = probes("sd_no_contigs");
    put(
        &dir,
        "bare.vcf",
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    );
    let error = face(&dir, "good.txt", "idA.chain", "bare.vcf", "o.txt").unwrap_err();
    assert!(
        error.to_string().ends_with(
            "bare.vcf has no ##contig lines, so it gives no sequence dictionary to lift onto \
             (Picard fails with a NullPointerException)"
        ),
        "{error}"
    );
    assert!(!dir.join("o.txt").exists());
}

#[test]
fn vcf_map_input() {
    let dir = probes("vcf_map");
    assert_eq!(
        face(&dir, "good.vcf", "chain.txt", "new.dict", "o.txt").unwrap(),
        101
    );
    assert_eq!(read(&dir.join("o.txt")), FROMVCF_TXT);
}

#[test]
fn gz_output_reads_back() {
    let dir = probes("gz");
    assert_eq!(
        face(&dir, "good.txt", "chain.txt", "new.dict", "o.txt.gz").unwrap(),
        101
    );
    let bytes = std::fs::read(dir.join("o.txt.gz")).unwrap();
    // A BGZF block: gzip with the `BC` extra field.
    assert_eq!(&bytes[..4], &[0x1f, 0x8b, 8, 4]);
    assert_eq!(&bytes[12..14], b"BC");
    let mut text = String::new();
    std::io::Read::read_to_string(&mut crate::gzip::GzipReader::new(&bytes[..]), &mut text)
        .unwrap();
    assert_eq!(text, LIFTED_TXT);
}

#[test]
fn all_lifted_exits_0() {
    let dir = probes("all_lifted");
    put(
        &dir,
        "chrA.txt",
        "@HD\tVN:1.6\n@SQ\tSN:chrA\tLN:200\n@SQ\tSN:chrB\tLN:100\n\
         chrA\t10\trs1\tA\tT\t0.3\nchrA\t20\trs3\tT\tC\t0.25\trs1\tp1\n",
    );
    assert_eq!(
        face(&dir, "chrA.txt", "idA.chain", "new.dict", "o.txt").unwrap(),
        0
    );
    assert_eq!(
        read(&dir.join("o.txt")),
        format!(
            "{NEW_DICT}#CHROMOSOME\tPOSITION\tNAME\tMAJOR_ALLELE\tMINOR_ALLELE\tMAF\t\
             ANCHOR_SNP\tPANELS\nchrA\t10\trs1\tA\tT\t0.3\t\t\nchrA\t20\trs3\tT\tC\t0.25\trs1\tp1\n"
        )
    );
}

#[test]
fn every_snp_failing_writes_header_only() {
    let dir = probes("none_lifted");
    put(
        &dir,
        "chrB.chain",
        "chain 1 chrB 100 + 0 100 chrB 100 + 0 100 1\n100\n\n",
    );
    put(
        &dir,
        "chrA.txt",
        "@HD\tVN:1.6\n@SQ\tSN:chrA\tLN:200\n@SQ\tSN:chrB\tLN:100\nchrA\t10\trs1\tA\tT\t0.3\n",
    );
    assert_eq!(
        face(&dir, "chrA.txt", "chrB.chain", "new.dict", "o.txt").unwrap(),
        101
    );
    assert_eq!(
        read(&dir.join("o.txt")),
        format!(
            "{NEW_DICT}#CHROMOSOME\tPOSITION\tNAME\tMAJOR_ALLELE\tMINOR_ALLELE\tMAF\t\
             ANCHOR_SNP\tPANELS\n"
        )
    );
}

#[test]
fn lift_failed_run_leaves_no_file() {
    let dir = probes("failed");
    face(
        &dir,
        "splitblock.txt",
        "split.chain",
        "new.dict",
        "o.txt.gz",
    )
    .unwrap_err();
    let mut names: Vec<String> = std::fs::read_dir(&dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    assert!(names.iter().all(|n| !n.starts_with("o.txt")), "{names:?}");
}

#[test]
fn scratch_gives_each_call_its_own_directory() {
    let first = scratch("same");
    std::fs::write(first.join("kept.txt"), "x").unwrap();
    let second = scratch("same");
    assert_ne!(first, second);
    assert!(first.join("kept.txt").exists());
}
