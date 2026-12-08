//! Each case against Picard 3.5.0's output for the same input (the W26
//! probes, copied here as literals), or against the sentence Picard prints.

use std::io::Write;
use std::path::{Path, PathBuf};

use super::*;
use crate::convert_haplotype_database_to_vcf::{Options, convert};

/// The probe reference: chrA of 200 bases, chrB of 100 with a soft-masked
/// run.
const REF_FA: &str = ">chrA\n\
GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCG\n\
CTTAAGGGTTAAGTAAGTGTGATGCATACGCCTTTACTTGCTGTGTCCACCCCATCGGAC\n\
TGGCATTTTTATTACACTCAGAAACAGAACTCGGGTAATTTTGACAGGTCACGCAGAGGC\n\
GCGCCCTCCTGAAGTGCGTG\n\
>chrB\n\
GACACTCGCTATGAATCTCTGATTTACCCACTCTGCCAAActccagcgcggtcagttcca\n\
TCACCCTAAGTAACCGAATAATGCGTTCGCTCTATTGACT\n";
const REF_FAI: &str = "chrA\t200\t6\t60\t61\nchrB\t100\t216\t60\t61\n";
const REF_DICT: &str = "@HD\tVN:1.0\tSO:unsorted\n@SQ\tSN:chrA\tLN:200\n@SQ\tSN:chrB\tLN:100\n";

const HEADER: &str = "@HD\tVN:1.6\n@SQ\tSN:chrA\tLN:200\n@SQ\tSN:chrB\tLN:100\n";

const GOOD_TXT: &str = "@HD\tVN:1.5\tSO:coordinate\n@SQ\tSN:chrA\tLN:200\n@SQ\tSN:chrB\tLN:100\n@CO\tsynthetic map\n#CHROMOSOME\tPOSITION\tNAME\tMAJOR_ALLELE\tMINOR_ALLELE\tMAF\tANCHOR_SNP\tPANELS\nchrA\t30\trs2\tA\tG\t0.3\trs1\tp2,p1\nchrA\t10\trs1\tA\tT\t0.3\trs1\nchrA\t20\trs3\tT\tc\t0.25\trs1\tp1\n\nchrA\t50\trs4\tG\tA\t0.1\nchrB\t5\trs5\tC\tT\t0.45\t\t\nchrB\t45\trs6\tA\tG\t0.005\trs6\tp3\nchrB\t70\trs7\tA\tG\t0.123456789\trs6\nchrA\t100\trs9\tG\tC\t0.0000123\n";

/// Picard's VCF of `GOOD_TXT`, its `##reference` line aside.
const GOOD_VCF: &str = "##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n##FORMAT=<ID=PS,Number=1,Type=String,Description=\"Phase-set identifier for phased genotypes.\">\n##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele Frequency, for each ALT allele, in the same order as listed\">\n##contig=<ID=chrA,length=200>\n##contig=<ID=chrB,length=100>\n##reference=REF\n##source=HaplotypeMap::writeAsVcf\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHetGenotypeForPhasing\nchrA\t10\trs1\tT\tA\t.\t.\tAF=0.700\tGT:PS\t1|0:10\nchrA\t20\trs3\tT\tC\t.\t.\tAF=0.250\tGT:PS\t0|1:10\nchrA\t30\trs2\tG\tA\t.\t.\tAF=0.700\tGT:PS\t1|0:10\nchrA\t50\trs4\tG\tA\t.\t.\tAF=0.100\tGT\t0/1\nchrA\t100\trs9\tC\tG\t.\t.\tAF=1.000\tGT\t0/1\nchrB\t5\trs5\tT\tC\t.\t.\tAF=0.550\tGT\t0/1\nchrB\t45\trs6\tG\tA\t.\t.\tAF=0.995\tGT:PS\t1|0:45\nchrB\t70\trs7\tA\tG\t.\t.\tAF=0.123\tGT:PS\t0|1:45\n";

/// The records of Picard's convert of `GOOD_VCF` (rs9's AF read back as 1).
const ROUNDTRIP_RECORDS: &str = "chrA\t10\trs1\tT\tA\t.\t.\tAF=0.700\tGT:PS\t1|0:10\nchrA\t20\trs3\tT\tC\t.\t.\tAF=0.250\tGT:PS\t0|1:10\nchrA\t30\trs2\tG\tA\t.\t.\tAF=0.700\tGT:PS\t1|0:10\nchrA\t50\trs4\tG\tA\t.\t.\tAF=0.100\tGT\t0/1\nchrA\t100\trs9\tC\tG\t.\t.\tAF=1.00\tGT\t0/1\nchrB\t5\trs5\tT\tC\t.\t.\tAF=0.550\tGT\t0/1\nchrB\t45\trs6\tG\tA\t.\t.\tAF=0.995\tGT:PS\t1|0:45\nchrB\t70\trs7\tA\tG\t.\t.\tAF=0.123\tGT:PS\t0|1:45\n";

const VCF_HEADER: &str = "##fileformat=VCFv4.2\n##INFO=<ID=AF,Number=A,Type=Float,Description=\"x\">\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n##FORMAT=<ID=PS,Number=1,Type=String,Description=\"p\">\n##contig=<ID=chrA,length=200>\n##contig=<ID=chrB,length=100>\n";

/// A fresh directory per call: tests run on parallel threads, so two
/// calls with one name must not remove each other's files.
fn scratch(name: &str) -> PathBuf {
    static CALLS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let call = CALLS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-haplotype-map-{name}-{}-{call}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn put(dir: &Path, name: &str, text: &str) -> PathBuf {
    let path = dir.join(name);
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent).unwrap();
    }
    std::fs::write(&path, text).unwrap();
    path
}

/// The probe reference with its `.fai` and `.dict` in `dir`.
fn reference(dir: &Path) -> PathBuf {
    put(dir, "ref.fa.fai", REF_FAI);
    put(dir, "ref.dict", REF_DICT);
    put(dir, "ref.fa", REF_FA)
}

fn map_of(name: &str, text: &str) -> Result<HaplotypeMap> {
    let dir = scratch(name);
    HaplotypeMap::read(&put(&dir, "map.txt", text))
}

fn failure(name: &str, text: &str) -> String {
    map_of(name, text).unwrap_err().to_string()
}

fn rows(text: &str) -> String {
    format!("{HEADER}{text}")
}

/// Block names in map order, each with its SNP names in name order.
fn layout(map: &HaplotypeMap) -> Vec<Vec<String>> {
    map.blocks
        .iter()
        .map(|b| {
            b.snps_in_name_order()
                .unwrap()
                .iter()
                .map(|s| s.name.clone())
                .collect()
        })
        .collect()
}

fn run_convert(dir: &Path, input: &Path, output: &str, reference: &Path) -> Result<PathBuf> {
    let output = dir.join(output);
    convert(&Options {
        input: input.to_path_buf(),
        output: output.clone(),
        reference: reference.to_path_buf(),
        compression_level: 5,
        threads: 1,
    })?;
    Ok(output)
}

/// The VCF with its `##reference` line as `##reference=REF` after checking
/// it names `reference` as `file://` and the path.
fn with_reference_line(text: &str, reference: &str) -> String {
    let line = format!("##reference=file://{reference}\n");
    assert!(text.contains(&line), "no {line:?} in {text}");
    text.replace(&line, "##reference=REF\n")
}

fn records(text: &str) -> String {
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| format!("{l}\n"))
        .collect()
}

fn no_files(dir: &Path, name: &str) {
    for suffix in ["", ".idx", ".tbi"] {
        let path = dir.join(format!("{name}{suffix}"));
        assert!(!path.exists(), "{} was left", path.display());
    }
    let left: Vec<_> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|n| n.contains(".tmp") || n.starts_with('.'))
        .collect();
    assert!(left.is_empty(), "temporary files left: {left:?}");
}

#[test]
fn good_map_reads() {
    let map = map_of("good", GOOD_TXT).unwrap();
    assert_eq!(map.header.sequences.len(), 2);
    assert_eq!(map.blocks.len(), 5);
    let (b, s) = map.snp_at("chrA", 20).unwrap();
    let rs3 = map.snp((b, s));
    assert_eq!(
        (rs3.name.as_str(), rs3.allele1, rs3.allele2),
        ("rs3", b'T', b'C')
    );
    assert_eq!(rs3.maf, 0.25);
    assert_eq!(rs3.panels, ["p1"]);
    let rs2 = map.snp(map.snp_at("chrA", 30).unwrap());
    assert_eq!(rs2.panels, ["p2", "p1"]);
    let block = &map.blocks[b];
    assert_eq!(
        (block.maf, block.start, block.end, block.len()),
        (0.3, 10, 30, 3)
    );
    assert_eq!(block.snp(block.first_snp).name, "rs1");
    assert_eq!(block.freqs, [0.7 * 0.7, 0.7 * 0.3 * 2.0, 0.3 * 0.3]);
    let rs6 = map.haplotype_at("chrB", 70).unwrap();
    assert_eq!(map.blocks[rs6].maf, 0.005);
    assert_eq!(map.snp(map.snp_at("chrB", 70).unwrap()).maf, 0.123456789);
    let rs5 = map.snp(map.snp_at("chrB", 5).unwrap());
    assert!(rs5.panels.is_empty());
    assert_eq!(
        map.intervals(),
        [
            (0, 10),
            (0, 20),
            (0, 30),
            (0, 50),
            (0, 100),
            (1, 5),
            (1, 45),
            (1, 70)
        ]
    );
    assert_eq!(map.active_dictionary().len(), 2);
    assert_eq!(rs3.alleles_text(), "Tc");
    assert_eq!(
        rs3.genotypes,
        [
            DiploidGenotype::TT,
            DiploidGenotype::CT,
            DiploidGenotype::CC
        ]
    );
}

#[test]
fn gz_map_reads() {
    let dir = scratch("gz");
    let path = dir.join("map.txt.gz");
    let mut writer = noodles::bgzf::io::Writer::new(std::fs::File::create(&path).unwrap());
    writer.write_all(GOOD_TXT.as_bytes()).unwrap();
    writer.finish().unwrap();
    let map = HaplotypeMap::read(&path).unwrap();
    assert_eq!(map.blocks.len(), 5);
    assert_eq!(map.text(), map_of("gz-plain", GOOD_TXT).unwrap().text());
}

#[test]
fn crlf_and_comment_mid() {
    let crlf = "@HD\tVN:1.6\r\n@SQ\tSN:chrA\tLN:200\r\n@SQ\tSN:chrB\tLN:100\r\nchrA\t10\trs1\tA\tT\t0.3\r\n";
    let map = map_of("crlf", crlf).unwrap();
    assert_eq!(map.snp(map.snp_at("chrA", 10).unwrap()).maf, 0.3);
    let cr = crlf.replace("\r\n", "\r");
    assert_eq!(map_of("cr", &cr).unwrap().blocks.len(), 1);
    let comment = rows("# comment\nchrA\t10\trs1\tA\tT\t0.3\n   \nchrA\t20\trs3\tT\tC\t0.25\n");
    let map = map_of("commentmid", &comment).unwrap();
    assert_eq!(map.blocks.len(), 2);
}

#[test]
fn trailing_tabs_six_fields() {
    let map = map_of("trailing", &rows("chrA\t10\trs1\tA\tT\t0.3\t\t\t\n")).unwrap();
    assert_eq!(layout(&map), [["rs1"]]);
    assert_eq!(text::java_split("a\t\tb\t\t", '\t'), ["a", "", "b"]);
    assert_eq!(text::java_split("", '\t'), [""]);
    assert!(text::java_split(",", ',').is_empty());
}

#[test]
fn header_only_empty_map() {
    let map = map_of("headeronly", HEADER).unwrap();
    assert!(map.blocks.is_empty());
    assert_eq!(map.text(), format!("{HEADER}{}\n", write::COLUMNS_LINE));
}

#[test]
fn blocks_in_java_order() {
    // HashMap<String, _> orders, from String.hashCode: rs1 rs4 rs6 rs5 rs9
    // for the anchors and rs2 rs1 rs3 for one block's names.
    let map = map_of("order", GOOD_TXT).unwrap();
    assert_eq!(
        layout(&map),
        vec![
            vec!["rs2", "rs1", "rs3"],
            vec!["rs4"],
            vec!["rs6", "rs7"],
            vec!["rs5"],
            vec!["rs9"],
        ]
    );
    let split = rows(
        "chrA\t10\trsA\tA\tT\t0.3\nchrA\t150\trsB\tA\tT\t0.3\trsA\nchrA\t160\trsC\tA\tT\t0.3\trsA\n",
    );
    assert_eq!(
        layout(&map_of("splitblock", &split).unwrap()),
        [["rsB", "rsA", "rsC"]]
    );
}

#[test]
fn anchor_later_in_file() {
    let map = map_of(
        "anchorlater",
        &rows("chrA\t10\trs1\tA\tT\t0.3\trs3\nchrA\t20\trs3\tT\tC\t0.25\trs3\n"),
    )
    .unwrap();
    assert_eq!(map.blocks.len(), 1);
    assert_eq!(map.blocks[0].maf, 0.25);
    assert_eq!(map.blocks[0].len(), 2);
}

#[test]
fn dupname_replaces() {
    let map = map_of(
        "dupname",
        &rows("chrA\t10\trs1\tA\tT\t0.3\nchrA\t20\trs1\tC\tT\t0.3\n"),
    )
    .unwrap();
    assert_eq!(map.blocks.len(), 1);
    assert!(map.snp_at("chrA", 10).is_none());
    assert_eq!(map.snp(map.snp_at("chrA", 20).unwrap()).allele1, b'C');
}

#[test]
fn dupname_block_replaces() {
    let map = map_of(
        "dupname_block",
        &rows("chrA\t10\trs1\tA\tT\t0.3\nchrA\t20\trs3\tC\tT\t0.3\trs1\nchrA\t30\trs3\tA\tG\t0.3\trs1\n"),
    )
    .unwrap();
    let block = &map.blocks[0];
    assert_eq!(block.len(), 2);
    assert_eq!((block.start, block.end), (10, 30));
    assert_eq!(block.snp_named("rs3").unwrap().pos, 30);
    assert!(map.snp_at("chrA", 20).is_none());
}

#[test]
fn bb_reads_as_ac_sum() {
    let map = map_of("bb", &rows("chrA\t10\trs1\tB\tB\t0.3\n")).unwrap();
    let snp = map.snp(map.snp_at("chrA", 10).unwrap());
    assert_eq!((snp.allele1, snp.allele2), (b'B', b'B'));
    assert_eq!(snp.genotypes, [DiploidGenotype::AC; 3]);
}

#[test]
fn long_allele_first_char() {
    let map = map_of("longallele", &rows("chrA\t10\trs1\tAG\tTC\t0.3\n")).unwrap();
    let snp = map.snp(map.snp_at("chrA", 10).unwrap());
    assert_eq!((snp.allele1, snp.allele2), (b'A', b'T'));
}

#[test]
fn low_byte_of_wide_char() {
    let map = map_of("wide", &rows("chrA\t10\trs1\t\u{141}\tT\t0.3\n")).unwrap();
    assert_eq!(map.snp(map.snp_at("chrA", 10).unwrap()).allele1, b'A');
    assert_eq!(first_byte("\u{1F600}"), Some(0x3D));
}

#[test]
fn text_errors() {
    let dir = scratch("noheader");
    let path = put(&dir, "noheader.txt", "chrA\t10\trs1\tA\tT\t0.3\n");
    assert_eq!(
        HaplotypeMap::read(&path).unwrap_err().to_string(),
        format!("Haplotype map file must contain header: {}", path.display())
    );
    let cases: &[(&str, String, &str)] = &[
        (
            "badheader",
            "@HD\tVN:1.6\n@SQ\tSN:chrA\tLN:abc\n@SQ\tSN:chrB\tLN:100\nchrB\t5\trs5\tC\tT\t0.3\n"
                .to_owned(),
            "For input string: \"abc\"",
        ),
        (
            "five",
            rows("chrA\t10\trs1\tA\tT\n"),
            "Invalid haplotype map record contains 5 fields: chrA\t10\trs1\tA\tT",
        ),
        (
            "nine",
            rows("chrA\t10\trs1\tA\tT\t0.3\trs1\tp\tx\n"),
            "Invalid haplotype map record contains 9 fields: chrA\t10\trs1\tA\tT\t0.3\trs1\tp\tx",
        ),
        (
            "badpos",
            rows("chrA\t1x\trs1\tA\tT\t0.3\n"),
            "For input string: \"1x\"",
        ),
        (
            "postab",
            rows("chrA\t 10\trs1\tA\tT\t0.3\n"),
            "For input string: \" 10\"",
        ),
        (
            "emptyallele",
            rows("chrA\t10\trs1\t\tT\t0.3\n"),
            "Haplotype map record has an empty allele field: chrA\t10\trs1\t\tT\t0.3",
        ),
        (
            "badmaf",
            rows("chrA\t10\trs1\tA\tT\tabc\n"),
            "For input string: \"abc\"",
        ),
        (
            "nn",
            rows("chrA\t10\trs1\tN\tN\t0.3\n"),
            "Unknown genotype string [NN], any pair of ACTG case insensitive is acceptable",
        ),
        (
            "nn_lower",
            rows("chrA\t10\trs1\tA\tn\t0.3\n"),
            "Unknown genotype string [An], any pair of ACTG case insensitive is acceptable",
        ),
        (
            "noanchor",
            rows("chrA\t10\trs1\tA\tT\t0.3\trsX\n"),
            "No haplotype found for anchor snp rsX",
        ),
        (
            "crosschrom",
            rows("chrA\t10\trs1\tA\tT\t0.3\nchrB\t5\trs5\tC\tT\t0.3\trs1\n"),
            "Snp chromosome chrB does not agree with chromosome of existing snp(s): chrA",
        ),
        (
            "duplocus",
            rows("chrA\t10\trs1\tA\tT\t0.3\nchrA\t10\trs2\tA\tT\t0.3\n"),
            "Same snp name cannot be used twicechrA:10",
        ),
        (
            "nocontig",
            rows("chrZ\t10\trs1\tA\tT\t0.3\n"),
            "Cannot add interval chrZ:10-10\t+\trs1, contig not in header",
        ),
        (
            "spaces",
            rows("chrA \t10\trs1\tA\tT\t0.3\n"),
            "Cannot add interval chrA :10-10\t+\trs1, contig not in header",
        ),
    ];
    for (name, text, message) in cases {
        assert_eq!(failure(name, text), *message, "{name}");
    }
}

#[test]
fn qmaf_parses() {
    let map = map_of(
        "qmaf",
        &rows("chrA\t10\trs1\tA\tT\t?\nchrA\t20\trs3\tT\tC\t1e-25\nchrA\t30\trs2\tA\tG\t-0.5\nchrA\t50\trs4\tG\tA\tInfinity\nchrA\t60\trs5\tG\tA\t-?\n"),
    )
    .unwrap();
    let maf = |pos| map.snp(map.snp_at("chrA", pos).unwrap()).maf;
    assert!(maf(10).is_nan() && maf(60).is_nan());
    assert_eq!((maf(20), maf(30), maf(50)), (1e-25, -0.5, f64::INFINITY));
}

#[test]
fn vcf_sites_only_singletons() {
    let dir = scratch("sitesonly");
    let text = format!(
        "{VCF_HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchrA\t10\trs1\tA\tT\t.\t.\tAF=0.3\nchrA\t20\trs3\tC\tT\t.\t.\tAF=0.25\n"
    );
    let map = HaplotypeMap::read(&put(&dir, "sitesonly.vcf", &text)).unwrap();
    assert_eq!(map.blocks.len(), 2);
    let rs3 = map.snp(map.snp_at("chrA", 20).unwrap());
    assert_eq!((rs3.allele1, rs3.allele2, rs3.maf), (b'C', b'T', 0.25));
    let output = run_convert(
        &dir,
        &put(&dir, "sitesonly.vcf", &text),
        "o.vcf",
        &reference(&dir),
    )
    .unwrap();
    assert_eq!(
        records(&std::fs::read_to_string(output).unwrap()),
        "chrA\t10\trs1\tT\tA\t.\t.\tAF=0.700\tGT\t0/1\nchrA\t20\trs3\tT\tC\t.\t.\tAF=0.750\tGT\t0/1\n"
    );
}

#[test]
fn vcf_ps_blocks() {
    let dir = scratch("psblocks");
    let text = format!(
        "{VCF_HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\nchrA\t10\trs1\tA\tT\t.\t.\tAF=0.3\tGT:PS\t1|0:7\nchrA\t20\trs3\tC\tT\t.\t.\tAF=0.25\tGT:PS\t0|1:7\nchrA\t30\t.\tA\tG\t.\t.\tAF=0.3\tGT\t0/1\n"
    );
    let input = put(&dir, "psblocks.vcf", &text);
    let map = HaplotypeMap::read(&input).unwrap();
    // HashMap order of Synthetic_chrA_30 and PhaseSet_chrA_7.
    assert_eq!(layout(&map), [vec!["."], vec!["rs1", "rs3"]]);
    assert_eq!(map.blocks[1].maf, 0.7);
    let output = run_convert(&dir, &input, "o.vcf", &reference(&dir)).unwrap();
    assert_eq!(
        records(&std::fs::read_to_string(output).unwrap()),
        "chrA\t10\trs1\tT\tA\t.\t.\tAF=0.700\tGT:PS\t0|1:10\nchrA\t20\trs3\tT\tC\t.\t.\tAF=0.750\tGT:PS\t1|0:10\nchrA\t30\t.\tG\tA\t.\t.\tAF=0.700\tGT\t0/1\n"
    );
}

#[test]
fn vcf_swapped_genotype() {
    let dir = scratch("swapped");
    let text = format!(
        "{VCF_HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\nchrA\t10\trs1\tA\tT\t.\t.\tAF=0.25\tGT\t1/0\n"
    );
    let map = HaplotypeMap::read(&put(&dir, "s.vcf", &text)).unwrap();
    let snp = map.snp(map.snp_at("chrA", 10).unwrap());
    assert_eq!((snp.allele1, snp.allele2, snp.maf), (b'T', b'A', 0.75));
}

#[test]
fn vcf_errors() {
    let dir = scratch("verr");
    let header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n";
    let nocontig = put(
        &dir,
        "nocontig.vcf",
        &format!("##fileformat=VCFv4.2\n{header}chrA\t10\trs1\tA\tT\t.\t.\tAF=0.3\tGT\t0/1\n"),
    );
    assert_eq!(
        HaplotypeMap::read(&nocontig).unwrap_err().to_string(),
        format!(
            "Haplotype map VCF file must contain header: {}",
            nocontig.display()
        )
    );
    let two = put(
        &dir,
        "twosamples.vcf",
        &format!(
            "{VCF_HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\nchrA\t10\trs1\tA\tT\t.\t.\tAF=0.3\tGT\t0/1\t0/1\n"
        ),
    );
    assert_eq!(
        HaplotypeMap::read(&two).unwrap_err().to_string(),
        format!(
            "Haplotype map VCF file must contain at most one sample: {}",
            two.display()
        )
    );
    let header_only_two = put(
        &dir,
        "twoheader.vcf",
        &format!("{VCF_HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"),
    );
    assert!(
        HaplotypeMap::read(&header_only_two)
            .unwrap()
            .blocks
            .is_empty()
    );
    for (name, record, message) in [
        (
            "multi",
            "chrA\t10\trs1\tA\tT,G\t.\t.\tAF=0.3,0.1\tGT\t0/1",
            "Haplotype map VCF file must contain exactly one alternate allele per site: chrA:10",
        ),
        (
            "indel",
            "chrA\t10\trs1\tA\tAT\t.\t.\tAF=0.3\tGT\t0/1",
            "Haplotype map VCF file must contain only SNPs: chrA:10",
        ),
        (
            "noaf",
            "chrA\t10\trs1\tA\tT\t.\t.\t.\tGT\t0/1",
            "Haplotype map VCF Variants must have an 'AF' INFO field: chrA:10",
        ),
        (
            "phasednops",
            "chrA\t10\trs1\tA\tT\t.\t.\tAF=0.3\tGT\t0|1",
            "Haplotype map VCF Variants' genotypes that are phased must have a PhaseSet (PS) at \
             chrA:10",
        ),
        (
            "phasedhom",
            "chrA\t10\trs1\tA\tT\t.\t.\tAF=0.3\tGT:PS\t1|1:10",
            "Haplotype map VCF Variants' genotypes that are phased must be HET at chrA:10",
        ),
    ] {
        let path = put(
            &dir,
            &format!("{name}.vcf"),
            &format!("{VCF_HEADER}{header}{record}\n"),
        );
        assert_eq!(
            HaplotypeMap::read(&path).unwrap_err().to_string(),
            message,
            "{name}"
        );
    }
    let bgz = put(
        &dir,
        "map.vcf.bgz",
        &format!("{VCF_HEADER}{header}chrA\t10\trs1\tA\tT\t.\t.\tAF=0.3\tGT\t0/1\n"),
    );
    assert_eq!(
        HaplotypeMap::read(&bgz).unwrap_err().to_string(),
        format!("Haplotype map file must contain header: {}", bgz.display())
    );
}

#[test]
fn write_text_equals_lifted_header_form() {
    let dir = scratch("write");
    let mut map = map_of("write-read", GOOD_TXT).unwrap();
    map.header = Header::new(vec![
        Sequence::new("chrA", 200),
        Sequence::new("chrB", 100),
        Sequence::new("chrC", 150),
    ]);
    let expected = "@HD\tVN:1.6\n@SQ\tSN:chrA\tLN:200\n@SQ\tSN:chrB\tLN:100\n@SQ\tSN:chrC\tLN:150\n\
#CHROMOSOME\tPOSITION\tNAME\tMAJOR_ALLELE\tMINOR_ALLELE\tMAF\tANCHOR_SNP\tPANELS\n\
chrA\t10\trs1\tA\tT\t0.3\t\t\n\
chrA\t20\trs3\tT\tC\t0.25\trs1\tp1\n\
chrA\t30\trs2\tA\tG\t0.3\trs1\tp1,p2\n\
chrA\t50\trs4\tG\tA\t0.1\t\t\n\
chrA\t100\trs9\tG\tC\t0.000012\t\t\n\
chrB\t5\trs5\tC\tT\t0.45\t\t\n\
chrB\t45\trs6\tA\tG\t0.005\t\tp3\n\
chrB\t70\trs7\tA\tG\t0.123457\trs6\t\n";
    assert_eq!(map.text(), expected);
    let path = dir.join("out.txt");
    map.write_text(&path, &[]).unwrap();
    assert_eq!(std::fs::read_to_string(&path).unwrap(), expected);
    let gz = dir.join("out.txt.gz");
    map.write_text(&gz, &[]).unwrap();
    assert_eq!(HaplotypeMap::read(&gz).unwrap().text(), expected);
    // The header keeps every @SQ attribute; MAFs print as FormatUtil does.
    let qmaf = map_of(
        "write-qmaf",
        "@HD\tVN:1.5\n@SQ\tSN:chrA\tLN:200\tM5:659a\tUR:file:///r.fa\nchrA\t10\trs1\tA\tT\t?\nchrA\t20\trs3\tT\tC\t1e-25\nchrA\t30\trs2\tA\tG\t-0.5\nchrA\t50\trs4\tG\tA\tInfinity\n",
    )
    .unwrap();
    assert_eq!(
        qmaf.text(),
        "@HD\tVN:1.6\n@SQ\tSN:chrA\tLN:200\tM5:659a\tUR:file:///r.fa\n#CHROMOSOME\tPOSITION\tNAME\tMAJOR_ALLELE\tMINOR_ALLELE\tMAF\tANCHOR_SNP\tPANELS\nchrA\t10\trs1\tA\tT\t?\t\t\nchrA\t20\trs3\tT\tC\t0\t\t\nchrA\t30\trs2\tA\tG\t-0.5\t\t\nchrA\t50\trs4\tG\tA\t?\t\t\n"
    );
}

#[test]
fn vcf_equals_good() {
    let dir = scratch("vcf-good");
    let reference = reference(&dir);
    let input = put(&dir, "good.txt", GOOD_TXT);
    let output = run_convert(&dir, &input, "good.vcf", &reference).unwrap();
    let text = std::fs::read_to_string(&output).unwrap();
    assert_eq!(
        with_reference_line(&text, &reference.to_string_lossy()),
        GOOD_VCF
    );
    assert!(dir.join("good.vcf.idx").is_file());
    assert!(!dir.join("good.vcf.md5").exists());
}

#[test]
fn vcf_gz_equals_good_gz() {
    let dir = scratch("vcf-gz");
    let reference = reference(&dir);
    let input = put(&dir, "good.txt", GOOD_TXT);
    let output = run_convert(&dir, &input, "good.vcf.gz", &reference).unwrap();
    let mut text = String::new();
    std::io::Read::read_to_string(
        &mut crate::gzip::GzipReader::new(std::io::BufReader::new(
            std::fs::File::open(&output).unwrap(),
        )),
        &mut text,
    )
    .unwrap();
    assert_eq!(records(&text), records(GOOD_VCF));
    let tbi = dir.join("good.vcf.gz.tbi");
    let mut index = Vec::new();
    std::io::Read::read_to_end(
        &mut crate::gzip::GzipReader::new(std::io::BufReader::new(
            std::fs::File::open(&tbi).unwrap(),
        )),
        &mut index,
    )
    .unwrap();
    assert_eq!(&index[..4], b"TBI\x01");
    assert_eq!(&index[36..46], b"chrA\0chrB\0");
}

#[test]
fn ref_allele_goes_to_alt() {
    let dir = scratch("refalt");
    let input = put(&dir, "m.txt", &rows("chrA\t10\trs1\tA\tT\t0.3\n"));
    let output = run_convert(&dir, &input, "o.vcf", &reference(&dir)).unwrap();
    assert_eq!(
        records(&std::fs::read_to_string(output).unwrap()),
        "chrA\t10\trs1\tT\tA\t.\t.\tAF=0.700\tGT\t0/1\n"
    );
}

#[test]
fn af_formats() {
    use crate::vcf::format_vcf_double;
    let printed: Vec<String> = [0.7, 0.995, 0.123456789, 1.0 - 0.0000123, 1.0, 1e-25, 1.5]
        .into_iter()
        .chain([f64::NAN, f64::INFINITY])
        .map(format_vcf_double)
        .collect();
    assert_eq!(
        printed,
        [
            "0.700", "0.995", "0.123", "1.000", "1.00", "0.00", "1.50", "NaN", "Infinity"
        ]
    );
    let dir = scratch("qmaf-vcf");
    let input = put(
        &dir,
        "qmaf.txt",
        &rows(
            "chrA\t10\trs1\tA\tT\t?\nchrA\t20\trs3\tT\tC\t1e-25\nchrA\t30\trs2\tA\tG\t-0.5\nchrA\t50\trs4\tG\tA\tInfinity\n",
        ),
    );
    let output = run_convert(&dir, &input, "qmaf.vcf", &reference(&dir)).unwrap();
    assert_eq!(
        records(&std::fs::read_to_string(output).unwrap()),
        "chrA\t10\trs1\tT\tA\t.\t.\tAF=NaN\tGT\t0/1\nchrA\t20\trs3\tT\tC\t.\t.\tAF=0.00\tGT\t0/1\nchrA\t30\trs2\tG\tA\t.\t.\tAF=1.50\tGT\t0/1\nchrA\t50\trs4\tG\tA\t.\t.\tAF=Infinity\tGT\t0/1\n"
    );
}

#[test]
fn roundtrip_af_one() {
    let dir = scratch("roundtrip");
    let reference = reference(&dir);
    let input = put(&dir, "good.vcf", &GOOD_VCF.replace("##reference=REF\n", ""));
    let output = run_convert(&dir, &input, "rt.vcf", &reference).unwrap();
    assert_eq!(
        records(&std::fs::read_to_string(output).unwrap()),
        ROUNDTRIP_RECORDS
    );
}

#[test]
fn assembly_from_name() {
    let dir = scratch("assembly");
    let reference = reference(&dir);
    let linked = dir.join("ref_hg19.fa");
    std::os::unix::fs::symlink(&reference, &linked).unwrap();
    std::os::unix::fs::symlink(dir.join("ref.fa.fai"), dir.join("ref_hg19.fa.fai")).unwrap();
    std::os::unix::fs::symlink(dir.join("ref.dict"), dir.join("ref_hg19.dict")).unwrap();
    let input = put(&dir, "good.txt", GOOD_TXT);
    let output = run_convert(&dir, &input, "o.vcf", &linked).unwrap();
    let text = std::fs::read_to_string(output).unwrap();
    assert!(
        text.contains("##contig=<ID=chrA,length=200,assembly=hg19>\n"),
        "{text}"
    );
    for (name, assembly) in [
        ("x_b37_v37.fa", Some("b37")),
        ("hs_v37.fa", Some("b37")),
        ("b36.fa", Some("b36")),
        ("hg18hg19.fa", Some("hg18")),
        ("hg38.fa", Some("hg38")),
        ("grch38.fa", None),
    ] {
        assert_eq!(write::reference_assembly(name), assembly, "{name}");
    }
}

#[test]
fn reference_line_unnormalized() {
    let dir = scratch("unnormalized");
    reference(&dir);
    std::fs::create_dir_all(dir.join("err")).unwrap();
    let given = dir.join("err/../ref.fa");
    let input = put(&dir, "good.txt", GOOD_TXT);
    let output = run_convert(&dir, &input, "o.vcf", &given).unwrap();
    let text = std::fs::read_to_string(output).unwrap();
    assert_eq!(
        with_reference_line(&text, &given.to_string_lossy()),
        GOOD_VCF
    );
}

#[test]
fn refmismatch_fails_without_file() {
    let dir = scratch("refmismatch");
    let input = put(&dir, "m.txt", &rows("chrA\t10\trs1\tC\tG\t0.3\n"));
    let error = run_convert(&dir, &input, "o.vcf", &reference(&dir)).unwrap_err();
    assert_eq!(
        error.to_string(),
        "One of the two alleles should agree with the reference: chrA:10"
    );
    no_files(&dir, "o.vcf");
}

#[test]
fn past_contig_end_fails_without_file() {
    let dir = scratch("past");
    let input = put(&dir, "m.txt", &rows("chrA\t250\trs1\tA\tC\t0.3\n"));
    let error = run_convert(&dir, &input, "o.vcf", &reference(&dir)).unwrap_err();
    assert_eq!(error.to_string(), "Query asks for data past end of contig");
    no_files(&dir, "o.vcf");
}

#[test]
fn aa_duplicate_allele_fails() {
    let dir = scratch("aa");
    let input = put(&dir, "m.txt", &rows("chrA\t10\trs1\tA\tA\t0.3\n"));
    let error = run_convert(&dir, &input, "o.vcf", &reference(&dir)).unwrap_err();
    assert_eq!(
        error.to_string(),
        "Duplicate allele added to VariantContext: A"
    );
    no_files(&dir, "o.vcf");
}

#[test]
fn bcf_refused_before_any_file() {
    let dir = scratch("bcf");
    let input = put(&dir, "good.txt", GOOD_TXT);
    let error = run_convert(&dir, &input, "o.bcf", &reference(&dir)).unwrap_err();
    assert_eq!(error.to_string(), write::BCF_REFUSAL);
    no_files(&dir, "o.bcf");
}

#[test]
fn no_dict_plain_vcf_refused() {
    let dir = scratch("nodict");
    put(&dir, "ref.fa.fai", REF_FAI);
    let reference = put(&dir, "ref.fa", REF_FA);
    let input = put(&dir, "good.txt", GOOD_TXT);
    let error = run_convert(&dir, &input, "o.vcf", &reference).unwrap_err();
    assert_eq!(
        error.to_string(),
        "A reference dictionary is required for creating Tribble indices on the fly"
    );
    no_files(&dir, "o.vcf");
    // A .vcf.gz needs no .dict.
    let output = run_convert(&dir, &input, "o.vcf.gz", &reference).unwrap();
    assert!(output.is_file() && dir.join("o.vcf.gz.tbi").is_file());
}

#[test]
fn no_fai_problem_writing() {
    let dir = scratch("nofai");
    put(&dir, "ref.dict", REF_DICT);
    let reference = put(&dir, "ref.fa", REF_FA);
    let input = put(&dir, "good.txt", GOOD_TXT);
    let output = dir.join("o.vcf");
    let error = run_convert(&dir, &input, "o.vcf", &reference).unwrap_err();
    assert_eq!(
        error.to_string(),
        format!("Problem writing haplotype map to {}", output.display())
    );
    no_files(&dir, "o.vcf");
}

#[test]
fn map_errors_come_before_reference_errors() {
    let dir = scratch("error-order");
    put(&dir, "ref.fa", REF_FA);
    let input = put(&dir, "m.txt", &rows("chrA\t10\trs1\tN\tN\t0.3\n"));
    let error = run_convert(&dir, &input, "o.txt", &dir.join("ref.fa")).unwrap_err();
    assert!(
        error
            .to_string()
            .starts_with("Unknown genotype string [NN]"),
        "{error}"
    );
}

#[test]
fn missing_input_is_htsjdks_sentence() {
    let dir = scratch("missing");
    let error = run_convert(&dir, &dir.join("none.txt"), "o.vcf", &reference(&dir)).unwrap_err();
    assert_eq!(
        error.to_string(),
        format!(
            "Cannot read non-existent file: file://{}",
            dir.join("none.txt").display()
        )
    );
}

#[test]
fn unknown_output_name_is_htsjdks_sentence() {
    let dir = scratch("txt-output");
    let input = put(&dir, "good.txt", GOOD_TXT);
    let error = run_convert(&dir, &input, "o.txt", &reference(&dir)).unwrap_err();
    assert_eq!(error.to_string(), write::NO_FORMAT);
    no_files(&dir, "o.txt");
}

/// Eleven names with one `String.hashCode` ("Aa" and "BB" hash alike): the
/// ninth and tenth double the table, the eleventh turns their bin into a
/// tree, whose order bammetrics does not model.
fn colliding_names() -> Vec<String> {
    (0..11u32)
        .map(|i| {
            (0..4)
                .map(|bit| if i >> bit & 1 == 1 { "BB" } else { "Aa" })
                .collect()
        })
        .collect()
}

#[test]
fn tree_bin_of_anchors_refused() {
    let names = colliding_names();
    let hashes: Vec<i32> = names
        .iter()
        .map(|n| crate::java::string_hash_code(n))
        .collect();
    assert!(hashes.iter().all(|&h| h == hashes[0]));
    let lines: String = names
        .iter()
        .enumerate()
        .map(|(i, n)| format!("chrA\t{}\t{n}\tA\tG\t0.3\n", i + 1))
        .collect();
    let error = failure("tree_anchors", &rows(&lines));
    assert_eq!(
        error,
        "11 haplotype block anchor names: Picard's order of them depends on a HashMap tree \
         bin, which bammetrics does not reproduce"
    );
}

#[test]
fn tree_bin_of_block_snps_refused() {
    let names = colliding_names();
    let lines: String = names
        .iter()
        .enumerate()
        .map(|(i, n)| {
            let anchor = &names[0];
            format!("chrA\t{}\t{n}\tA\tG\t0.3\t{anchor}\n", i + 1)
        })
        .collect();
    let error = failure("tree_snps", &rows(&lines));
    assert_eq!(
        error,
        "11 SNP names in one haplotype block: Picard's order of them depends on a HashMap \
         tree bin, which bammetrics does not reproduce"
    );
    // Ten names fit list bins.
    let ten: String = lines.lines().take(10).map(|l| format!("{l}\n")).collect();
    assert_eq!(
        map_of("tree_snps_ten", &rows(&ten)).unwrap().blocks[0].len(),
        10
    );
}

#[test]
fn scratch_gives_each_call_its_own_directory() {
    let first = scratch("same");
    std::fs::write(first.join("kept.txt"), "x").unwrap();
    let second = scratch("same");
    assert_ne!(first, second);
    assert!(first.join("kept.txt").exists());
}
