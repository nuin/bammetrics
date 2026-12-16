use super::*;

const VCF: &str = "##fileformat=VCFv4.2\n\
##contig=<ID=c1,length=1000>\n\
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"ac\">\n\
##INFO=<ID=AF,Number=A,Type=Float,Description=\"af\">\n\
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"an\">\n\
##INFO=<ID=ALLELE_A,Number=1,Type=String,Description=\"a\">\n\
##INFO=<ID=ALLELE_B,Number=1,Type=String,Description=\"b\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
##FORMAT=<ID=IGC,Number=1,Type=Float,Description=\"i\">\n\
##zcallVersion=0.9\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
c1\t10\trs1\tC\tA\t.\t.\tALLELE_A=C*;ALLELE_B=A\tGT:IGC\t0/1:0.9\n\
c1\t20\trs2\tG\tT\t.\t.\tALLELE_A=G*;ALLELE_B=T\tGT:IGC\t1/1:0.8\n";

fn scratch(name: &str) -> PathBuf {
    use std::os::unix::fs::DirBuilderExt;
    let dir = std::env::temp_dir().join(format!("bammetrics-zcall-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::DirBuilder::new()
        .mode(0o700)
        .create(&dir)
        .expect("scratch dir");
    dir
}

fn options(dir: &Path, ped: &str, thresholds: &str) -> Options {
    for (name, text) in [
        ("in.vcf", VCF),
        ("a.ped", ped),
        ("a.map", "1 rs1 0 10\n1 rs2 0 20\n"),
        ("t.txt", thresholds),
    ] {
        std::fs::write(dir.join(name), text).expect("input");
    }
    Options {
        vcf: dir.join("in.vcf"),
        ped: dir.join("a.ped"),
        map: dir.join("a.map"),
        thresholds: dir.join("t.txt"),
        version: "1.0".to_owned(),
        output: dir.join("o.vcf"),
        compression_level: 5,
        threads: 1,
    }
}

#[test]
fn records_are_zcalled_and_the_header_gains_its_lines() {
    let dir = scratch("ok");
    let opts = options(
        &dir,
        "f i 0 0 0 0 A B B B\n",
        "rs1\t0.5\t0.25\nrs2\tNA\tNA\n",
    );
    assert_eq!(merge(&opts).expect("writes"), 2);
    let text = std::fs::read_to_string(&opts.output).expect("written");
    let lines: Vec<&str> = text.lines().collect();
    // The input's zcallVersion stays; the other five lines are added.
    assert!(lines.contains(&"##zcallVersion=0.9"));
    assert!(lines.contains(&"##zcallThresholds=t.txt"));
    assert!(lines.iter().any(|l| l.starts_with("##INFO=<ID=zthresh_X,")));
    assert!(lines.iter().any(|l| l.starts_with("##FORMAT=<ID=GTA,")));
    let body: Vec<&str> = lines
        .iter()
        .filter(|l| !l.starts_with('#'))
        .copied()
        .collect();
    assert_eq!(
        body,
        [
            "c1\t10\trs1\tC\tA\t.\t.\tAC=1;AF=0.500;ALLELE_A=C*;ALLELE_B=A;AN=2;zthresh_X=0.5;zthresh_Y=0.25\tGT:GTA:GTZ:IGC\t0/1:0/1:0/1:0.9",
            "c1\t20\trs2\tG\tT\t.\t.\tAC=2;AF=1.00;ALLELE_A=G*;ALLELE_B=T;AN=2;zthresh_X=.;zthresh_Y=.\tGT:GTA:GTZ:IGC\t1/1:1/1:1/1:0.8",
        ]
    );
    assert!(dir.join("o.vcf.idx").exists());
    std::fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn a_failure_leaves_no_file_and_keeps_an_earlier_output() {
    let dir = scratch("fail");
    let opts = options(&dir, "f i 0 0 0 0 A B Q B\n", "rs1\t0.5\t0.25\n");
    std::fs::write(&opts.output, "earlier").expect("earlier");
    let error = merge(&opts).expect_err("fails");
    assert!(
        error
            .to_string()
            .contains("picard.PicardException: Illegal allele: Q"),
        "{error}"
    );
    assert_eq!(
        std::fs::read_to_string(&opts.output).expect("kept"),
        "earlier"
    );
    assert!(!dir.join("o.vcf.idx").exists());
    std::fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn the_output_may_not_be_an_input() {
    let dir = scratch("same");
    let mut opts = options(&dir, "f i 0 0 0 0 A B B B\n", "rs1\t0.5\t0.25\n");
    opts.output = opts.ped.clone();
    assert!(merge(&opts).is_err());
    assert_eq!(
        std::fs::read_to_string(&opts.ped).expect("kept"),
        "f i 0 0 0 0 A B B B\n"
    );
    std::fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn a_missing_side_file_is_picards_sentence() {
    let dir = scratch("missing");
    let mut opts = options(&dir, "f i 0 0 0 0 A B B B\n", "x\t1\t2\n");
    opts.map = dir.join("none.map");
    let error = merge(&opts).expect_err("fails").to_string();
    assert!(
        error.starts_with("Cannot read non-existent file: file:///"),
        "{error}"
    );
    std::fs::remove_dir_all(dir).expect("clean");
}
