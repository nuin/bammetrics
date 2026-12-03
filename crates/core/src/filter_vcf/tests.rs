use super::*;
use std::path::Path;

const META: &str = "##fileformat=VCFv4.2\n\
##FILTER=<ID=LowQual,Description=\"l\">\n\
##INFO=<ID=FS,Number=1,Type=Float,Description=\"f\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n\
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">\n";
const CONTIGS: &str = "##contig=<ID=c1,length=5000>\n##contig=<ID=c2,length=3000>\n";
const BODY: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tB\tA\n\
c1\t10\t.\tA\tC\t50\tLowQual\tFS=70\tGT:AD:GQ:DP\t0/1:2,18:30:20\t0/0:9,0:30:20\n\
c1\t20\t.\tA\tC\t50\t.\t.\tGT:GQ:DP\t0/1:3:3\t./.:.:.\n";

fn scratch(name: &str) -> PathBuf {
    use std::os::unix::fs::DirBuilderExt;
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-filter-vcf-{}-{name}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::DirBuilder::new()
        .mode(0o700)
        .create(&dir)
        .expect("scratch dir");
    dir
}

fn options(input: &Path, output: &Path, index: bool) -> Options {
    Options {
        input: input.to_path_buf(),
        output: output.to_path_buf(),
        thresholds: Thresholds {
            min_ab: 0.3,
            min_dp: 5,
            min_gq: 10,
            ..Thresholds::default()
        },
        writer: WriterOptions {
            create_index: index,
            index_given: true,
            compression_level: 5,
            threads: 1,
        },
        allow_missing: false,
    }
}

fn read(path: &Path) -> String {
    let mut lines = VcfLines::open(path).expect("opens");
    let mut text = lines.header().text();
    let mut line = String::new();
    while lines.next_line(&mut line).expect("reads") {
        text.push_str(&line);
        text.push('\n');
    }
    text
}

#[test]
fn every_record_is_filtered_and_the_header_gains_the_lines() {
    let dir = scratch("plain");
    let input = dir.join("in.vcf");
    std::fs::write(&input, format!("{META}{CONTIGS}{BODY}")).expect("input");
    let out = dir.join("out.vcf");
    assert_eq!(filter_vcf(&options(&input, &out, true)).expect("writes"), 2);
    let text = read(&out);
    for line in [
        "##FILTER=<ID=AllGtsFiltered,Description=\"Site filtered out because all genotypes are filtered out.\">\n",
        "##FILTER=<ID=AlleleBalance,Description=\"Heterozygote allele balance below required threshold.\">\n",
        "##FILTER=<ID=StrandBias,Description=\"Site exhibits excessive allele/strand correlation.\">\n",
        "##FILTER=<ID=LowQD,Description=\"Site exhibits QD value below a hard limit.\">\n",
        "##FORMAT=<ID=FT,Number=.,Type=String,Description=\"Genotype filters.\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tB\tA\n",
        "c1\t10\t.\tA\tC\t50\tAlleleBalance\tFS=70\tGT:AD:DP:GQ\t0/1:2,18:20:30\t0/0:9,0:20:30\n",
        "c1\t20\t.\tA\tC\t50\tAllGtsFiltered\t.\tGT:DP:FT:GQ\t0/1:3:LowDP;LowGQ:3\t./.:.:LowDP;LowGQ\n",
    ] {
        assert!(text.contains(line), "{line}\n{text}");
    }
    assert!(dir.join("out.vcf.idx").exists());
}

#[test]
fn a_plain_output_needs_contig_lines_a_gz_one_does_not() {
    let dir = scratch("contigs");
    let input = dir.join("in.vcf");
    std::fs::write(&input, format!("{META}{BODY}")).expect("input");
    let plain = dir.join("out.vcf");
    for index in [true, false] {
        let failed = filter_vcf(&options(&input, &plain, index)).expect_err("no contigs");
        assert!(
            failed
                .to_string()
                .contains("The input vcf must have a sequence dictionary"),
            "{failed}"
        );
        assert!(!plain.exists());
    }
    let gz = dir.join("out.vcf.gz");
    assert_eq!(filter_vcf(&options(&input, &gz, true)).expect("writes"), 2);
    assert!(dir.join("out.vcf.gz.tbi").exists());
}

/// The `.tbi` of a `.vcf.gz` names only the contigs with records, in file
/// order, though the header names c1 and c2 (Picard passes the writer no
/// dictionary for such a name).
#[test]
fn a_gz_index_lists_the_record_contigs_only() {
    let dir = scratch("tbi");
    let input = dir.join("in.vcf");
    std::fs::write(&input, format!("{META}{CONTIGS}{BODY}")).expect("input");
    let gz = dir.join("out.vcf.gz");
    filter_vcf(&options(&input, &gz, true)).expect("writes");
    use noodles::csi::BinningIndex as _;
    let index = noodles::tabix::fs::read(dir.join("out.vcf.gz.tbi")).expect("reads the index");
    let names: Vec<&[u8]> = index
        .header()
        .expect("a header")
        .reference_sequence_names()
        .iter()
        .map(|n| n.as_ref())
        .collect();
    assert_eq!(names, [b"c1".as_slice()]);
}

#[test]
fn a_version_4_3_input_fails_before_any_file() {
    let dir = scratch("v43");
    let input = dir.join("in.vcf");
    let text = format!("{META}{CONTIGS}{BODY}").replace("VCFv4.2", "VCFv4.3");
    std::fs::write(&input, text).expect("input");
    let out = dir.join("out.vcf.gz");
    let failed = filter_vcf(&options(&input, &out, true)).expect_err("4.3");
    assert!(
        failed
            .to_string()
            .contains("Writing VCF version VCF4_3 is not implemented")
    );
    assert!(!out.exists());
}

#[test]
fn input_as_output_is_refused_and_a_failed_run_keeps_the_earlier_output() {
    let dir = scratch("keep");
    let input = dir.join("in.vcf");
    std::fs::write(&input, format!("{META}{CONTIGS}{BODY}")).expect("input");
    assert!(filter_vcf(&options(&input, &input, false)).is_err());
    assert_eq!(
        std::fs::read_to_string(&input).expect("kept"),
        format!("{META}{CONTIGS}{BODY}")
    );
    let out = dir.join("out.vcf");
    std::fs::write(&out, "earlier").expect("earlier");
    let bad = dir.join("bad.vcf");
    std::fs::write(
        &bad,
        format!("{META}{CONTIGS}{BODY}c1\t30\t.\tA\tC\t50\t.\tFS=.\tGT\t0/1\t0/1\n"),
    )
    .expect("bad");
    let failed = filter_vcf(&options(&bad, &out, true)).expect_err("FS=.");
    assert!(failed.to_string().contains("For input string"), "{failed}");
    assert_eq!(std::fs::read_to_string(&out).expect("kept"), "earlier");
    assert!(!dir.join("out.vcf.idx").exists());
}

#[test]
fn javascript_is_an_unknown_option_and_the_numbers_are_java_numbers() {
    let parse =
        |args: &[&str]| TOOL.parse(&args.iter().map(|a| (*a).to_owned()).collect::<Vec<_>>());
    for js in ["JAVASCRIPT_FILE=x.js", "JS=x.js"] {
        assert!(parse(&["I=in.vcf", "O=out.vcf", js]).is_err(), "{js}");
    }
    let inv = parse(&[
        "I=in.vcf",
        "O=out.vcf",
        "MIN_DP=+5",
        "MAX_FS=0x1p3",
        "MIN_QD=1e0",
    ])
    .expect("parses");
    let opts = Options::from_invocation(&inv).expect("options");
    assert_eq!(opts.thresholds.min_dp, 5);
    assert_eq!(opts.thresholds.max_fs, 8.0);
    assert_eq!(opts.thresholds.min_qd, 1.0);
    assert!(opts.writer.create_index);
    let inv = parse(&["I=in.vcf", "O=out.vcf", "MIN_GQ=1.5"]).expect("parses");
    assert!(Options::from_invocation(&inv).is_err());
    assert_eq!(
        Options::from_invocation(&parse(&["I=in.vcf", "O=out.vcf"]).expect("parses"))
            .expect("options")
            .thresholds,
        Thresholds::default()
    );
}

#[test]
fn the_transform_equals_the_tool() {
    let dir = scratch("transform");
    let input = dir.join("in.vcf");
    std::fs::write(&input, format!("{META}{CONTIGS}{BODY}")).expect("input");
    let out = dir.join("out.vcf");
    filter_vcf(&options(&input, &out, false)).expect("writes");
    let inv = TOOL
        .parse(&[
            "I=in.vcf".to_owned(),
            "MIN_AB=0.3".to_owned(),
            "MIN_DP=5".to_owned(),
            "MIN_GQ=10".to_owned(),
        ])
        .expect("parses");
    let build = variant_transform(&inv).expect("builds");
    let mut lines = VcfLines::open(&input).expect("opens");
    let mut header = Arc::new(lines.header().clone());
    let mut transform = build(&mut header).expect("transform");
    let mut batch = Vec::new();
    let mut line = String::new();
    while lines.next_line(&mut line).expect("reads") {
        batch.push(VcfLine { text: line.clone() });
    }
    transform.apply(&mut batch).expect("applies");
    let mut text = transform.header(&header).expect("header").text();
    for line in &batch {
        text.push_str(&line.text);
        text.push('\n');
    }
    assert_eq!(text, read(&out));
    assert_eq!(transform.counters().records_in, 2);
    for refused in [
        "OUTPUT=x.vcf",
        "CREATE_INDEX=true",
        "VALIDATION_STRINGENCY=LENIENT",
    ] {
        let inv = TOOL
            .parse(&["I=in.vcf".to_owned(), refused.to_owned()])
            .expect("parses");
        assert!(variant_transform(&inv).is_err(), "{refused}");
    }
}
