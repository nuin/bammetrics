use super::*;
use std::path::Path;

const META: &str = "##fileformat=VCFv4.2\n\
##contig=<ID=c1,length=1000>\n\
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n";

/// Samples out of sorted order: the codec decodes every genotype.
const UNSORTED: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\tS1\n\
c1\t100\t.\tA\tC\t30\tf1;f2;f1\tDP=10;NEWK=3;FLG\tGT:GQ:PS:PQ\t0/1:20:7:.\t1/1:30\n\
c1\t200\t.\tA\tG\t.\tPASS\tA=0;;B=\tGT:GQ\t./.:.\t0/0:5\n";

/// Samples in sorted order: the genotype text goes through unread.
const SORTED: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n\
c1\t100\t.\tA\tC\t30\t.\tDP=10\tGT:GQ\t0/1:20\t1/1:30\n";

fn scratch(name: &str) -> PathBuf {
    use std::os::unix::fs::DirBuilderExt;
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-fix-vcf-header-{}-{name}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::DirBuilder::new()
        .mode(0o700)
        .create(&dir)
        .expect("scratch dir");
    dir
}

fn options(input: &Path, output: &Path) -> Options {
    Options {
        input: input.to_path_buf(),
        output: output.to_path_buf(),
        header: None,
        enforce_same_samples: true,
        check_first_n_records: -1,
        compression_level: 5,
        threads: 1,
    }
}

fn read(path: &Path) -> Vec<String> {
    std::fs::read_to_string(path)
        .expect("written")
        .lines()
        .map(str::to_owned)
        .collect()
}

fn body(path: &Path) -> Vec<String> {
    read(path)
        .into_iter()
        .filter(|l| !l.starts_with("##"))
        .collect()
}

fn meta(path: &Path) -> Vec<String> {
    read(path)
        .into_iter()
        .filter(|l| l.starts_with("##"))
        .collect()
}

fn added(kind: &str, id: &str) -> String {
    let number = if kind == "FILTER" {
        String::new()
    } else {
        ",Number=.,Type=String".to_owned()
    };
    format!(
        "##{kind}=<ID={id}{number},Description=\"Missing description: this {kind} line was \
         added by Picard's FixVCFHeader\">"
    )
}

#[test]
fn rebuild_adds_every_missing_key_and_the_standard_format_lines() {
    let dir = scratch("rebuild");
    let input = dir.join("in.vcf");
    std::fs::write(&input, format!("{META}{UNSORTED}")).expect("input");
    let out = dir.join("o.vcf");
    assert_eq!(fix_vcf_header(&options(&input, &out)).expect("fixes"), 2);
    let lines = meta(&out);
    for line in [
        added("FILTER", "f1"),
        added("FILTER", "f2"),
        added("INFO", "NEWK"),
        added("INFO", "FLG"),
        added("INFO", "A"),
        added("INFO", ""),
        added("INFO", "B"),
        added("FORMAT", "PS"),
        // Picard's two GQ lines: the file's and the standard one.
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">".to_owned(),
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">".to_owned(),
        "##FORMAT=<ID=FT,Number=.,Type=String,Description=\"Genotype-level filter\">".to_owned(),
        "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Normalized, Phred-scaled \
         likelihoods for genotypes as defined in the VCF specification\">"
            .to_owned(),
    ] {
        assert!(lines.contains(&line), "{line} not in {lines:#?}");
    }
    assert!(
        !lines.iter().any(|l| l.starts_with("##FORMAT=<ID=PQ")),
        "every PQ value is a dot: {lines:#?}"
    );
    let mut sorted = lines[1..].to_vec();
    sorted.sort();
    assert_eq!(lines[1..], sorted[..], "written in sorted order");
    assert_eq!(
        body(&out),
        [
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2",
            // The flag stays bare: it was read under a header without FLG.
            "c1\t100\t.\tA\tC\t30\tf1;f2\tDP=10;FLG;NEWK=3\tGT:GQ:PS\t1/1:30\t0/1:20:7",
            "c1\t200\t.\tA\tG\t.\tPASS\t;A=0;B=.\tGT:GQ\t0/0:5\t./.",
        ]
    );
    std::fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn check_first_n_records_stops_the_scan() {
    let dir = scratch("first-n");
    let input = dir.join("in.vcf");
    std::fs::write(&input, format!("{META}{UNSORTED}")).expect("input");
    let out = dir.join("o.vcf.gz");
    let mut opts = options(&input, &out);
    opts.check_first_n_records = 1;
    // The empty key sorts first, so the encoder names it.
    let error = fix_vcf_header(&opts).expect_err("the empty key is not in the header");
    assert!(
        error.to_string().contains(
            "Key  found in VariantContext field INFO at c1:200 but this key isn't defined in \
             the VCFHeader.  We require all VCFs to have complete VCF headers by default."
        ),
        "{error}"
    );
    assert!(!out.exists());
    opts.check_first_n_records = 0;
    assert_eq!(fix_vcf_header(&opts).expect("scans all"), 2);
    assert!(index_path(&out).exists(), "a .tbi beside the .vcf.gz");
    std::fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn check_first_n_records_with_header_is_a_usage_error() {
    let inv = TOOL
        .parse(&[
            "I=in.vcf".to_owned(),
            "O=o.vcf".to_owned(),
            "HEADER=h.vcf".to_owned(),
            "CHECK_FIRST_N_RECORDS=0".to_owned(),
        ])
        .expect("parses");
    let error = Options::from_invocation(&inv).expect_err("N with HEADER");
    assert!(matches!(error, Error::Usage(_)), "{error:?}");
    assert!(
        error
            .to_string()
            .contains("CHECK_FIRST_N_RECORDS should no be specified when HEADER is specified"),
        "{error}"
    );
    let inv = TOOL
        .parse(&[
            "I=in.vcf".to_owned(),
            "O=o.vcf".to_owned(),
            "HEADER=h.vcf".to_owned(),
            "CHECK_FIRST_N_RECORDS=-3".to_owned(),
            "CREATE_INDEX=false".to_owned(),
        ])
        .expect("parses");
    let opts = Options::from_invocation(&inv).expect("a negative N is the default");
    assert_eq!(opts.header.as_deref(), Some(Path::new("h.vcf")));
}

#[test]
fn replace_enforces_the_sorted_sample_names() {
    let dir = scratch("enforce");
    let input = dir.join("in.vcf");
    std::fs::write(&input, format!("{META}{UNSORTED}")).expect("input");
    let out = dir.join("o.vcf");
    let header = dir.join("h.vcf");
    let mut opts = options(&input, &out);
    opts.header = Some(header.clone());
    std::fs::write(
        &header,
        format!("{META}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"),
    )
    .expect("header");
    let error = fix_vcf_header(&opts).expect_err("one sample");
    assert!(
        error
            .to_string()
            .contains("The input VCF had a different # of samples than the input VCF header."),
        "{error}"
    );
    std::fs::write(
        &header,
        format!("{META}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS3\tS1\n"),
    )
    .expect("header");
    let error = fix_vcf_header(&opts).expect_err("S2 against S3");
    assert!(
        error
            .to_string()
            .contains("Mismatch in the 1th sample: 'S2' != 'S3'"),
        "{error}"
    );
    assert!(!out.exists());
    std::fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn replace_writes_the_header_and_moves_decoded_genotypes_to_its_columns() {
    let dir = scratch("replace");
    let input = dir.join("in.vcf");
    std::fs::write(
        &input,
        format!(
            "{META}{}",
            UNSORTED.lines().take(2).collect::<Vec<_>>().join("\n")
        ),
    )
    .expect("input");
    let header = dir.join("h.vcf");
    std::fs::write(
        &header,
        format!(
            "{META}##FILTER=<ID=f1,Description=\"one\">\n##FILTER=<ID=f2,Description=\"two\">\n\
             ##INFO=<ID=NEWK,Number=1,Type=Integer,Description=\"new\">\n\
             ##INFO=<ID=FLG,Number=0,Type=Flag,Description=\"flag\">\n\
             ##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"phase\">\n##zextra=1\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        ),
    )
    .expect("header");
    let out = dir.join("o.vcf");
    let mut opts = options(&input, &out);
    opts.header = Some(header);
    assert_eq!(fix_vcf_header(&opts).expect("replaces"), 1);
    assert!(meta(&out).contains(&"##zextra=1".to_owned()));
    assert_eq!(
        body(&out),
        [
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2",
            "c1\t100\t.\tA\tC\t30\tf1;f2\tDP=10;FLG;NEWK=3\tGT:GQ:PS\t1/1:30\t0/1:20:7",
        ]
    );
    assert!(index_path(&out).exists(), "an .idx beside the plain VCF");
    std::fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn sorted_input_text_goes_under_the_header_columns_unread() {
    let dir = scratch("sorted");
    let input = dir.join("in.vcf");
    std::fs::write(&input, format!("{META}{SORTED}")).expect("input");
    let header = dir.join("h.vcf");
    std::fs::write(
        &header,
        format!("{META}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\tS1\n"),
    )
    .expect("header");
    let out = dir.join("o.vcf");
    let mut opts = options(&input, &out);
    opts.header = Some(header);
    fix_vcf_header(&opts).expect("replaces");
    // Picard's bug, kept: S1's genotype under the S2 column.
    assert_eq!(
        body(&out),
        [
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\tS1",
            "c1\t100\t.\tA\tC\t30\t.\tDP=10\tGT:GQ\t0/1:20\t1/1:30",
        ]
    );
    std::fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn enforce_false_takes_the_input_samples_sorted_and_the_version_rule_follows_it() {
    let dir = scratch("no-enforce");
    let input = dir.join("in.vcf");
    std::fs::write(&input, format!("{META}{SORTED}")).expect("input");
    let header = dir.join("h.vcf");
    let write_header = |samples: &str| {
        std::fs::write(
            &header,
            format!(
                "{}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{samples}\n",
                META.replace("VCFv4.2", "VCFv4.3")
            ),
        )
        .expect("header");
    };
    write_header("S2\tS1");
    let out = dir.join("o.vcf");
    let mut opts = options(&input, &out);
    opts.header = Some(header.clone());
    let error = fix_vcf_header(&opts).expect_err("a 4.3 header is written whole");
    assert!(
        error
            .to_string()
            .contains("Writing VCF version VCF4_3 is not implemented"),
        "{error}"
    );
    assert!(!out.exists());
    write_header("T");
    opts.enforce_same_samples = false;
    fix_vcf_header(&opts).expect("a new header has no version");
    assert_eq!(read(&out)[0], "##fileformat=VCFv4.2");
    assert_eq!(
        body(&out)[0],
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2"
    );
    std::fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn an_idx_needs_contig_lines_a_tbi_lists_the_record_contigs() {
    let dir = scratch("dictionary");
    let input = dir.join("in.vcf");
    std::fs::write(
        &input,
        format!(
            "{}{SORTED}",
            META.replace("##contig=<ID=c1,length=1000>\n", "")
        ),
    )
    .expect("input");
    let out = dir.join("o.vcf");
    let error = fix_vcf_header(&options(&input, &out)).expect_err("no dictionary");
    assert!(
        error
            .to_string()
            .contains("A reference dictionary is required for creating Tribble indices on the fly"),
        "{error}"
    );
    assert!(!out.exists());
    let out = dir.join("o.vcf.gz");
    fix_vcf_header(&options(&input, &out)).expect("a .tbi without a dictionary");
    assert!(index_path(&out).exists());
    std::fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn outputs_that_name_an_input_and_failed_runs_leave_the_files_alone() {
    let dir = scratch("refusals");
    let input = dir.join("in.vcf");
    let text = format!("{META}{SORTED}");
    std::fs::write(&input, &text).expect("input");
    let error = fix_vcf_header(&options(&input, &input)).expect_err("input as output");
    assert!(matches!(error, Error::Usage(_)), "{error:?}");
    assert_eq!(std::fs::read_to_string(&input).expect("kept"), text);
    let header = dir.join("h.vcf");
    std::fs::write(&header, &text).expect("header");
    let mut opts = options(&input, &header);
    opts.header = Some(header.clone());
    assert!(fix_vcf_header(&opts).is_err(), "HEADER as output");
    assert_eq!(std::fs::read_to_string(&header).expect("kept"), text);
    let out = dir.join("o.vcf");
    std::fs::write(&out, "earlier").expect("earlier output");
    std::fs::write(
        &input,
        format!("{text}c1\t200\t.\tA\tC\t30\t.\tNOPE=1\tGT\t0\t0\n"),
    )
    .expect("input");
    let mut opts = options(&input, &out);
    opts.header = Some(header);
    assert!(fix_vcf_header(&opts).is_err(), "NOPE is not in HEADER");
    assert_eq!(std::fs::read_to_string(&out).expect("kept"), "earlier");
    // A BCF cut after its magic fails as htsjdk reads it, leaving nothing.
    let bcf = dir.join("in.bcf");
    std::fs::write(&bcf, "BCF").expect("bcf");
    assert!(fix_vcf_header(&options(&bcf, &dir.join("b.vcf"))).is_err());
    assert!(!dir.join("b.vcf").exists());
    // A file system that ignores case finds o.vcf for o.VCF, so it is not tried.
    for name in ["o.txt", "q.VCF"] {
        let out = dir.join(name);
        let error = fix_vcf_header(&options(&input, &out)).expect_err(name);
        assert!(
            error.to_string().contains("Output format type is not set"),
            "{error}"
        );
        assert!(!out.exists());
    }
    std::fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn a_transform_needs_header_and_leaves_its_files_to_the_write_step() {
    let parse = |args: &[&str]| {
        TOOL.parse(&args.iter().map(|a| (*a).to_owned()).collect::<Vec<_>>())
            .expect("parses")
    };
    let refused = |args: &[&str]| match variant_transform(&parse(args)) {
        Ok(_) => panic!("{args:?} is refused"),
        Err(error) => error.to_string(),
    };
    assert!(
        refused(&["I=in.vcf"]).contains("FixVcfHeader without HEADER reads the VCF twice"),
        "rebuild mode"
    );
    assert!(refused(&["I=in.vcf", "H=h.vcf", "O=o.vcf"]).contains("OUTPUT belongs to the VCF"));
    assert!(refused(&["I=in.vcf", "H=h.vcf", "COMPRESSION_LEVEL=1"]).contains("COMPRESSION_LEVEL"));
}

/// The index of a rebuilt header names its contigs in the order of
/// Picard's `HashSet` of header lines (Picard 3.5.0 on these headers).
#[test]
fn a_rebuilt_dictionary_is_in_java_hash_set_order() {
    let names = |contigs: &[(&str, u32)], extra: usize| {
        let mut text = String::from("##fileformat=VCFv4.2\n");
        for (name, length) in contigs {
            text.push_str(&format!("##contig=<ID={name},length={length}>\n"));
        }
        for i in 0..extra {
            text.push_str(&format!("##x{i}=y\n"));
        }
        text.push_str(
            "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        );
        let input = VcfHeader::read(&mut text.as_bytes()).expect("header");
        let added: Vec<StructuredLine> = PRIMARY_KEYS
            .iter()
            .filter_map(|id| StructuredLine::standard_format(id))
            .collect();
        let out = input.with_added(&added);
        java_dictionary(&input, &out)
            .expect("contigs")
            .into_iter()
            .map(|c| c.name)
            .collect::<Vec<_>>()
    };
    assert_eq!(
        names(&[("c1", 5000), ("c2", 3000), ("c3", 1000)], 0),
        ["c3", "c1", "c2"]
    );
    let five: Vec<(String, u32)> = (0..5).map(|i| (format!("chr{i}"), 1000 + i)).collect();
    let five: Vec<(&str, u32)> = five.iter().map(|(n, l)| (n.as_str(), *l)).collect();
    assert_eq!(names(&five, 0), ["chr1", "chr2", "chr3", "chr4", "chr0"]);
    let nine: Vec<(String, u32)> = (0..9).map(|i| (format!("chr{i}"), 1000 + i)).collect();
    let nine: Vec<(&str, u32)> = nine.iter().map(|(n, l)| (n.as_str(), *l)).collect();
    assert_eq!(
        names(&nine, 3)[..6],
        ["chr1", "chr7", "chr2", "chr8", "chr3", "chr4"]
    );
}
