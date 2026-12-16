use super::*;
use std::path::Path;

const TEXT: &str = "##fileformat=VCFv4.2\n\
##contig=<ID=c1,length=1000>\n\
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"n\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tOLD\n\
c1\t1\t.\tA\tC\t30\t.\tAN=4\tGT\t0/1\n\
c1\t2\t.\tA\tAT\t30\t.\t.\tGT\t0/7\n";

const NO_SAMPLE: &str = "##fileformat=VCFv4.2\n\
##contig=<ID=c1,length=1000>\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
c1\t20\t.\tA\tG\t50\tPASS\t.\n";

fn scratch(name: &str) -> PathBuf {
    use std::os::unix::fs::DirBuilderExt;
    let dir = std::env::temp_dir().join(format!("bammetrics-rename-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::DirBuilder::new()
        .mode(0o700)
        .create(&dir)
        .expect("scratch dir");
    dir
}

fn options(input: &Path, output: &Path, old: Option<&str>, new: &str) -> Options {
    Options {
        input: input.to_path_buf(),
        output: output.to_path_buf(),
        old_name: old.map(str::to_owned),
        new_name: new.to_owned(),
        writer: WriterOptions {
            create_index: false,
            index_given: false,
            compression_level: 5,
            threads: 1,
        },
        allow_missing: false,
        quiet: true,
    }
}

fn body(path: &Path) -> Vec<String> {
    std::fs::read_to_string(path)
        .expect("written")
        .lines()
        .filter(|l| !l.starts_with("##"))
        .map(str::to_owned)
        .collect()
}

#[test]
fn the_sample_is_renamed_and_the_genotypes_pass_as_read() {
    let dir = scratch("rename");
    let input = dir.join("in.vcf");
    std::fs::write(&input, TEXT).expect("input");
    let out = dir.join("o.vcf");
    assert_eq!(
        rename(&options(&input, &out, Some("OLD"), "NEW")).expect("writes"),
        2
    );
    assert_eq!(
        body(&out),
        [
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNEW",
            "c1\t1\t.\tA\tC\t30\t.\tAN=4\tGT\t0/1",
            "c1\t2\t.\tA\tAT\t30\t.\t.\tGT\t0/7",
        ]
    );
    assert!(
        std::fs::read_to_string(&out)
            .expect("text")
            .starts_with("##fileformat=VCFv4.2\n")
    );
    assert!(!dir.join("o.vcf.idx").exists());
    std::fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn a_4_3_input_is_written_as_4_2() {
    let dir = scratch("v43");
    let input = dir.join("in.vcf");
    std::fs::write(&input, TEXT.replace("VCFv4.2", "VCFv4.3")).expect("input");
    let out = dir.join("o.vcf");
    rename(&options(&input, &out, None, "NEW")).expect("writes");
    let text = std::fs::read_to_string(&out).expect("text");
    assert!(text.starts_with("##fileformat=VCFv4.2\n"), "{text}");
    std::fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn an_input_with_no_sample_gets_a_no_call_column() {
    let dir = scratch("zero");
    let input = dir.join("in.vcf");
    std::fs::write(&input, NO_SAMPLE).expect("input");
    let out = dir.join("o.vcf");
    assert_eq!(
        rename(&options(&input, &out, None, "NEW")).expect("writes"),
        1
    );
    assert_eq!(
        body(&out),
        [
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNEW",
            "c1\t20\t.\tA\tG\t50\tPASS\t.\tGT\t./.",
        ]
    );
    std::fs::write(
        &input,
        NO_SAMPLE.replace(
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n",
            "",
        ),
    )
    .expect("input");
    let missing = dir.join("nofmt.vcf");
    assert!(rename(&options(&input, &missing, None, "NEW")).is_err());
    assert!(!missing.exists());
    let error = rename(&options(&input, &missing, Some("X"), "NEW")).expect_err("old");
    assert!(
        error
            .to_string()
            .contains("Index 0 out of bounds for length 0"),
        "{error}"
    );
    std::fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn the_checks_fail_before_a_file_is_made() {
    let dir = scratch("checks");
    let input = dir.join("in.vcf");
    let out = dir.join("o.vcf");
    std::fs::write(&input, TEXT).expect("input");
    let error = rename(&options(&input, &out, Some("OTHER"), "NEW")).expect_err("old name");
    assert!(
        error
            .to_string()
            .contains("Input VCF did not contain expected sample. Contained: OLD"),
        "{error}"
    );
    std::fs::write(
        &input,
        TEXT.replace("\tOLD\n", "\tB\tA\n")
            .replace("GT\t0/1", "GT\t0/1\t0/1")
            .replace("GT\t0/7", "GT\t0/7\t0/7"),
    )
    .expect("input");
    let error = rename(&options(&input, &out, None, "NEW")).expect_err("two samples");
    assert!(
        error
            .to_string()
            .contains("Input VCF must be single-sample."),
        "{error}"
    );
    assert!(!out.exists());
    // The input is never its own output.
    std::fs::write(&input, TEXT).expect("input");
    assert!(rename(&options(&input, &input, None, "NEW")).is_err());
    assert_eq!(std::fs::read_to_string(&input).expect("kept"), TEXT);
    std::fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn the_index_follows_the_dictionary() {
    let dir = scratch("index");
    let input = dir.join("in.vcf");
    let nocontig = TEXT.replace("##contig=<ID=c1,length=1000>\n", "");
    std::fs::write(&input, &nocontig).expect("input");
    let mut opts = options(&input, &dir.join("o.vcf.gz"), None, "NEW");
    opts.writer.create_index = true;
    rename(&opts).expect("a .tbi needs no dictionary");
    assert!(dir.join("o.vcf.gz.tbi").exists());
    let mut opts = options(&input, &dir.join("o.vcf"), None, "NEW");
    opts.writer.create_index = true;
    assert!(rename(&opts).is_err());
    assert!(!dir.join("o.vcf").exists());
    std::fs::write(&input, TEXT).expect("input");
    opts.writer.create_index = true;
    rename(&opts).expect("plain with contigs");
    assert!(dir.join("o.vcf.idx").exists());
    std::fs::remove_dir_all(dir).expect("clean");
}

fn renamed(text: &str, new: &str) -> (Renamed, Vec<VcfLine>) {
    let mut reader = text.as_bytes();
    let mut header = Arc::new(VcfHeader::read(&mut reader).expect("header"));
    let input = Arc::clone(&header);
    let subset = make_edit(&mut header, new);
    let lines = text
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| VcfLine::text(l.to_owned()))
        .collect();
    let transform = Renamed {
        renamed: false,
        input,
        subset,
        output: header,
        counters: Counters::default(),
        edited: String::new(),
    };
    (transform, lines)
}

#[test]
fn the_transform_renames_the_header_and_leaves_the_lines() {
    let (mut transform, mut lines) = renamed(TEXT, "NEW");
    let before: Vec<String> = lines.iter().map(|l| l.text.clone()).collect();
    transform.apply(&mut lines).expect("applies");
    let after: Vec<String> = lines.iter().map(|l| l.text.clone()).collect();
    assert_eq!(before, after);
    assert_eq!(transform.output.samples(), ["NEW"]);
    let counters = transform.counters();
    assert_eq!(
        (counters.records_in, counters.records_out, counters.changed),
        (2, 2, 0)
    );
}

#[test]
fn the_transform_fills_an_input_with_no_sample() {
    let (mut transform, mut lines) = renamed(NO_SAMPLE, "NEW");
    transform.apply(&mut lines).expect("applies");
    assert_eq!(lines[0].text, "c1\t20\t.\tA\tG\t50\tPASS\t.\tGT\t./.");
    assert_eq!(transform.output.samples(), ["NEW"]);
}
