use super::*;
use std::path::Path;

const TEXT: &str = "##fileformat=VCFv4.2\n\
##contig=<ID=c1,length=1000,species=\"Homo sapiens\">\n\
##contig=<ID=c9,length=5>\n\
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"n\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
c1\t1\t.\tA\tC\t30\t.\tAN=4\n\
c1\t2\t.\tA\tAT\t30\t.\t.\n";

fn scratch(name: &str) -> PathBuf {
    use std::os::unix::fs::DirBuilderExt;
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-update-dict-{}-{name}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::DirBuilder::new()
        .mode(0o700)
        .create(&dir)
        .expect("scratch dir");
    dir
}

fn options(input: &Path, output: &Path, dict: &Path) -> Options {
    Options {
        input: input.to_path_buf(),
        output: output.to_path_buf(),
        sequence_dictionary: dict.to_path_buf(),
        stringency: Stringency::Strict,
        writer: WriterOptions {
            create_index: false,
            index_given: false,
            compression_level: 5,
            threads: 1,
        },
        quiet: true,
    }
}

fn lines(path: &Path, prefix: &str) -> Vec<String> {
    std::fs::read_to_string(path)
        .expect("written")
        .lines()
        .filter(|l| l.starts_with(prefix))
        .map(str::to_owned)
        .collect()
}

#[test]
fn contig_lines_are_the_dictionarys_and_records_pass() {
    let dir = scratch("basic");
    let input = dir.join("in.vcf");
    std::fs::write(&input, TEXT).expect("input");
    let dict = dir.join("d.dict");
    std::fs::write(
        &dict,
        "@HD\tVN:1.6\n@SQ\tSN:c2\tLN:50\tM5:abc\tAS:GRCh99\n@SQ\tSN:c1\tLN:7\n\
         @SQ\tSN:nolen\n@SQ\tLN:5\n@SQ\tSN:sp ace\tLN:9\n",
    )
    .expect("dict");
    let out = dir.join("o.vcf");
    assert_eq!(update(&options(&input, &out, &dict)).expect("writes"), 2);
    assert_eq!(
        lines(&out, "##contig"),
        [
            "##contig=<ID=c2,length=50,assembly=GRCh99>",
            "##contig=<ID=c1,length=7>",
            "##contig=<ID=sp,length=9>",
        ]
    );
    assert_eq!(
        lines(&out, "c1"),
        ["c1\t1\t.\tA\tC\t30\t.\tAN=4", "c1\t2\t.\tA\tAT\t30\t.\t."]
    );
}

#[test]
fn an_empty_dictionary_leaves_no_contig_line() {
    let dir = scratch("empty");
    let input = dir.join("in.vcf");
    std::fs::write(&input, TEXT).expect("input");
    let dict = dir.join("e.dict");
    std::fs::write(&dict, "").expect("dict");
    let out = dir.join("o.vcf");
    update(&options(&input, &out, &dict)).expect("writes");
    assert!(lines(&out, "##contig").is_empty());
}

#[test]
fn a_vcf_dictionary_keeps_id_length_and_assembly() {
    let dir = scratch("vcf");
    let input = dir.join("in.vcf");
    std::fs::write(&input, TEXT).expect("input");
    let source = dir.join("s.vcf");
    std::fs::write(
        &source,
        "##fileformat=VCFv4.2\n##contig=<ID=a,length=3,assembly=\"X Y\",md5=1>\n\
         ##contig=<ID=b>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    )
    .expect("source");
    let out = dir.join("o.vcf");
    update(&options(&input, &out, &source)).expect("writes");
    assert_eq!(
        lines(&out, "##contig"),
        [
            "##contig=<ID=a,length=3,assembly=\"X Y\">",
            "##contig=<ID=b,length=0>"
        ]
    );
    let bare = dir.join("bare.vcf");
    std::fs::write(
        &bare,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    )
    .expect("bare");
    let message = update(&options(&input, &out, &bare))
        .expect_err("no contigs")
        .to_string();
    assert!(message.contains("NullPointerException"), "{message}");
}

#[test]
fn bad_dictionaries_fail_as_picard_does() {
    let dir = scratch("bad");
    let write = |name: &str, text: &str| {
        let path = dir.join(name);
        std::fs::write(&path, text).expect("dict");
        path
    };
    let message = |path: &Path| {
        extract_dictionary(path, Stringency::Strict, false)
            .expect_err("fails")
            .to_string()
    };
    assert!(message(&write("a.dict", "@SQ\tSN:c1\tLN:abc\n")).contains("NumberFormatException"));
    assert!(
        message(&write("b.dict", "@SQ\tSN:c1\tLN:1\n@SQ\tSN:c1\tLN:2\n"))
            .contains("Cannot add sequence that already exists in SAMSequenceDictionary: c1")
    );
    assert!(message(&write("c.dict", "@SQ\tSN:=x\tLN:1\n")).contains("doesn't match regex"));
    assert!(message(&write("d.zzz", "")).contains("Cannot figure out type of file file://"));
    assert!(message(&write("e.sam", "@SQ\tSN:c1\n")).contains("missing"));
    assert!(
        extract_dictionary(&dir.join("e.sam"), Stringency::Silent, false)
            .expect("silent")
            .expect("some")
            .is_empty()
    );
    let fasta = write("f.fa", ">c1\nA\n");
    assert!(message(&fasta).contains("Could not find dictionary next to reference file"));
}

#[test]
fn a_fasta_reads_its_dict_and_crlf_ends_a_line() {
    let dir = scratch("fasta");
    std::fs::write(dir.join("r.fa"), ">c1\nA\n").expect("fa");
    std::fs::write(dir.join("r.dict"), "@HD\tVN:1.6\r\n@SQ\tSN:c1\tLN:1\r\n").expect("dict");
    let records = extract_dictionary(&dir.join("r.fa"), Stringency::Strict, false)
        .expect("reads")
        .expect("some");
    assert_eq!(records.len(), 1);
    assert_eq!((records[0].name.as_str(), records[0].length), ("c1", 1));
}

#[test]
fn an_input_that_is_an_output_is_refused_and_no_file_is_made_on_failure() {
    let dir = scratch("refuse");
    let input = dir.join("in.vcf");
    std::fs::write(&input, TEXT).expect("input");
    let dict = dir.join("d.dict");
    std::fs::write(&dict, "@SQ\tSN:c1\tLN:7\n").expect("dict");
    assert!(update(&options(&input, &input, &dict)).is_err());
    assert_eq!(std::fs::read_to_string(&input).expect("kept"), TEXT);
    let out = dir.join("o.vcf");
    std::fs::write(&out, "earlier").expect("earlier");
    let bad = dir.join("bad.dict");
    std::fs::write(&bad, "@SQ\tSN:c1\tLN:x\n").expect("bad");
    assert!(update(&options(&input, &out, &bad)).is_err());
    assert_eq!(std::fs::read_to_string(&out).expect("kept"), "earlier");
}

#[test]
fn an_index_fails_on_a_contig_the_dictionary_lacks() {
    let dir = scratch("index");
    let input = dir.join("in.vcf");
    std::fs::write(&input, TEXT).expect("input");
    let dict = dir.join("d.dict");
    std::fs::write(&dict, "@SQ\tSN:c2\tLN:700\n").expect("dict");
    let out = dir.join("o.vcf.gz");
    let mut opts = options(&input, &out, &dict);
    opts.writer.create_index = true;
    assert!(update(&opts).is_err());
    assert!(!out.exists());
    opts.writer.create_index = false;
    assert_eq!(update(&opts).expect("no index, no check"), 2);
    assert!(!dir.join("o.vcf.gz.tbi").exists());
}

#[test]
fn a_tabix_index_with_an_empty_dictionary_fails_on_the_first_record() {
    let dir = scratch("tabix-empty");
    let input = dir.join("in.vcf");
    std::fs::write(&input, TEXT).expect("input");
    let dict = dir.join("e.dict");
    std::fs::write(&dict, "").expect("dict");
    let mut opts = options(&input, &dir.join("o.vcf.gz"), &dict);
    opts.writer.create_index = true;
    let message = update(&opts).expect_err("fails").to_string();
    assert!(!message.is_empty());
    assert!(!dir.join("o.vcf.gz").exists());
    // A plain output's tribble index needs no length.
    let mut plain = options(&input, &dir.join("o.vcf"), &dict);
    plain.writer.create_index = true;
    assert_eq!(update(&plain).expect("writes"), 2);
    assert!(dir.join("o.vcf.idx").exists());
}

#[test]
fn a_version_4_3_input_fails_as_the_writer_does() {
    let dir = scratch("v43");
    let input = dir.join("in.vcf");
    std::fs::write(&input, TEXT.replace("VCFv4.2", "VCFv4.3")).expect("input");
    let dict = dir.join("d.dict");
    std::fs::write(&dict, "@SQ\tSN:c1\tLN:7\n").expect("dict");
    let out = dir.join("o.vcf");
    let message = update(&options(&input, &out, &dict))
        .expect_err("fails")
        .to_string();
    assert!(
        message.contains("Writing VCF version VCF4_3 is not implemented"),
        "{message}"
    );
    assert!(!out.exists());
}

/// Every field of an `@SQ` line after `SN` and `LN`, the first of a
/// repeated key, in the order read; a `.fai` only when asked for, as names
/// and lengths; a VCF contig line gives its assembly.
#[test]
fn extract_dictionary_keeps_every_field() {
    let dir = scratch("fields");
    let dict = dir.join("d.dict");
    std::fs::write(
        &dict,
        "@HD\tVN:1.6\n@SQ\tSN:c1\tM5:abc\tLN:10\tUR:file:///x\tAS:hg\tSP:Homo sapiens\tM5:dup\tXX\n\
         @SQ\tSN:c2\tLN:3\n",
    )
    .expect("dict");
    let read = extract_dictionary(&dict, Stringency::Strict, false)
        .expect("reads")
        .expect("some");
    assert_eq!(read.len(), 2);
    assert_eq!((read[0].name.as_str(), read[0].length), ("c1", 10));
    assert_eq!(
        read[0].other_fields,
        ["M5:abc", "UR:file:///x", "AS:hg", "SP:Homo sapiens"]
    );
    assert!(read[1].other_fields.is_empty());
    let records = sequence_records(&read);
    assert_eq!(records[0].assembly.as_deref(), Some("hg"));
    assert_eq!((records[1].name.as_str(), records[1].length), ("c2", 3));

    let fai = dir.join("r.fa.fai");
    std::fs::write(&fai, "c1\t10\t4\t60\t61\nc2\t3\t20\t60\t61\n").expect("fai");
    let refused = extract_dictionary(&fai, Stringency::Strict, false).expect_err("Picard's table");
    assert!(
        refused
            .to_string()
            .contains("Cannot figure out type of file"),
        "{refused}"
    );
    let read = extract_dictionary(&fai, Stringency::Strict, true)
        .expect("reads")
        .expect("some");
    assert_eq!(
        read.iter()
            .map(|s| (s.name.as_str(), s.length))
            .collect::<Vec<_>>(),
        [("c1", 10), ("c2", 3)]
    );

    let vcf = dir.join("v.vcf");
    std::fs::write(
        &vcf,
        "##fileformat=VCFv4.2\n##contig=<ID=c1,length=9,assembly=b37,md5=x>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    )
    .expect("vcf");
    let read = extract_dictionary(&vcf, Stringency::Strict, false)
        .expect("reads")
        .expect("some");
    assert_eq!(read[0].other_fields, ["AS:b37"]);
}
