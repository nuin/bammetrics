use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};

use super::*;
use crate::vcf::VcfLines;

fn scratch(name: &str) -> PathBuf {
    use std::os::unix::fs::DirBuilderExt;
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-vcf-writer-{}-{name}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::DirBuilder::new()
        .mode(0o700)
        .create(&dir)
        .expect("scratch dir");
    dir
}

const HEADER: &str = "##fileformat=VCFv4.2\n\
##contig=<ID=c1,length=50000>\n##contig=<ID=c2,length=3000>\n\
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n";

fn records() -> Vec<String> {
    let mut lines = Vec::new();
    for i in 0..3000 {
        lines.push(format!(
            "c1\t{}\t.\tA\tC\t{}\t.\tDP={i}\tGT\t0/1",
            1 + i * 15,
            i % 97
        ));
    }
    lines.push("c1\t46000\t.\tA\t<DEL>\t.\t.\tEND=46100\tGT\t0/1".to_owned());
    for i in 0..200 {
        lines.push(format!("c2\t{}\t.\tG\tT\t.\t.\t.\tGT\t1/1", 1 + i * 10));
    }
    lines
}

fn header() -> VcfHeader {
    VcfHeader::read(&mut HEADER.as_bytes()).expect("a header")
}

fn write(path: &Path, lines: &[String], options: VcfOptions) -> Result<Vec<PathBuf>> {
    let mut writer = VcfWriter::create(path, &header(), options)?;
    for line in lines {
        writer.write_line(line)?;
    }
    writer.finish()
}

fn read_text(path: &Path) -> String {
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
fn plain_and_compressed_files_hold_the_same_text() {
    let dir = scratch("same-text");
    let lines = records();
    let plain = dir.join("out.vcf");
    let gz = dir.join("out.vcf.gz");
    assert_eq!(
        write(&plain, &lines, VcfOptions::default()).expect("writes"),
        std::slice::from_ref(&plain)
    );
    let options = VcfOptions {
        index: true,
        md5: true,
        threads: 3,
        ..VcfOptions::default()
    };
    let written = write(&gz, &lines, options).expect("writes");
    assert_eq!(written, [gz.clone(), index_path(&gz), md5_path(&gz)]);
    let text = fs::read_to_string(&plain).expect("plain");
    assert!(text.starts_with("##fileformat=VCFv4.2\n##FORMAT=<ID=GT"));
    assert_eq!(read_text(&gz), text);
    let mut bytes = Vec::new();
    fs::File::open(&gz)
        .and_then(|mut f| f.read_to_end(&mut bytes))
        .expect("gz");
    let md5 = fs::read_to_string(md5_path(&gz)).expect("md5");
    assert_eq!(
        md5,
        crate::md5::hex(&{
            let mut m = crate::md5::Md5::new();
            m.update(&bytes);
            m.finish()
        })
    );
    fs::remove_dir_all(dir).expect("clean");
}

/// Every record found by a query of its own span through the index.
#[test]
fn the_index_finds_every_record() {
    use noodles::core::Region;
    let dir = scratch("tabix");
    let gz = dir.join("out.vcf.gz");
    let lines = records();
    let options = VcfOptions {
        index: true,
        ..VcfOptions::default()
    };
    write(&gz, &lines, options).expect("writes");
    let index = noodles::tabix::fs::read(index_path(&gz)).expect("reads the index");
    let mut reader = noodles::vcf::io::indexed_reader::Builder::default()
        .set_index(index)
        .build_from_path(&gz)
        .expect("opens");
    let header = reader.read_header().expect("header");
    for (contig, start, end, expected) in [
        ("c1", 1, 50000, 3001),
        ("c1", 16_000, 16_500, 33),
        ("c1", 46_050, 46_060, 1),
        ("c2", 1, 3000, 200),
        ("c2", 1991, 1991, 1),
    ] {
        let region: Region = format!("{contig}:{start}-{end}").parse().expect("region");
        let found = reader
            .query(&header, &region)
            .expect("query")
            .records()
            .count();
        assert_eq!(found, expected, "{contig}:{start}-{end}");
    }
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn unsorted_records_fail_the_index_and_leave_no_file() {
    let dir = scratch("unsorted");
    let gz = dir.join("out.vcf.gz");
    let mut lines = records();
    lines.swap(10, 20);
    let options = VcfOptions {
        index: true,
        ..VcfOptions::default()
    };
    let error = write(&gz, &lines, options).expect_err("fails");
    assert!(error.to_string().contains("out of order"), "{error}");
    let mut lines = records();
    lines.push("c1\t1\t.\tA\tC\t.\t.\t.\tGT\t0".to_owned());
    let error = write(&gz, &lines, options).expect_err("fails");
    assert!(
        error.to_string().contains("Sequence c1 added out of order"),
        "{error}"
    );
    assert_eq!(fs::read_dir(&dir).expect("dir").count(), 0);
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn names_pick_the_kind() {
    for (name, kind) in [
        ("a.vcf", VcfFormat::Plain),
        ("a.vcf.gz", VcfFormat::Bgzf),
        ("a.VCF.GZ", VcfFormat::Bgzf),
        ("a.vcf.bgz", VcfFormat::Bgzf),
    ] {
        assert_eq!(VcfFormat::of(Path::new(name)).expect(name), kind, "{name}");
    }
    assert_eq!(VcfFormat::of(Path::new("a.bcf")).ok(), Some(VcfFormat::Bcf));
    assert_eq!(VcfFormat::of(Path::new("a.BCF")).ok(), None);
    assert_eq!(
        VcfFormat::of(Path::new("a.bcf.gz")).ok(),
        Some(VcfFormat::Bgzf)
    );
    assert_eq!(index_path(Path::new("a.bcf")), Path::new("a.bcf.idx"));
    assert!(VcfFormat::of(Path::new("a.txt")).is_err());
    let index = VcfOptions {
        index: true,
        ..VcfOptions::default()
    };
    assert!(index.check(Path::new("a.vcf")).is_ok());
    assert!(index.check(Path::new("a.vcf.gz")).is_ok());
    assert_eq!(index_path(Path::new("a.vcf")), Path::new("a.vcf.idx"));
    assert_eq!(index_path(Path::new("a.vcf.gz")), Path::new("a.vcf.gz.tbi"));
}

#[test]
fn a_bad_record_fails_and_leaves_no_file() {
    let dir = scratch("bad");
    let out = dir.join("out.vcf");
    let lines = vec!["c1\t1\t.\tA\tC\t.\tnofilter\t.\tGT\t0".to_owned()];
    let error = write(&out, &lines, VcfOptions::default()).expect_err("fails");
    assert!(error.to_string().contains("FILTER"), "{error}");
    let mut writer = VcfWriter::create(&out, &header(), VcfOptions::default()).expect("creates");
    writer
        .write_line("c1\t1\t.\tA\tC\t.\t.\tDP=1\tGT\t0")
        .expect("writes");
    drop(writer);
    assert_eq!(fs::read_dir(&dir).expect("dir").count(), 0);
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn text_is_written_as_iso_8859_1() {
    let dir = scratch("latin1");
    let out = dir.join("out.vcf");
    // An ID with U+00E9, U+4E2D, U+1F600 and the U+FFFD of a byte that was
    // not UTF-8: Picard writes E9 and a `?` for each of the others.
    let lines = vec!["c1\t1\tr\u{e9}\u{4e2d}\u{1f600}\u{fffd}\tA\tC\t.\t.\t.\tGT\t0".to_owned()];
    write(&out, &lines, VcfOptions::default()).expect("writes");
    let bytes = fs::read(&out).expect("vcf");
    let record = bytes
        .split(|&b| b == b'\n')
        .find(|line| line.starts_with(b"c1"))
        .expect("record");
    assert_eq!(record, b"c1\t1\tr\xe9???\tA\tC\t.\t.\t.\tGT\t0");
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn the_index_is_built_from_the_written_columns() {
    let line = b"c1\t10\t.\tACG\tA\t.\t.\tDP=1;XEND=9\tGT\t0";
    assert_eq!(tabix::record_span(line), Ok((&b"c1"[..], 10, 12)));
    let line = b"c1\t10\t.\tA\t<DEL>\t.\t.\tDP=1;END=40\t\t";
    assert_eq!(tabix::record_span(line), Ok((&b"c1"[..], 10, 40)));
    assert!(tabix::record_span(b"c1\t10\t.").is_err());
}

#[test]
fn a_record_past_the_tbi_windows_fails_the_index_and_leaves_no_file() {
    let dir = scratch("tbi-limit");
    let out = dir.join("out.vcf.gz");
    let options = VcfOptions {
        index: true,
        ..VcfOptions::default()
    };
    for line in [
        "c1\t1\t.\tA\t<DEL>\t.\t.\tEND=600000000\tGT\t0",
        "c2\t550000000\t.\tA\tC\t.\t.\t.\tGT\t0",
    ] {
        let error = write(&out, &[line.to_owned()], options).expect_err("fails");
        assert!(error.to_string().contains(".tbi"), "{error}");
        assert_eq!(fs::read_dir(&dir).expect("dir").count(), 0);
    }
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn only_names_htsjdk_types_are_written() {
    for (name, format) in [
        ("x.vcf", Some(VcfFormat::Plain)),
        ("x.vcf.gz", Some(VcfFormat::Bgzf)),
        ("x.Vcf.Gz", Some(VcfFormat::Bgzf)),
        ("x.gz", Some(VcfFormat::Bgzf)),
        ("x.vcf.bgzf", Some(VcfFormat::Bgzf)),
        ("x.gzip", Some(VcfFormat::Bgzf)),
        ("x.VCF", None),
        ("x.txt", None),
        ("x", None),
        ("-", None),
        ("x.vcf.", None),
        ("x.vcf.gz.tbi", None),
        ("x.vcf.idx", None),
        ("x.bam", None),
        ("x.bcf", Some(VcfFormat::Bcf)),
    ] {
        assert_eq!(VcfFormat::of(Path::new(name)).ok(), format, "{name}");
    }
}

/// `TabixIndexCreator` without a dictionary: a `.vcf.gz` whose header has
/// no `##contig` line gets a `.tbi` naming the record contigs in file
/// order, each indexed as a contig of length 0, and every record found.
#[test]
fn tbi_without_dictionary_lists_record_contigs() {
    use noodles::core::Region;
    use noodles::csi::BinningIndex as _;
    let dir = scratch("tabix-no-contigs");
    let gz = dir.join("out.vcf.gz");
    let text: String = HEADER
        .lines()
        .filter(|line| !line.starts_with("##contig"))
        .map(|line| format!("{line}\n"))
        .collect();
    let header = VcfHeader::read(&mut text.as_bytes()).expect("a header");
    assert!(header.dictionary().is_none());
    let options = VcfOptions {
        index: true,
        ..VcfOptions::default()
    };
    let mut lines = records();
    // c2 first: the names follow the records, not a sort.
    lines.rotate_left(3001);
    let mut writer =
        VcfWriter::create_indexed_by(&gz, Arc::new(header), options, None).expect("creates");
    for line in &lines {
        writer.write_line(line).expect("writes");
    }
    writer.finish().expect("finishes");
    let index = noodles::tabix::fs::read(index_path(&gz)).expect("reads the index");
    let names: Vec<&[u8]> = index
        .header()
        .expect("a header")
        .reference_sequence_names()
        .iter()
        .map(|n| n.as_ref())
        .collect();
    assert_eq!(names, [b"c2".as_slice(), b"c1".as_slice()]);
    let mut reader = noodles::vcf::io::indexed_reader::Builder::default()
        .set_index(index)
        .build_from_path(&gz)
        .expect("opens");
    let read = reader.read_header().expect("header");
    for (contig, start, end, expected) in [("c1", 1, 50000, 3001), ("c2", 1, 3000, 200)] {
        let region: Region = format!("{contig}:{start}-{end}").parse().expect("region");
        let found = reader
            .query(&read, &region)
            .expect("query")
            .records()
            .count();
        assert_eq!(found, expected, "{contig}:{start}-{end}");
    }
    fs::remove_dir_all(dir).expect("clean");
}

/// A plain VCF with the index asked for gets tribble's `.idx` beside it,
/// renamed with it as one set; its header names the file's size.
#[test]
fn plain_output_gets_its_idx() {
    let dir = scratch("idx");
    let out = dir.join("out.vcf");
    let options = VcfOptions {
        index: true,
        md5: true,
        ..VcfOptions::default()
    };
    let written = write(&out, &records(), options).expect("writes");
    let idx = dir.join("out.vcf.idx");
    assert_eq!(written, [out.clone(), idx.clone(), md5_path(&out)]);
    let bytes = fs::read(&idx).expect("the .idx");
    assert_eq!(&bytes[..4], b"TIDX");
    let uri = crate::create_sequence_dictionary::file_uri(&out).expect("a URI");
    let size_at = 12 + uri.len() + 1;
    let size = i64::from_le_bytes(bytes[size_at..size_at + 8].try_into().unwrap());
    assert_eq!(size, fs::metadata(&out).expect("the VCF").len() as i64);
    assert_eq!(&bytes[12..12 + uri.len()], uri.as_bytes());
    fs::remove_dir_all(dir).expect("clean");
}

/// htsjdk's builder refuses the `.idx` of a plain VCF with no dictionary
/// before the file is made.
#[test]
fn plain_index_without_dictionary_fails_before_any_file() {
    let dir = scratch("idx-no-dictionary");
    let out = dir.join("out.vcf");
    let text = HEADER
        .replace("##contig=<ID=c1,length=50000>\n", "")
        .replace("##contig=<ID=c2,length=3000>\n", "");
    let header = VcfHeader::read(&mut text.as_bytes()).expect("a header");
    let options = VcfOptions {
        index: true,
        ..VcfOptions::default()
    };
    let error = VcfWriter::create(&out, &header, options)
        .err()
        .expect("refused");
    assert!(
        error
            .to_string()
            .contains("A reference dictionary is required for creating Tribble indices on the fly"),
        "{error}"
    );
    assert_eq!(fs::read_dir(&dir).expect("dir").count(), 0);
    let dictionary = Arc::new(vec![crate::vcf::Contig {
        name: "c1".to_owned(),
        length: Some(50000),
    }]);
    let mut writer =
        VcfWriter::create_indexed_by(&out, Arc::new(header), options, Some(dictionary))
            .expect("a dictionary given");
    writer
        .write_line("c1\t1\t.\tA\tC\t.\t.\t.\tGT\t0/1")
        .expect("writes");
    writer.finish().expect("finishes");
    assert!(dir.join("out.vcf.idx").exists());
    fs::remove_dir_all(dir).expect("clean");
}

/// Two inputs of a merge, each read by its own header: the first names
/// its samples out of sorted order, so its genotypes are decoded and
/// written in the order of the merged header; the second's go through as
/// read. The two encoders are made once and used in any order.
#[test]
fn write_line_from_interleaves_two_headers() {
    let dir = scratch("interleave");
    let out = dir.join("out.vcf");
    let unsorted = HEADER.replace("\tS1\n", "\tS2\tS1\n");
    let sorted = HEADER.replace("\tS1\n", "\tS1\tS2\n");
    let first = VcfHeader::read(&mut unsorted.as_bytes()).expect("a header");
    let second = VcfHeader::read(&mut sorted.as_bytes()).expect("a header");
    let merged = second.clone();
    let mut writer = VcfWriter::create(&out, &merged, VcfOptions::default()).expect("creates");
    writer.read_inputs(&[&first, &second]);
    writer
        .write_line_from(0, "c1\t1\t.\tA\tC\t.\t.\tDP=1\tGT\t0/1\t1/1")
        .expect("writes");
    writer
        .write_line_from(1, "c1\t2\t.\tA\tG\t.\t.\tDP=2\tGT\t0/1\t1/1")
        .expect("writes");
    writer
        .write_line_from(0, "c1\t3\t.\tA\tT\t.\t.\tDP=3\tGT\t0/0\t./.")
        .expect("writes");
    assert!(
        writer
            .write_line_from(2, "c1\t4\t.\tA\tT\t.\t.\t.\tGT\t0/0\t0/0")
            .is_err()
    );
    assert_eq!(writer.records(), 3);
    writer.finish().expect("finishes");
    let text = read_text(&out);
    let body: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(
        body,
        [
            "c1\t1\t.\tA\tC\t.\t.\tDP=1\tGT\t1/1\t0/1",
            "c1\t2\t.\tA\tG\t.\t.\tDP=2\tGT\t0/1\t1/1",
            "c1\t3\t.\tA\tT\t.\t.\tDP=3\tGT\t./.\t0/0",
        ]
    );
    fs::remove_dir_all(dir).expect("clean");
}
