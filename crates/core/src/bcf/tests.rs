use std::fs;
use std::path::{Path, PathBuf};

use super::*;

fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/bcf")
}

/// The header and every line of `reader` as the bytes htsjdk's VCF writer
/// writes (ISO-8859-1).
fn render_reader(mut reader: BcfReader) -> Result<Vec<u8>> {
    let mut text = reader.header_text().to_owned();
    let mut line = String::new();
    let mut side = None;
    while reader.next_line(&mut line, &mut side)? {
        text.push_str(&line);
        text.push('\n');
    }
    Ok(crate::java::iso_8859_1(&text).into_owned())
}

fn render_path(path: &Path) -> Result<Vec<u8>> {
    render_reader(BcfReader::open(path)?)
}

/// Every line of `path` with its side record.
fn lines(path: &Path) -> Vec<(String, SideRecord)> {
    let mut reader = BcfReader::open(path).expect("a BCF");
    let mut out = Vec::new();
    let mut line = String::new();
    let mut side = None;
    while reader.next_line(&mut line, &mut side).expect("a record") {
        out.push((line.clone(), side.clone().expect("a side record")));
    }
    out
}

/// The `.bcf` fixtures with a Picard file of `suffix` beside them.
fn with_picard(suffix: &str) -> Vec<(PathBuf, PathBuf)> {
    let mut out: Vec<(PathBuf, PathBuf)> = fs::read_dir(fixtures())
        .expect("tests/data/bcf")
        .filter_map(|entry| {
            let path = entry.ok()?.path();
            let name = path.file_name()?.to_str()?.strip_suffix(".bcf")?.to_owned();
            let picard = path.with_file_name(format!("{name}{suffix}"));
            picard.exists().then_some((path, picard))
        })
        .collect();
    out.sort();
    out
}

#[test]
fn decodes_every_fixture_as_picard_prints_it() {
    let cases = with_picard(".pk.vcf");
    assert!(cases.len() >= 25, "{} fixtures", cases.len());
    let mut failures = Vec::new();
    for (bcf, picard) in &cases {
        let want = fs::read(picard).expect("Picard's VCF");
        match render_path(bcf) {
            Err(error) => failures.push(format!("{}: {error}", bcf.display())),
            Ok(got) if got != want => {
                let got = String::from_utf8_lossy(&got).into_owned();
                let want = String::from_utf8_lossy(&want).into_owned();
                let first = got
                    .lines()
                    .zip(want.lines())
                    .find(|(g, w)| g != w)
                    .map(|(g, w)| format!("got  {g}\nwant {w}"))
                    .unwrap_or_else(|| {
                        format!(
                            "{} lines, Picard {}",
                            got.lines().count(),
                            want.lines().count()
                        )
                    });
                failures.push(format!("{}:\n{first}", bcf.display()));
            }
            Ok(_) => {}
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn int8_minus_127_is_a_value() {
    let path = fixtures().join("iint.bcf");
    let bytes = fs::read(&path).expect("iint.bcf");
    // `IV=-127` is stored as one INT8 (type byte 0x11) holding 0x81, the
    // value htslib reads as the end of a vector.
    assert!(bytes.windows(2).any(|w| w == [0x11, 0x81]));
    let lines = lines(&path);
    assert!(lines[5].0.ends_with("\tIV=-127"), "{}", lines[5].0);
    assert!(lines[8].0.ends_with("\tIV=-127,5"), "{}", lines[8].0);
    assert!(lines[9].0.ends_with("\tIV=-32767,1"), "{}", lines[9].0);
    assert!(
        lines[10].0.ends_with("\tIV=-2147483647,1"),
        "{}",
        lines[10].0
    );
}

#[test]
fn dictionary_ignores_idx() {
    let plain = BcfReader::open(&fixtures().join("calls.bcf")).expect("calls.bcf");
    let idx = BcfReader::open(&fixtures().join("idx_header.bcf")).expect("idx_header.bcf");
    assert_eq!(plain.dictionary(), idx.dictionary());
    assert!(idx.header_text().contains(",IDX=40>"));
    let body = |text: Vec<u8>| -> Vec<String> {
        String::from_utf8(text)
            .expect("text")
            .lines()
            .filter(|l| !l.starts_with("##"))
            .map(str::to_owned)
            .collect()
    };
    assert_eq!(
        body(render_reader(idx).expect("decoded")),
        body(fs::read(fixtures().join("calls.pk.vcf")).expect("Picard's VCF"))
    );
    // The header's input order decides, not `IDX`.
    let header = "##fileformat=VCFv4.2\n\
        ##INFO=<ID=B,Number=1,Type=Integer,Description=\"b\",IDX=1>\n\
        ##FILTER=<ID=f,Description=\"f\",IDX=9>\n\
        ##INFO=<ID=A,Number=1,Type=Integer,Description=\"a\",IDX=2>\n\
        ##FORMAT=<ID=B,Number=1,Type=Integer,Description=\"b\">\n\
        ##contig=<ID=c1,length=10,IDX=4>\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    let header = VcfHeader::read(&mut header.as_bytes()).expect("a header");
    assert_eq!(Dictionary::of(&header).names(), ["PASS", "B", "f", "A"]);
}

#[test]
fn bgzf_and_minor_2_are_refused_with_picards_sentences() {
    for name in [
        "bcftools",
        "bcftools_raw22",
        "minor2",
        "minor0",
        "major3",
        "magic_only",
    ] {
        let path = fixtures().join(format!("{name}.bcf"));
        let want = fs::read_to_string(fixtures().join(format!("{name}.pk.err"))).expect("err");
        let error = BcfReader::open(&path).err().expect("refused").to_string();
        assert!(error.contains(want.trim()), "{name}: {error}");
        let error = crate::vcf::VcfLines::open(&path)
            .err()
            .expect("refused")
            .to_string();
        assert!(error.contains(want.trim()), "{name} as VCF lines: {error}");
    }
}

#[test]
fn cut_files_fail_as_picard() {
    // `ploidy0` fails in Picard's writer (its own test); `not_bcf` has no
    // BCF magic, so it is read as VCF text (ruling R2).
    let cases: Vec<_> = with_picard(".pk.err")
        .into_iter()
        .filter(|(bcf, _)| {
            !matches!(
                bcf.file_stem().and_then(|s| s.to_str()),
                Some("ploidy0" | "not_bcf")
            )
        })
        .collect();
    assert!(cases.len() >= 20, "{} cases", cases.len());
    let mut failures = Vec::new();
    for (bcf, picard) in &cases {
        let want = fs::read_to_string(picard).expect("Picard's message");
        match render_path(bcf) {
            Ok(_) => failures.push(format!(
                "{}: read, Picard fails: {}",
                bcf.display(),
                want.trim()
            )),
            Err(error) if !error.to_string().contains(want.trim()) => failures.push(format!(
                "{}:\ngot  {error}\nwant {}",
                bcf.display(),
                want.trim()
            )),
            Err(_) => {}
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// A typed value of INT8 values.
fn int8s(values: &[i8]) -> Vec<u8> {
    let mut out = vec![((values.len() as u8) << 4) | 1];
    out.extend(values.iter().map(|&v| v as u8));
    out
}

fn chars(text: &str) -> Vec<u8> {
    let mut out = vec![((text.len() as u8) << 4) | 7];
    out.extend(text.as_bytes());
    out
}

/// A BCF 2.1 of `header` (the text; a NUL is added) and records of
/// (sites, genotypes) blocks.
fn bcf(header: &str, records: &[(Vec<u8>, Vec<u8>)]) -> Vec<u8> {
    let mut out = b"BCF\x02\x01".to_vec();
    let text = [header.as_bytes(), b"\0"].concat();
    out.extend((text.len() as i32).to_le_bytes());
    out.extend(text);
    for (sites, genotypes) in records {
        out.extend((sites.len() as u32).to_le_bytes());
        out.extend((genotypes.len() as u32).to_le_bytes());
        out.extend(sites);
        out.extend(genotypes);
    }
    out
}

/// The sites block of a biallelic SNP `A` to `C` at `pos` (1-based) on
/// contig 0, `QUAL` missing, no `ID`, no `FILTER`, `info` pairs after.
fn snp_sites(pos: i32, n_info: u32, n_format: u32, samples: u32, info: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    for value in [0, pos - 1, 1] {
        out.extend(value.to_le_bytes());
    }
    out.extend(0x7F80_0001u32.to_le_bytes());
    out.extend(((2u32 << 16) | n_info).to_le_bytes());
    out.extend(((n_format << 24) | samples).to_le_bytes());
    out.push(0x07);
    out.extend(chars("A"));
    out.extend(chars("C"));
    out.push(0x01);
    out.extend(info);
    out
}

const SYNTHETIC: &str = "##fileformat=VCFv4.2\n\
    ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
    ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
    ##FORMAT=<ID=FF,Number=.,Type=Float,Description=\"floats\">\n\
    ##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n\
    ##contig=<ID=c1,length=100>\n\
    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n";

/// A fresh directory for one test's files.
fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("bammetrics-bcf-{}-{name}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("a directory");
    dir
}

fn synthetic(dir: &Path, name: &str, records: &[(Vec<u8>, Vec<u8>)]) -> PathBuf {
    let path = dir.join(name);
    fs::write(&path, bcf(SYNTHETIC, records)).expect("written");
    path
}

#[test]
fn side_record_keeps_f32_and_uncapped_gq() {
    let qd = lines(&fixtures().join("qd.bcf"));
    assert!(qd[0].0.contains("\tFS=60.00;QD=2.00\t"), "{}", qd[0].0);
    assert_eq!(qd[0].1.float("QD", None, 0), Some(1.999_999_9_f32));
    assert_eq!(qd[0].1.float("FS", None, 0), Some(60.000_000_1_f32));
    assert!(qd[0].1.float("QD", None, 0).unwrap() < 2.0);
    let dir = scratch("gq");
    // Dictionary: PASS 0, GT 1, GQ 2, FF 3, AF 4. GQ 150 as INT16, FF of
    // S2 a float 0.1 and a missing one.
    let mut genotypes = Vec::new();
    genotypes.extend(int8s(&[1]));
    genotypes.extend([0x21, 0x02, 0x04, 0x04, 0x05]);
    genotypes.extend(int8s(&[2]));
    genotypes.push(0x12);
    genotypes.extend(150i16.to_le_bytes());
    genotypes.extend((-1i16).to_le_bytes());
    genotypes.extend(int8s(&[3]));
    genotypes.push(0x25);
    for bits in [0x7F80_0001u32, 0x7F80_0001, 0.1f32.to_bits(), 0x7F80_0001] {
        genotypes.extend(bits.to_le_bytes());
    }
    let mut info = int8s(&[4]);
    info.push(0x15);
    info.extend(0.000_5f32.to_bits().to_le_bytes());
    let path = synthetic(
        &dir,
        "gq.bcf",
        &[(snp_sites(10, 1, 3, 2, &info), genotypes)],
    );
    let read = lines(&path);
    assert_eq!(
        read[0].0,
        "c1\t10\t.\tA\tC\t.\t.\tAF=5.000e-04\tGT:FF:GQ\t0/1:.:99\t1|1:0.100"
    );
    let side = &read[0].1;
    assert_eq!(side.gq(0), Some(150));
    assert_eq!(side.gq(1), None);
    assert_eq!(side.float("AF", None, 0), Some(0.000_5));
    assert_eq!(side.float("FF", Some(1), 0), Some(0.1));
    assert_eq!(side.float("FF", Some(0), 0), None);
}

#[test]
fn ploidy_zero_decodes_and_is_flagged() {
    let path = fixtures().join("ploidy0.bcf");
    let read = lines(&path);
    assert_eq!(read.len(), 1);
    assert_eq!(read[0].0, "chr1\t1\t.\tA\tC\t.\t.\t.\tGT\t0/1\t.\t1/1");
    assert_eq!(read[0].1.ploidy_zero, [1]);
    // Picard decodes it and fails when it writes it: the writer's part.
    let picard = fs::read_to_string(fixtures().join("ploidy0.pk.err")).expect("Picard's message");
    assert_eq!(
        picard.trim(),
        "GTs cannot be missing for some samples if they are available for others in the record"
    );
    // A record whose samples all have no alleles prints `GT` and `.` each.
    let dir = scratch("none");
    let mut genotypes = int8s(&[1]);
    genotypes.extend([0x21, 0x80, 0x80, 0x80, 0x80]);
    let path = synthetic(&dir, "none.bcf", &[(snp_sites(5, 0, 1, 2, &[]), genotypes)]);
    let read = lines(&path);
    assert_eq!(read[0].0, "c1\t5\t.\tA\tC\t.\t.\t.\tGT\t.\t.");
    assert_eq!(read[0].1.ploidy_zero, [0, 1]);
}

#[test]
fn a_bcf_is_read_by_the_vcf_readers_by_its_content() {
    let want = fs::read_to_string(fixtures().join("calls.pk.vcf")).expect("Picard's VCF");
    for name in [
        "calls.bcf",
        "named/calls.vcf",
        "named/calls.BCF",
        "named/calls.bcf.gz",
    ] {
        let mut lines = crate::vcf::VcfLines::open(&fixtures().join(name)).expect(name);
        let mut text = lines.header().text();
        let mut line = String::new();
        while lines.next_line(&mut line).expect("a line") {
            text.push_str(&line);
            text.push('\n');
        }
        assert_eq!(text, want, "{name}");
        assert!(crate::vcf::is_vcf(&fixtures().join(name)), "{name}");
    }
    // VCF text named `.bcf` is read as text.
    let text = crate::vcf::VcfLines::open(&fixtures().join("named/text.bcf")).expect("text.bcf");
    assert_eq!(text.header().samples(), ["S1", "S2", "S3"]);
    let variants = crate::vcf::VcfReader::open(&fixtures().join("calls.bcf"))
        .expect("calls.bcf")
        .variants()
        .expect("records");
    assert_eq!(
        variants.len(),
        want.lines().filter(|l| !l.starts_with('#')).count()
    );
    assert!(crate::vcf::is_vcf(&fixtures().join("bcftools.bcf")));
}

/// A directory of its own, removed on drop.
struct Dir(PathBuf);

impl Dir {
    fn path(&self) -> &Path {
        &self.0
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// Copy `input` (a VCF or BCF) to `output` through the VCF writer, as
/// Picard's `VcfFormatConverter` copies it.
fn convert(input: &Path, output: &Path, index: bool) -> Result<Vec<PathBuf>> {
    use crate::stage::variant::VcfLine;
    use crate::vcf::VcfLines;
    use crate::vcf_writer::{VcfOptions, VcfWriter};
    let mut lines = VcfLines::open(input)?;
    let options = VcfOptions {
        index,
        ..VcfOptions::default()
    };
    let mut writer = VcfWriter::create(output, lines.header(), options)?;
    let mut line = String::new();
    let mut side = None;
    while lines.next_line_with_side(&mut line, &mut side)? {
        writer.write_record(&VcfLine {
            text: line.clone(),
            side: side.clone(),
        })?;
    }
    writer.finish()
}

/// The fixtures `NAME.bcf` Picard wrote from `NAME.vcf`.
fn picard_conversions() -> Vec<(PathBuf, PathBuf)> {
    let mut out: Vec<(PathBuf, PathBuf)> = fs::read_dir(fixtures())
        .expect("tests/data/bcf")
        .filter_map(|entry| {
            let path = entry.ok()?.path();
            let name = path.file_name()?.to_str()?.strip_suffix(".vcf")?;
            if name.ends_with(".pk") {
                return None;
            }
            let bcf = path.with_file_name(format!("{name}.bcf"));
            bcf.exists().then_some((path, bcf))
        })
        .collect();
    out.sort();
    out
}

/// The first byte where two files differ, for a failure message.
fn first_difference(got: &[u8], want: &[u8]) -> String {
    let at = got
        .iter()
        .zip(want)
        .position(|(a, b)| a != b)
        .unwrap_or(got.len().min(want.len()));
    format!(
        "{} bytes, Picard {}; first difference at byte {at}: {:02x?} against {:02x?}",
        got.len(),
        want.len(),
        &got[at.min(got.len())..(at + 16).min(got.len())],
        &want[at.min(want.len())..(at + 16).min(want.len())]
    )
}

#[test]
fn vcf_to_bcf_equals_picard_bytes() {
    let cases = picard_conversions();
    assert!(cases.len() >= 29, "{} fixtures", cases.len());
    let dir = scratch("vcf_to_bcf");
    let dir = Dir(dir);
    let mut failures = Vec::new();
    for (vcf, bcf) in &cases {
        let out = dir.path().join(bcf.file_name().expect("a name"));
        let want = fs::read(bcf).expect("Picard's BCF");
        match convert(vcf, &out, false) {
            Err(error) => failures.push(format!("{}: {error}", vcf.display())),
            Ok(_) => {
                let got = fs::read(&out).expect("the BCF");
                if got != want {
                    failures.push(format!(
                        "{}: {}",
                        vcf.display(),
                        first_difference(&got, &want)
                    ));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn bcf_to_bcf_equals_picard_bytes() {
    // Picard's copy of its own BCF is the same file but for three:
    // `NAME.pk.bcf` holds those.
    let cases = with_picard(".pk.vcf");
    let dir = scratch("bcf_to_bcf");
    let dir = Dir(dir);
    let mut failures = Vec::new();
    let mut checked = 0;
    for (bcf, _) in &cases {
        if !bcf.with_extension("bcf.idx").exists() {
            // A byte edit of another fixture: not a file Picard wrote.
            continue;
        }
        checked += 1;
        let out = dir.path().join(bcf.file_name().expect("a name"));
        // Picard's own copy where it differs from its input.
        let picard = bcf.with_extension("pk.bcf");
        let want = fs::read(if picard.exists() { &picard } else { bcf }).expect("the BCF");
        match convert(bcf, &out, false) {
            Err(error) => failures.push(format!("{}: {error}", bcf.display())),
            Ok(_) => {
                let got = fs::read(&out).expect("the copy");
                if got != want {
                    failures.push(format!(
                        "{}: {}",
                        bcf.display(),
                        first_difference(&got, &want)
                    ));
                }
            }
        }
    }
    assert!(checked >= 27, "{checked} fixtures");
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// An `.idx` with its URI and modification time cut out, as
/// `test_tribble_index.py` masks them: magic, type and version, then the
/// rest after the URI's NUL, size kept, the 8 bytes of time zeroed.
fn masked_index(bytes: &[u8]) -> Vec<u8> {
    let uri_end = 12 + bytes[12..].iter().position(|&b| b == 0).expect("a URI");
    let mut out = bytes[..12].to_vec();
    out.extend_from_slice(&bytes[uri_end + 1..uri_end + 9]);
    out.extend_from_slice(&[0; 8]);
    out.extend_from_slice(&bytes[uri_end + 17..]);
    out
}

#[test]
fn index_beside_bcf_matches_picard_masked() {
    let dir = scratch("bcf_index");
    let dir = Dir(dir);
    let mut failures = Vec::new();
    let mut checked = 0;
    for (vcf, bcf) in picard_conversions() {
        let picard = bcf.with_extension("bcf.idx");
        if !picard.exists() {
            continue;
        }
        checked += 1;
        let out = dir.path().join(bcf.file_name().expect("a name"));
        match convert(&vcf, &out, true) {
            Err(error) => failures.push(format!("{}: {error}", vcf.display())),
            Ok(written) => {
                let index = out.with_extension("bcf.idx");
                assert_eq!(written, vec![out.clone(), index.clone()]);
                let got = masked_index(&fs::read(&index).expect("the index"));
                let want = masked_index(&fs::read(&picard).expect("Picard's index"));
                if got != want {
                    failures.push(format!(
                        "{}: {}",
                        vcf.display(),
                        first_difference(&got, &want)
                    ));
                }
            }
        }
    }
    assert!(checked >= 29, "{checked} fixtures");
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn refusals_match_picard() {
    let data = fixtures().join("..");
    let dir = scratch("bcf_refused");
    let dir = Dir(dir);
    for (name, source) in [
        ("filter_nocontig", "vcf_tools/filter_nocontig.vcf"),
        ("intervals", "intervals.vcf"),
        ("fix_header", "vcf_tools/fix_header.vcf"),
        ("filter_edges", "vcf_tools/filter_edges.vcf"),
        ("bad_filter", "vcf_writer/bad_filter.vcf"),
        ("corners", "vcf_writer/corners.vcf"),
    ] {
        let want = fs::read_to_string(
            fixtures()
                .join("refused")
                .join(format!("{name}.index_false.pk.err")),
        )
        .expect("Picard's message");
        let out = dir.path().join(format!("{name}.bcf"));
        let error = convert(&data.join(source), &out, false)
            .expect_err(name)
            .to_string();
        assert!(
            error.contains(want.trim()),
            "{name}: {error}\nPicard: {want}"
        );
        assert!(!out.exists(), "{name}: a failed run leaves no file");
    }
}

#[test]
fn a_sample_with_no_alleles_is_copied_as_picard_copies_it() {
    // Picard reads `ploidy0.bcf` and writes it back byte for byte: its
    // genotype block is never decoded. Written as VCF it fails.
    let dir = scratch("bcf_ploidy0");
    let dir = Dir(dir);
    let source = fixtures().join("ploidy0.bcf");
    let out = dir.path().join("ploidy0.bcf");
    convert(&source, &out, false).expect("copied");
    assert_eq!(
        fs::read(&out).expect("the copy"),
        fs::read(&source).expect("the fixture")
    );
}

/// [`SYNTHETIC`] with `samples` samples.
fn many_samples(samples: usize) -> String {
    let names: Vec<String> = (0..samples).map(|i| format!("S{i:07}")).collect();
    SYNTHETIC.replace("S1\tS2", &names.join("\t"))
}

/// The first error of reading every record of `bytes`.
fn read_error(dir: &Path, name: &str, bytes: Vec<u8>) -> String {
    let path = dir.join(name);
    fs::write(&path, bytes).expect("written");
    let mut reader = BcfReader::open(&path).expect("a header");
    let (mut line, mut side) = (String::new(), None);
    loop {
        match reader.next_line(&mut line, &mut side) {
            Ok(true) => {}
            Ok(false) => panic!("{name} read to its end"),
            Err(error) => return error.to_string(),
        }
    }
}

#[test]
fn a_forged_genotype_block_reads_64_bytes_past_its_end_in_all() {
    let dir = scratch("slack");
    // FF (dictionary 3) as 64 INT8s per sample in an empty block: the
    // first sample takes the whole slack, the second fails. The slack
    // was per value before, so 64 values per sample decoded.
    let mut genotypes = int8s(&[3]);
    genotypes.extend([0xF1, 0x11, 64]);
    let error = read_error(
        &dir,
        "vector.bcf",
        bcf(SYNTHETIC, &[(snp_sites(5, 0, 1, 2, &[]), genotypes)]),
    );
    assert!(error.contains("longer than the 0 bytes left"), "{error}");
    // GQ (dictionary 2), one INT8 per sample, no byte for any of 1,000
    // samples: the 65th sample fails.
    let mut genotypes = int8s(&[2]);
    genotypes.push(0x11);
    let error = read_error(
        &dir,
        "single.bcf",
        bcf(
            &many_samples(1000),
            &[(snp_sites(5, 0, 1, 1000, &[]), genotypes)],
        ),
    );
    assert!(error.contains("read 65 bytes past its end"), "{error}");
    // 127 generic fields of 64 values each, 2,000 samples: one value per
    // field at most, then the error.
    let mut genotypes = Vec::new();
    for _ in 0..127 {
        genotypes.extend(int8s(&[3]));
        genotypes.extend([0xF1, 0x11, 64]);
    }
    let error = read_error(
        &dir,
        "fields.bcf",
        bcf(
            &many_samples(2000),
            &[(snp_sites(5, 0, 127, 2000, &[]), genotypes)],
        ),
    );
    assert!(error.contains("bytes left in its block"), "{error}");
    // A string past the end takes nothing past it, so a valid record
    // after one still reads.
    let mut genotypes = int8s(&[1]);
    genotypes.extend([0x21, 0x02, 0x04, 0x04, 0x05]);
    let read = lines(&synthetic(
        &dir,
        "fine.bcf",
        &[(snp_sites(5, 0, 1, 2, &[]), genotypes)],
    ));
    assert_eq!(read[0].0, "c1\t5\t.\tA\tC\t.\t.\t.\tGT\t0/1\t1|1");
}

#[test]
fn a_record_line_over_the_cap_fails_as_it_grows() {
    assert_eq!(
        BcfReader::open(&fixtures().join("calls.bcf"))
            .expect("calls.bcf")
            .max_line_bytes,
        crate::vcf::MAX_LINE_BYTES
    );
    let dir = scratch("cap");
    // GT of 1,000 samples: 4 bytes each after the 19 of the site.
    let mut genotypes = int8s(&[1]);
    genotypes.push(0x21);
    for _ in 0..1000 {
        genotypes.extend([0x02, 0x04]);
    }
    let path = dir.join("wide.bcf");
    fs::write(
        &path,
        bcf(
            &many_samples(1000),
            &[(snp_sites(5, 0, 1, 1000, &[]), genotypes)],
        ),
    )
    .expect("written");
    let full = lines(&path);
    assert_eq!(full[0].0.len(), 19 + 4 * 1000);
    let mut reader = BcfReader::open(&path)
        .expect("a header")
        .with_max_line_bytes(2000);
    let (mut line, mut side) = (String::new(), None);
    let error = reader
        .next_line(&mut line, &mut side)
        .unwrap_err()
        .to_string();
    assert!(error.contains("a line is over 2000 bytes"), "{error}");
    // It stopped one sample past the cap.
    assert!(line.len() <= 2004, "{}", line.len());
    let mut reader = BcfReader::open(&path)
        .expect("a header")
        .with_max_line_bytes(19 + 4 * 1000);
    assert!(reader.next_line(&mut line, &mut side).expect("a record"));
}
