use std::os::unix::fs::DirBuilderExt;

use super::*;

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-combine-arrays-{name}-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::DirBuilder::new()
        .mode(0o700)
        .create(&dir)
        .expect("scratch dir");
    dir
}

const CONTIGS: &str = "##contig=<ID=1,length=5000>\n##contig=<ID=2,length=3000>\n";
const KEYS: &str = "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
                    ##FORMAT=<ID=X,Number=1,Type=Integer,Description=\"x\">\n\
                    ##FORMAT=<ID=GTA,Number=1,Type=String,Description=\"a\">\n\
                    ##INFO=<ID=AC,Number=A,Type=Integer,Description=\"c\">\n\
                    ##INFO=<ID=AF,Number=A,Type=Float,Description=\"f\">\n\
                    ##INFO=<ID=AN,Number=1,Type=Integer,Description=\"n\">\n\
                    ##INFO=<ID=ALLELE_A,Number=1,Type=String,Description=\"a\">\n\
                    ##arrayType=GSA\n";

/// An arrays VCF header of one chip well: its sample-specific lines carry
/// `well`.
fn header(contigs: &str, well: &str, samples: &[&str]) -> String {
    format!(
        "##fileformat=VCFv4.2\n{contigs}{KEYS}##sampleAlias={well}\n##p95Red={well}\n\
         ##fileDate={well}\n##Restore=Restore|Restoration|{well}\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n",
        samples.join("\t")
    )
}

fn write(dir: &Path, name: &str, text: &str) -> PathBuf {
    let path = dir.join(name);
    std::fs::write(&path, text).expect("vcf");
    path
}

fn run(args: &[String]) -> Result<ToolOutput> {
    let inv = TOOL.parse(args)?;
    (TOOL.run)(&inv)
}

fn args(inputs: &[&Path], output: &Path, more: &[&str]) -> Vec<String> {
    let mut args: Vec<String> = inputs
        .iter()
        .map(|i| format!("I={}", i.display()))
        .collect();
    args.push(format!("O={}", output.display()));
    args.extend(more.iter().map(|s| (*s).to_owned()));
    args
}

fn text_of(path: &Path) -> String {
    let bytes = std::fs::read(path).expect("read");
    if bytes.starts_with(&[0x1f, 0x8b]) {
        let mut text = String::new();
        std::io::Read::read_to_string(
            &mut crate::gzip::GzipReader::new(std::io::BufReader::new(&bytes[..])),
            &mut text,
        )
        .expect("inflates");
        return text;
    }
    String::from_utf8(bytes).expect("text")
}

fn two_inputs(dir: &Path) -> (PathBuf, PathBuf) {
    let a = write(
        dir,
        "a.vcf",
        &(header(CONTIGS, "w1", &["B1"])
            + "1\t10\trs1\tA\tC\t.\tPASS\tALLELE_A=A\tGT:X:GTA\t0/1:5:0/1\n\
               2\t7\trs2\tG\tT\t.\tPASS\tALLELE_A=G\tGT:X\t1/1:9\n"),
    );
    let b = write(
        dir,
        "b.vcf",
        &(header(CONTIGS, "w2", &["S2", "S1"])
            + "1\t10\trs1\tA\tC\t.\tPASS\tALLELE_A=A\tGT:X\t0/0:1\t./.:2\n\
               2\t7\trs2\tG\tT\t.\tPASS\tALLELE_A=G\tGT\t0/1\t1/1\n"),
    );
    (a, b)
}

#[test]
fn combines_samples_in_input_then_sorted_order() {
    let dir = scratch("combine");
    let (a, b) = two_inputs(&dir);
    let out = dir.join("out.vcf");
    run(&args(&[&a, &b], &out, &[])).expect("runs");
    let text = text_of(&out);
    assert!(text.starts_with("##fileformat=VCFv4.2\n"), "{text}");
    assert!(text.contains("##arrayType=GSA\n"));
    for gone in ["sampleAlias", "p95Red", "fileDate", "Restore"] {
        assert!(!text.contains(&format!("##{gone}=")), "{gone}: {text}");
    }
    assert!(text.contains("\tFORMAT\tB1\tS1\tS2\n"), "{text}");
    assert!(
        text.contains(
            "1\t10\trs1\tA\tC\t.\tPASS\tAC=1;AF=0.250;ALLELE_A=A;AN=4\tGT:GTA:X\t\
             0/1:0/1:5\t./.:.:2\t0/0:.:1\n"
        ),
        "{text}"
    );
    assert!(
        text.contains(
            "2\t7\trs2\tG\tT\t.\tPASS\tAC=5;AF=0.833;ALLELE_A=G;AN=6\tGT:X\t1/1:9\t1/1\t0/1\n"
        ),
        "{text}"
    );
    // The index is written whether CREATE_INDEX is true or false.
    assert!(dir.join("out.vcf.idx").exists());
    let gz = dir.join("out.vcf.gz");
    run(&args(&[&a, &b], &gz, &["CREATE_INDEX=false"])).expect("runs");
    assert!(dir.join("out.vcf.gz.tbi").exists());
    assert_eq!(text_of(&gz), text);
}

#[test]
fn a_sample_in_two_inputs_fails() {
    let dir = scratch("twice");
    let (a, _) = two_inputs(&dir);
    let out = dir.join("out.vcf");
    let error = run(&args(&[&a, &a], &out, &[])).unwrap_err().to_string();
    assert!(
        error.contains("contains a sample entry (B1) that appears in another input file."),
        "{error}"
    );
    assert!(!out.exists());
}

#[test]
fn a_shorter_input_fails_and_leaves_no_file() {
    let dir = scratch("short");
    let (a, _) = two_inputs(&dir);
    let short = write(
        &dir,
        "short.vcf",
        &(header(CONTIGS, "w3", &["C1"]) + "1\t10\trs1\tA\tC\t.\tPASS\tALLELE_A=A\tGT\t0/1\n"),
    );
    let out = dir.join("out.vcf");
    std::fs::write(&out, "earlier").expect("earlier");
    for inputs in [
        [a.as_path(), short.as_path()],
        [short.as_path(), a.as_path()],
    ] {
        let error = run(&args(&inputs, &out, &[])).unwrap_err().to_string();
        assert!(
            error.contains("Mismatch in number of variants among input VCFs"),
            "{error}"
        );
        assert_eq!(std::fs::read_to_string(&out).expect("kept"), "earlier");
        assert!(!dir.join("out.vcf.idx").exists());
    }
}

#[test]
fn the_first_input_needs_contig_lines() {
    let dir = scratch("contigs");
    let bare = write(
        &dir,
        "bare.vcf",
        &(header("", "w1", &["A1"]) + "1\t10\trs1\tA\tC\t.\tPASS\t.\tGT\t0/1\n"),
    );
    let error = run(&args(&[&bare], &dir.join("o.vcf.gz"), &[]))
        .unwrap_err()
        .to_string();
    assert!(
        error.contains("A sequence dictionary must be available"),
        "{error}"
    );
    let error = run(&args(&[&bare], &dir.join("o.vcf"), &["CREATE_INDEX=false"]))
        .unwrap_err()
        .to_string();
    assert!(
        error.contains("A reference dictionary is required for creating Tribble indices"),
        "{error}"
    );
    let gz = dir.join("o.vcf.gz");
    run(&args(&[&bare], &gz, &["CREATE_INDEX=false"])).expect("runs");
    assert!(dir.join("o.vcf.gz.tbi").exists());
    assert!(text_of(&gz).contains("1\t10\trs1\tA\tC\t.\tPASS\tAC=1;AF=0.500;AN=2\tGT\t0/1\n"));
}

#[test]
fn an_output_that_is_an_input_is_refused() {
    let dir = scratch("refused");
    let (a, b) = two_inputs(&dir);
    let before = std::fs::read(&b).expect("read");
    let error = run(&args(&[&a, &b], &b, &[])).unwrap_err();
    assert!(matches!(error, Error::Usage(_)), "{error}");
    assert_eq!(std::fs::read(&b).expect("read"), before);
    // An `OUTPUT` named `.bcf` is a BCF (wave W20), as Picard writes it.
    let bcf = dir.join("o.bcf");
    run(&args(&[&a], &bcf, &["CREATE_INDEX=false"])).expect("runs");
    assert!(
        std::fs::read(&bcf)
            .expect("read")
            .starts_with(b"BCF\x02\x01")
    );
}

#[test]
fn lists_name_inputs_and_file_uris() {
    let dir = scratch("lists");
    let (a, b) = two_inputs(&dir);
    let list = write(
        &dir,
        "inputs.list",
        &format!("\n  {}\n\n{}\n", a.display(), url(&b)),
    );
    let out = dir.join("out.vcf");
    run(&args(&[&list], &out, &[])).expect("runs");
    assert!(text_of(&out).contains("\tFORMAT\tB1\tS1\tS2\n"));
    // A file: URI as INPUT is a relative path that does not exist.
    let given = [format!("I={}", url(&a)), format!("O={}", out.display())];
    assert!(run(&given).is_err());
}

fn url(path: &Path) -> String {
    format!("file://{}", path.display())
}

#[test]
fn the_merged_header_keeps_the_first_value_of_a_key() {
    let dir = scratch("first");
    let a = write(
        &dir,
        "a.vcf",
        &(header(CONTIGS, "w1", &["A1"]).replace("GSA", "first")
            + "1\t10\t.\tA\tC\t.\t.\t.\tGT\t0/1\n"),
    );
    let b = write(
        &dir,
        "b.vcf",
        &(header(CONTIGS, "w2", &["A2"]).replace("GSA", "second")
            + "1\t10\t.\tA\tC\t.\t.\t.\tGT\t1/1\n"),
    );
    let out = dir.join("out.vcf");
    run(&args(&[&a, &b], &out, &[])).expect("runs");
    let text = text_of(&out);
    assert!(text.contains("##arrayType=first\n"), "{text}");
    assert!(!text.contains("second"), "{text}");
    assert_eq!(sample_specific().len(), 37);
}
