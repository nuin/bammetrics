use std::os::unix::fs::DirBuilderExt;

use super::*;

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-merge-vcfs-{name}-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::DirBuilder::new()
        .mode(0o700)
        .create(&dir)
        .expect("scratch dir");
    dir
}

const CONTIGS: &str = "##contig=<ID=c1,length=5000>\n##contig=<ID=c2,length=3000>\n";
const KEYS: &str = "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
                    ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n";

fn header(contigs: &str, extra: &str, samples: &[&str]) -> String {
    let columns = if samples.is_empty() {
        String::new()
    } else {
        format!("\tFORMAT\t{}", samples.join("\t"))
    };
    format!(
        "##fileformat=VCFv4.2\n{contigs}{KEYS}{extra}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\t\
         INFO{columns}\n"
    )
}

fn record(contig: &str, pos: u32, id: &str, gts: &[&str]) -> String {
    let genotypes = if gts.is_empty() {
        String::new()
    } else {
        format!("\tGT\t{}", gts.join("\t"))
    };
    format!("{contig}\t{pos}\t{id}\tA\tC\t30\tPASS\tDP=3{genotypes}\n")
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

fn merged(inputs: &[&Path], output: &Path, more: &[&str]) -> Result<String> {
    run(&args(inputs, output, more))?;
    Ok(std::fs::read_to_string(output).expect("output"))
}

fn lines<'t>(text: &'t str, prefix: &str) -> Vec<&'t str> {
    text.lines().filter(|l| l.starts_with(prefix)).collect()
}

fn ids(text: &str) -> Vec<&str> {
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').nth(2).unwrap_or_default())
        .collect()
}

#[test]
fn records_merge_by_contig_and_start() {
    let dir = scratch("order");
    let a = write(
        &dir,
        "a.vcf",
        &(header(CONTIGS, "", &[]) + &record("c1", 5, "a5", &[]) + &record("c2", 1, "a21", &[])),
    );
    let b = write(
        &dir,
        "b.vcf",
        &(header(CONTIGS, "", &[]) + &record("c1", 3, "b3", &[]) + &record("c1", 9, "b9", &[])),
    );
    let out = dir.join("m.vcf");
    let text = merged(&[&a, &b], &out, &[]).expect("merges");
    assert_eq!(ids(&text), ["b3", "a5", "b9", "a21"]);
    assert!(dir.join("m.vcf.idx").exists());
    let out = dir.join("n.vcf");
    merged(&[&a, &b], &out, &["CREATE_INDEX=false"]).expect("merges");
    assert!(!dir.join("n.vcf.idx").exists());
}

#[test]
fn sample_columns_are_sorted_and_genotypes_follow_the_names() {
    let dir = scratch("samples");
    let a = write(
        &dir,
        "a.vcf",
        &(header(CONTIGS, "", &["S3", "S1"]) + &record("c1", 5, "a", &["0/0", "0/1"])),
    );
    let b = write(
        &dir,
        "b.vcf",
        &(header(CONTIGS, "", &["S1", "S3"]) + &record("c1", 6, "b", &["0/1", "0/0"])),
    );
    let text = merged(&[&a, &b], &dir.join("m.vcf"), &[]).expect("merges");
    assert!(text.contains("\tFORMAT\tS1\tS3\n"), "{text}");
    for line in text.lines().filter(|l| !l.starts_with('#')) {
        assert!(line.ends_with("GT\t0/1\t0/0"), "{line}");
    }
    let other = write(
        &dir,
        "o.vcf",
        &(header(CONTIGS, "", &["S1", "S4"]) + &record("c1", 7, "o", &["0/1", "0/0"])),
    );
    let error = merged(&[&a, &other], &dir.join("x.vcf"), &[]).expect_err("samples differ");
    assert!(
        error
            .to_string()
            .contains("has sample entries that don't match the other files"),
        "{error}"
    );
    assert!(!dir.join("x.vcf").exists());
}

#[test]
fn a_sites_only_first_input_leaves_the_sample_list_to_the_next() {
    let dir = scratch("sites");
    let a = write(
        &dir,
        "a.vcf",
        &(header(CONTIGS, "", &[]) + &record("c1", 5, "a", &[])),
    );
    let b = write(
        &dir,
        "b.vcf",
        &(header(CONTIGS, "", &["S1"]) + &record("c1", 6, "b", &["0/1"])),
    );
    let text = merged(&[&a, &b], &dir.join("m.vcf"), &[]).expect("merges");
    assert!(text.contains("\tFORMAT\tS1\n"));
    let sites = text
        .lines()
        .find(|l| l.contains("\ta\t"))
        .expect("site record");
    // VCFEncoder writes a no-call per sample for a record with no genotypes.
    assert!(sites.ends_with("\tDP=3\tGT\t./."), "{sites}");
    assert!(merged(&[&b, &a], &dir.join("x.vcf"), &[]).is_err());
}

#[test]
fn an_input_without_contigs_takes_the_dictionary_or_the_first_inputs() {
    let dir = scratch("dictionary");
    let bare = header("", "", &[]) + &record("c1", 5, "n", &[]);
    let a = write(
        &dir,
        "a.vcf",
        &(header(CONTIGS, "", &[]) + &record("c1", 3, "a", &[])),
    );
    let n = write(&dir, "n.vcf", &bare);
    let text = merged(&[&a, &n], &dir.join("m.vcf"), &[]).expect("takes the first's");
    assert_eq!(ids(&text), ["a", "n"]);
    assert_eq!(lines(&text, "##contig").len(), 2);
    let error = merged(&[&n], &dir.join("x.vcf"), &[]).expect_err("no dictionary");
    assert!(
        error
            .to_string()
            .contains("A sequence dictionary must be available"),
        "{error}"
    );
    let dict = write(
        &dir,
        "d.dict",
        "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:5000\tAS:hg19\n@SQ\tSN:c2\tLN:3000\n",
    );
    let text = merged(
        &[&n],
        &dir.join("d.vcf"),
        &[&format!("D={}", dict.display())],
    )
    .expect("takes the dictionary");
    assert!(
        text.contains("##contig=<ID=c1,length=5000,assembly=hg19>\n"),
        "{text}"
    );
    assert!(dir.join("d.vcf.idx").exists());
}

#[test]
fn contigs_must_be_a_compatible_subset() {
    let dir = scratch("contigs");
    let a = write(
        &dir,
        "a.vcf",
        &(header(CONTIGS, "", &[]) + &record("c1", 3, "a", &[])),
    );
    let subset = write(
        &dir,
        "s.vcf",
        &(header("##contig=<ID=c1,length=5000>\n", "", &[]) + &record("c1", 4, "s", &[])),
    );
    assert!(merged(&[&a, &subset], &dir.join("m.vcf"), &[]).is_ok());
    let swapped = write(
        &dir,
        "w.vcf",
        &(header(
            "##contig=<ID=c2,length=3000>\n##contig=<ID=c1,length=5000>\n",
            "",
            &[],
        ) + &record("c1", 4, "w", &[])),
    );
    let error = merged(&[&a, &swapped], &dir.join("x.vcf"), &[]).expect_err("order differs");
    assert!(
        error
            .to_string()
            .contains("are not compatible with the others"),
        "{error}"
    );
}

#[test]
fn the_first_comment_lands_and_headers_merge() {
    let dir = scratch("headers");
    let a = write(
        &dir,
        "a.vcf",
        &(header(
            CONTIGS,
            "##INFO=<ID=XX,Number=1,Type=Integer,Description=\"a\">\n##source=first\n",
            &[],
        ) + &record("c1", 3, "a", &[])),
    );
    let b = write(
        &dir,
        "b.vcf",
        &(header(
            CONTIGS,
            "##INFO=<ID=XX,Number=2,Type=Integer,Description=\"b\">\n##source=second\n",
            &[],
        ) + &record("c1", 4, "b", &[])),
    );
    let text = merged(
        &[&a, &b],
        &dir.join("m.vcf"),
        &["COMMENT=one", "COMMENT=two"],
    )
    .expect("merges");
    assert!(text.contains("##INFO=<ID=XX,Number=.,Type=Integer,Description=\"a\">\n"));
    assert_eq!(lines(&text, "##source"), ["##source=first"]);
    assert_eq!(
        lines(&text, "##MergeVcfs.comment"),
        ["##MergeVcfs.comment=one"]
    );
    let clash = write(
        &dir,
        "c.vcf",
        &(header(
            CONTIGS,
            "##INFO=<ID=XX,Number=1,Type=String,Description=\"c\">\n",
            &[],
        ) + &record("c1", 5, "c", &[])),
    );
    let error = merged(&[&a, &clash], &dir.join("x.vcf"), &[]).expect_err("types collide");
    assert!(
        error.to_string().contains("Incompatible header types"),
        "{error}"
    );
}

#[test]
fn an_input_out_of_order_fails_and_leaves_no_file() {
    let dir = scratch("unsorted");
    let a = write(
        &dir,
        "a.vcf",
        &(header(CONTIGS, "", &[]) + &record("c1", 9, "a9", &[]) + &record("c1", 4, "a4", &[])),
    );
    let out = dir.join("m.vcf");
    std::fs::write(&out, "earlier").expect("earlier");
    let error = merged(&[&a], &out, &[]).expect_err("not sorted");
    assert!(
        error
            .to_string()
            .contains("not sorted according to the comparator")
    );
    assert_eq!(std::fs::read(&out).expect("kept"), b"earlier");
    assert!(!dir.join("m.vcf.idx").exists());
}

#[test]
fn the_output_may_not_be_an_input_or_a_list() {
    let dir = scratch("refused");
    let a = write(
        &dir,
        "a.vcf",
        &(header(CONTIGS, "", &[]) + &record("c1", 9, "a", &[])),
    );
    let before = std::fs::read(&a).expect("input");
    let error = run(&args(&[&a], &a, &[])).expect_err("refused");
    assert!(error.to_string().contains("is an input"), "{error}");
    assert_eq!(std::fs::read(&a).expect("input"), before);
    let list = write(&dir, "in.txt", &format!("{}\n", a.display()));
    assert!(run(&args(&[&list], &list, &[])).is_err());
    assert_eq!(
        std::fs::read_to_string(&list).expect("list"),
        format!("{}\n", a.display())
    );
}

#[test]
fn an_empty_list_fails_with_each_index_setting() {
    let dir = scratch("empty");
    let list = write(&dir, "e.list", "\n\n");
    let error = run(&args(&[&list], &dir.join("m.vcf"), &[])).expect_err("no input");
    assert!(
        error
            .to_string()
            .contains("Index creation failed. A sequence dictionary must be available"),
        "{error}"
    );
    let error =
        run(&args(&[&list], &dir.join("m.vcf"), &["CREATE_INDEX=false"])).expect_err("no input");
    assert!(
        error
            .to_string()
            .contains("One or more CloseableIterators must be provided.")
    );
}

#[test]
fn a_gl_format_line_without_pl_gets_the_standard_pl_line() {
    let dir = scratch("gl");
    let a = write(
        &dir,
        "a.vcf",
        &(header(
            CONTIGS,
            "##FORMAT=<ID=GL,Number=G,Type=Float,Description=\"likelihoods\">\n",
            &[],
        ) + &record("c1", 3, "a", &[])),
    );
    let text = merged(&[&a], &dir.join("m.vcf"), &[]).expect("merges");
    assert!(
        text.contains(
            "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Normalized, Phred-scaled \
             likelihoods for genotypes as defined in the VCF specification\">\n"
        ),
        "{text}"
    );
}
