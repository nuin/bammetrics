use super::*;

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/liftover")
}

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-liftover-vcf-{name}-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("makes the directory");
    dir
}

/// The target base at `contig:position` (1-based) of
/// tests/data/liftover/tgt.fa, upper case.
fn target_base(contig: &str, position: i32) -> char {
    let mut target = Target::open(&data().join("tgt.fa")).expect("opens");
    let bases = target.bases(contig).expect("reads");
    char::from(bases[(position - 1) as usize].to_ascii_uppercase())
}

fn held_names(target: &Target) -> Vec<&str> {
    match &target.bases {
        Bases::Indexed { held, .. } => held.iter().map(|(name, _)| name.as_str()).collect(),
        Bases::Whole(_) => Vec::new(),
    }
}

#[test]
fn the_two_most_recent_contigs_stay_held() {
    let mut target = Target::open(&data().join("tgt.fa")).expect("opens");
    for contig in ["t1", "t2", "t1", "t3"] {
        target.bases(contig).expect("reads");
    }
    assert_eq!(held_names(&target), ["t1", "t3"]);
    target.bases("t1").expect("reads");
    assert_eq!(held_names(&target), ["t3", "t1"]);
    assert_eq!(target.bases("t3").expect("reads").len(), 800);
    assert_eq!(held_names(&target), ["t1", "t3"]);
}

fn header(samples: &str) -> String {
    format!(
        "##fileformat=VCFv4.2\n##contig=<ID=s1,length=6000>\n##contig=<ID=s2,length=4000>\n\
         ##contig=<ID=s3,length=600>\n##reference=file:///src.fa\n\
         ##INFO=<ID=AF,Number=A,Type=Float,Description=\"f\">\n\
         ##INFO=<ID=MAX_AF,Number=A,Type=Float,Description=\"m\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO{samples}\n"
    )
}

fn options(dir: &Path, input: &Path, extra: &[&str]) -> Options {
    let mut args = vec![
        format!("I={}", input.display()),
        format!("O={}", dir.join("out.vcf").display()),
        format!("REJECT={}", dir.join("reject.vcf").display()),
        format!("C={}", data().join("chain.txt").display()),
        format!("R={}", data().join("tgt.fa").display()),
    ];
    args.extend(extra.iter().map(|a| (*a).to_owned()));
    let mut inv = TOOL.parse(&args).expect("parses");
    inv.quiet = true;
    Options::from_invocation(&inv).expect("options")
}

fn records(path: &Path) -> Vec<String> {
    std::fs::read_to_string(path)
        .expect("reads")
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(str::to_owned)
        .collect()
}

fn complement(b: char) -> char {
    match b {
        'A' => 'T',
        'C' => 'G',
        'G' => 'C',
        _ => 'A',
    }
}

fn other(b: char) -> char {
    if b == 'A' { 'C' } else { 'A' }
}

#[test]
fn percent_prints_as_decimal_format_prints_it() {
    assert_eq!(percent(25.0 / 60.0), "41.6667%");
    assert_eq!(percent(0.0), "0.0000%");
    assert_eq!(percent(0.5), "50.0000%");
    assert_eq!(percent(f64::NAN), "NaN");
    assert_eq!(percent(31.0 / 51.0), "60.7843%");
}

/// The probe of an empty VCF: `NaN`, no contig line, the no-lift line.
#[test]
fn an_empty_summary_has_picards_lines() {
    let lines: Vec<String> = Summary::default()
        .lines(false)
        .into_iter()
        .map(|(_, text)| text)
        .collect();
    assert_eq!(
        lines[3],
        "NaN of variants were not successfully lifted over and written to the output."
    );
    assert_eq!(lines[5], "lifted variants by target contig:");
    assert_eq!(lines[6], "no successfully lifted variants");
    assert!(lines[7].starts_with(
        "0 variants with a swapped REF/ALT were identified, but were not recovered.  See"
    ));
}

/// `File.toURI().toString()`: `file:` and one slash (probe on Picard 3.5.0).
#[test]
fn reference_uri_has_one_slash() {
    assert_eq!(
        reference_uri(Path::new("/a/b c.fa")).expect("uri"),
        "file:/a/b%20c.fa"
    );
}

#[test]
fn tags_add_to_their_default() {
    let dir = scratch("tags");
    let input = dir.join("in.vcf");
    std::fs::write(&input, header("")).expect("writes");
    let o = options(&dir, &input, &[]);
    assert_eq!(o.reverse, vec!["AF".to_owned()]);
    assert_eq!(o.drop, vec!["MAX_AF".to_owned()]);
    let o = options(&dir, &input, &["TAGS_TO_REVERSE=AF2", "TAGS_TO_DROP=null"]);
    assert_eq!(o.reverse, vec!["AF".to_owned(), "AF2".to_owned()]);
    assert!(o.drop.is_empty());
}

/// A positive-strand SNP keeps its genotype text; a negative-strand one is
/// reverse-complemented and its genotypes written anew (GQ 120 prints 99,
/// FORMAT keys in sorted order); a record in a chain gap is rejected
/// NoTarget; a swapped SNP is rejected, then lifted under
/// RECOVER_SWAPPED_REF_ALT with GT, AD and AF reversed and MAX_AF dropped.
#[test]
fn records_lift_as_picard_lifts_them() {
    let dir = scratch("lift");
    let input = dir.join("in.vcf");
    let plus = target_base("t1", 50);
    // s1:3101 lifts to t2:2900 on the minus strand.
    let minus = target_base("t2", 2900);
    let swap = target_base("t1", 500);
    let text = format!(
        "{}s1\t50\tp\t{plus}\t{}\t50\t.\tAF=0.5\tGT:GQ:AD\t0/1:120:3,4\n\
         s1\t500\tsw\t{}\t{swap}\t50\tPASS\tAF=0.3;MAX_AF=0.4\tGT:GQ:AD\t0/1:120:3,4\n\
         s1\t3101\tm\t{}\t{}\t50\t.\t.\tGT:GQ:AD\t0/1:120:3,4\n\
         s1\t4450\tgap\tA\tC\t50\t.\t.\tGT:GQ:AD\t0/1:120:3,4\n",
        header("\tFORMAT\tS1"),
        other(plus),
        other(swap),
        complement(minus),
        complement(other(minus)),
    );
    std::fs::write(&input, text).expect("writes");
    let summary = liftover(&options(&dir, &input, &[])).expect("lifts");
    assert_eq!(
        (
            summary.total,
            summary.failed_liftover,
            summary.failed_allele_check,
            summary.swaps
        ),
        (4, 1, 1, 1)
    );
    assert_eq!(
        records(&dir.join("out.vcf")),
        vec![
            format!(
                "t1\t50\tp\t{plus}\t{}\t50\tPASS\tAF=0.5\tGT:GQ:AD\t0/1:120:3,4",
                other(plus)
            ),
            format!(
                "t2\t2900\tm\t{minus}\t{}\t50\tPASS\tReverseComplementedAlleles\tGT:AD:GQ\t\
                 0/1:3,4:99",
                other(minus)
            ),
        ]
    );
    let rejected = records(&dir.join("reject.vcf"));
    assert_eq!(rejected.len(), 2);
    assert!(
        rejected[0].contains("\tMismatchedRefAllele\tAF=0.3;AttemptedAlleles="),
        "{}",
        rejected[0]
    );
    assert!(
        rejected[1].starts_with("s1\t4450\tgap\tA\tC\t50\tNoTarget\t.\t"),
        "{}",
        rejected[1]
    );
    assert!(dir.join("out.vcf.idx").exists());

    let summary =
        liftover(&options(&dir, &input, &["RECOVER_SWAPPED_REF_ALT=true"])).expect("lifts");
    assert_eq!((summary.failed_allele_check, summary.swaps), (0, 1));
    assert_eq!(
        records(&dir.join("out.vcf"))[1],
        format!(
            "t1\t500\tsw\t{swap}\t{}\t50\tPASS\tAF=0.700;SwappedAlleles\tGT:AD:GQ\t1/0:4,3:99",
            other(swap)
        )
    );
}

/// The run fails on a lift onto a contig the dictionary lacks and leaves no
/// file (Picard leaves two empty ones); WARN_ON_MISSING_CONTIG rejects the
/// record and goes on.
#[test]
fn a_missing_target_contig_fails_and_leaves_nothing() {
    let dir = scratch("missing");
    let input = dir.join("in.vcf");
    std::fs::write(
        &input,
        format!("{}s3\t400\tx\tA\tC\t50\t.\t.\n", header("")),
    )
    .expect("writes");
    let mut opts = options(&dir, &input, &[]);
    opts.chain = data().join("chain_missing.txt");
    let error = liftover(&opts).expect_err("fails");
    assert_eq!(
        error.to_string(),
        "Encountered a contig, t9 that is not part of the target reference."
    );
    assert!(!dir.join("out.vcf").exists() && !dir.join("reject.vcf").exists());
    opts.warn_on_missing_contig = true;
    let summary = liftover(&opts).expect("lifts");
    assert_eq!(summary.failed_liftover, 1);
    assert_eq!(records(&dir.join("reject.vcf")).len(), 1);
}

#[test]
fn index_with_disable_sort_fails_before_any_file() {
    let dir = scratch("index");
    let input = dir.join("in.vcf");
    std::fs::write(&input, header("")).expect("writes");
    let error = liftover(&options(
        &dir,
        &input,
        &["CREATE_INDEX=true", "DISABLE_SORT=true"],
    ))
    .expect_err("fails");
    assert_eq!(
        error.to_string(),
        "CREATE_INDEX=true and DISABLE_SORT=true are mutually exclusive."
    );
    assert!(!dir.join("out.vcf").exists());
}

#[test]
fn output_and_reject_must_differ_and_be_no_input() {
    let dir = scratch("same");
    let input = dir.join("in.vcf");
    std::fs::write(&input, header("")).expect("writes");
    let mut opts = options(&dir, &input, &[]);
    opts.reject = opts.output.clone();
    assert!(matches!(liftover(&opts), Err(Error::Usage(_))));
    let mut opts = options(&dir, &input, &[]);
    opts.output = input.clone();
    assert!(matches!(liftover(&opts), Err(Error::Usage(_))));
    assert_eq!(std::fs::read_to_string(&input).expect("reads"), header(""));
}
