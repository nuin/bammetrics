//! Tier D: the hand answers of the replicate fixtures, each predicted
//! before Picard 3.5.0 ran and equal to its files.

use std::path::PathBuf;

use super::walk::{Flow, Walk};
use super::*;
use crate::bam_raw::{Fields, TagValue, Tags};
use crate::metric::MetricsOutput;

const DATA: &str = "../../tests/data/replicates";

fn data(name: &str) -> String {
    format!("{DATA}/{name}")
}

/// The tool's files for `args`: the body of `OUTPUT` after the header
/// lines, and the body of `MATRIX_OUTPUT`.
fn run(args: &[&str]) -> Result<(String, String)> {
    let dir = tempfile_dir();
    let matrix = dir.join("m.txt");
    let mut argv: Vec<String> = args.iter().map(|a| (*a).to_owned()).collect();
    argv.push(format!("MO={}", matrix.display()));
    let inv = TOOL.parse(&argv)?;
    let output = (TOOL.run)(&inv)?;
    let main = body(output.main.as_ref().expect("OUTPUT"));
    let (_, matrix) = output.extra.first().expect("MATRIX_OUTPUT");
    Ok((main, body(matrix)))
}

fn tempfile_dir() -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "bm-irm-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map_or(0, |d| d.as_nanos())
    ));
    std::fs::create_dir_all(&dir).expect("temp dir");
    dir
}

fn body(output: &MetricsOutput) -> String {
    let mut out = Vec::new();
    output.write(Vec::new(), &mut out).expect("write");
    String::from_utf8(out).expect("utf8")
}

/// The row line of an `OUTPUT` body, cells split.
fn row(main: &str) -> Vec<String> {
    let lines: Vec<&str> = main.lines().collect();
    let at = lines
        .iter()
        .position(|l| l.starts_with("## METRICS CLASS"))
        .expect("class line");
    lines[at + 2].split('\t').map(str::to_owned).collect()
}

/// The `## HISTOGRAM` section of a body, from its header line on.
fn histogram(main: &str) -> String {
    main.find("## HISTOGRAM")
        .map_or_else(String::new, |at| main[at..].to_owned())
}

fn cells(text: &str) -> Vec<String> {
    text.split(' ').map(str::to_owned).collect()
}

fn sets(extra: &[&str]) -> (String, String) {
    let input = format!("I={}", data("sets.bam"));
    let vcf = format!("V={}", data("sets.vcf"));
    let mut args = vec![input.as_str(), vcf.as_str()];
    args.extend_from_slice(extra);
    run(&args).expect("run")
}

const SETS_ROW: &str = "2 1 23 9 2 6 4 2 2 1 1 0 0 1 0 13 8 1 1 1 1 1 1 1 4 \
                        0.4 0.5 0.6 0.5 0.8 0.585786 0.5 0.5 0.333333 0.73913";

#[test]
fn sets_row_known_answer() {
    let (main, matrix) = sets(&[]);
    assert_eq!(row(&main), cells(SETS_ROW));
    assert_eq!(
        histogram(&main),
        "## HISTOGRAM\tjava.lang.Byte\n\
         alleleBalance\talleleBalanceCount\tdiffAllelesCount\tsameAllelesCount\n\
         0\t0\t1\t2\n1\t0\t1\t0\n2\t0\t0\t1\n38\t1\t0\t0\n\n"
    );
    assert_eq!(
        matrix,
        "\n\n## HISTOGRAM\thtsjdk.samtools.util.ComparableTuple\n\
         ConfusionUMI\tCount\tEditDistance\n\
         [AAAA, AAAA]\t2\t0\n[CCCC, CCGG]\t1\t2\n\n"
    );
}

#[test]
fn triplets_known_answer() {
    let (main, _) = sets(&[]);
    let r = row(&main);
    // triSiteHeterogeneityRate and independentReplicationRateFromTriDups.
    assert_eq!(r[26], "0.5");
    assert_eq!(r[30], "0.585786");
}

#[test]
fn order_row_known_answer() {
    let input = format!("I={}", data("order.bam"));
    let vcf = format!("V={}", data("order.vcf"));
    let (main, matrix) = run(&[&input, &vcf]).expect("run");
    assert_eq!(
        row(&main),
        cells("3 0 10 5 0 5 0 3 0 0 0 0 0 0 0 3 3 0 3 0 0 0 0 0 3 1 ? 0 ? 2 ? 1 ? 0 1")
    );
    assert_eq!(
        histogram(&main),
        "## HISTOGRAM\tjava.lang.Byte\n\
         alleleBalance\talleleBalanceCount\tdiffAllelesCount\n\
         0\t0\t3\n50\t2\t0\n\n"
    );
    assert_eq!(matrix, "\n\n\n");
}

#[test]
fn nbase_row() {
    let input = format!("I={}", data("nbase.bam"));
    let vcf = format!("V={}", data("sets.vcf"));
    let (main, _) = run(&[&input, &vcf]).expect("run");
    assert_eq!(row(&main)[..8], cells("1 2 2 1 0 1 0 1")[..]);
    assert!(histogram(&main).starts_with(
        "## HISTOGRAM\tjava.lang.Byte\neditDistance\tdiffAllelesCount\tsameAllelesCount\n"
    ));
}

#[test]
fn third_last_counts_twice() {
    let input = format!("I={}", data("third_last.bam"));
    let vcf = format!("V={}", data("sets.vcf"));
    let (main, _) = run(&[&input, &vcf]).expect("run");
    let r = row(&main);
    assert_eq!((r[0].as_str(), r[1].as_str()), ("1", "2"));
}

#[test]
fn ab_vcf_counts_twice() {
    let input = format!("I={}", data("sets.bam"));
    let vcf = format!("V={}", data("ab.vcf"));
    let (main, _) = run(&[&input, &vcf]).expect("run");
    assert_eq!(row(&main)[1], "2");
}

#[test]
fn nod_vcf_last_locus_unchecked() {
    let input = format!("I={}", data("sets.bam"));
    let vcf = format!("V={}", data("nod.vcf"));
    let (main, _) = run(&[&input, &vcf]).expect("run");
    let r = row(&main);
    assert_eq!((r[0].as_str(), r[2].as_str()), ("2", "25"));
}

#[test]
fn norx_matrix_key() {
    let input = format!("I={}", data("norx.bam"));
    let vcf = format!("V={}", data("sets.vcf"));
    let (_, matrix) = run(&[&input, &vcf]).expect("run");
    assert!(
        matrix.ends_with("ConfusionUMI\tCount\tEditDistance\n[, ]\t4\t0\n\n"),
        "{matrix}"
    );
}

#[test]
fn stop_after_counts_sets() {
    let (one, _) = sets(&["STOP_AFTER=1"]);
    assert_eq!(row(&one)[2], "4");
    let (three, _) = sets(&["STOP_AFTER=3"]);
    assert_eq!(row(&three)[2], "8");
}

#[test]
fn empty_vcf_row() {
    let input = format!("I={}", data("sets.bam"));
    let vcf = format!("V={}", data("empty.vcf"));
    let (main, _) = run(&[&input, &vcf]).expect("run");
    let r = row(&main);
    assert_eq!(r[..25].join(" "), format!("0 1 {}", ["0"; 23].join(" ")));
    assert!(r[25..].iter().all(|c| c == "?"), "{r:?}");
    assert!(main.ends_with(&format!("{}\n\n\n", r.join("\t"))));
}

#[test]
fn missing_gq_kept_at_minus_1() {
    let input = format!("I={}", data("sets.bam"));
    let vcf = format!("V={}", data("nogq.vcf"));
    let (main, _) = run(&[&input, &vcf, "GQ=-1"]).expect("run");
    assert_eq!(row(&main), cells(SETS_ROW));
    let (dropped, _) = run(&[&input, &vcf]).expect("run");
    assert_eq!(row(&dropped)[0], "0");
}

#[test]
fn sample_picks_the_column() {
    let input = format!("I={}", data("sets.bam"));
    let vcf = format!("V={}", data("two.vcf"));
    let (main, _) = run(&[&input, &vcf, "SAMPLE=T"]).expect("run");
    assert_eq!(row(&main), cells(SETS_ROW));
    let error = run(&[&input, &vcf]).unwrap_err().to_string();
    assert!(
        error.contains("When sample is null, VCF must have exactly 1 sample. found 2"),
        "{error}"
    );
    let error = run(&[&input, &vcf, "SAMPLE=Q"]).unwrap_err().to_string();
    assert!(error.contains("Cannot find sample Q in vcf."), "{error}");
}

#[test]
fn phased_1_0_swaps_columns() {
    let dir = tempfile_dir();
    let text = std::fs::read_to_string(data("sets.vcf")).expect("vcf");
    let swapped: String = text
        .lines()
        .map(|line| {
            if line.starts_with('#') {
                line.to_owned()
            } else {
                line.replace("\t0/1:", "\t1|0:")
            }
        })
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";
    let path = dir.join("swapped.vcf");
    std::fs::write(&path, swapped).expect("write");
    let input = format!("I={}", data("sets.bam"));
    let vcf = format!("V={}", path.display());
    let (main, _) = run(&[&input, &vcf]).expect("run");
    let base = cells(SETS_ROW);
    let r = row(&main);
    // nReferenceReads and nAlternateReads trade places, as do the
    // reference and alternate sets of two and three.
    assert_eq!((&r[15], &r[16]), (&base[16], &base[15]));
    assert_eq!((&r[8], &r[9]), (&base[9], &base[8]));
    assert_eq!((&r[12], &r[13]), (&base[13], &base[12]));
}

#[test]
fn edit_distance_wraps_signed() {
    let mut walk_report = Report {
        row: Row {
            counts: [0; 25],
            rates: [0.0; 10],
        },
        allele_balance: crate::histogram::Histogram::new(),
        diff: crate::histogram::Histogram::new(),
        same: crate::histogram::Histogram::new(),
        matrix: walk::Matrix::new(),
    };
    // 130 differing characters wrap to the Java byte -126, which sorts
    // before 0.
    let a = "A".repeat(130);
    let b = "C".repeat(130);
    let first = two_records(&a, &b, "IIII", "IIII");
    let mut walk = Walk::new(vec![site()], &options(&[]));
    walk.set(&[&first[0], &first[1]]).expect("set");
    let same = two_records("AAAA", "AAAA", "IIII", "IIII");
    walk.set(&[&same[0], &same[1]]).expect("set");
    let report = walk.finish();
    assert_eq!(report.same.keys().collect::<Vec<_>>(), [-126, 0]);
    walk_report.same = report.same.clone();
    let text = body(&walk_report.output());
    assert!(
        text.contains("editDistance\tsameAllelesCount\n-126\t1\n0\t1\n"),
        "{text}"
    );
    let matrix = body(&report.matrix_output());
    assert!(matrix.contains("\t-126\n"), "{matrix}");
}

#[test]
fn qx_short_circuit_no_strip() {
    // A low first QX: the second record's QX is never read, so an
    // integer QX there raises nothing.
    let mut records = two_records("AAAA", "AAAA", "####", "IIII");
    let mut tags = records[1].tags().expect("tags");
    tags.set(*b"QX", TagValue::Int(5));
    records[1].set_tags(&tags).expect("tags");
    let mut walk = Walk::new(vec![site()], &options(&[]));
    assert_eq!(
        walk.set(&[&records[0], &records[1]]).expect("set"),
        Flow::Continue
    );
    let report = walk.finish();
    assert_eq!(report.row.counts[23], 1, "nBadBarcodes");
    // A good first QX reads the second, whose integer value fails.
    let mut records = two_records("AAAA", "AAAA", "IIII", "IIII");
    let mut tags = records[1].tags().expect("tags");
    tags.set(*b"QX", TagValue::Int(5));
    records[1].set_tags(&tags).expect("tags");
    let mut walk = Walk::new(vec![site()], &options(&[]));
    let error = walk
        .set(&[&records[0], &records[1]])
        .unwrap_err()
        .to_string();
    assert_eq!(
        error,
        "Value for tag QX is not a String: class java.lang.Integer"
    );
    // A space is not removed: it is an invalid fastq character.
    let records = two_records("AAAA", "AAAA", "II II", "IIII");
    let mut walk = Walk::new(vec![site()], &options(&[]));
    let error = walk
        .set(&[&records[0], &records[1]])
        .unwrap_err()
        .to_string();
    assert_eq!(error, "Invalid fastq character:  ");
}

#[test]
fn null_options_fail_where_picard_does() {
    let error = |extra: &str| -> String {
        let input = format!("I={}", data("sets.bam"));
        let vcf = format!("V={}", data("sets.vcf"));
        run(&[&input, &vcf, extra]).unwrap_err().to_string()
    };
    for option in [
        "MINIMUM_GQ",
        "MINIMUM_MQ",
        "MINIMUM_BQ",
        "STOP_AFTER",
        "BARCODE_TAG",
        "BARCODE_BQ",
        "MINIMUM_BARCODE_BQ",
    ] {
        assert_eq!(
            error(&format!("{option}=null")),
            format!("{option}=null: Picard fails here with a NullPointerException"),
        );
    }
    let empty = format!("V={}", data("empty.vcf"));
    let input = format!("I={}", data("sets.bam"));
    assert!(run(&[&input, &empty, "MINIMUM_MQ=null"]).is_err());
    let norx = format!("I={}", data("norx.bam"));
    let vcf = format!("V={}", data("sets.vcf"));
    assert!(run(&[&norx, &vcf, "MINIMUM_BARCODE_BQ=null"]).is_ok());
    assert_eq!(
        error("PROGRESS_STEP_INTERVAL=0"),
        "PROGRESS_STEP_INTERVAL=0: Picard divides by it at the first duplicate set"
    );
}

#[test]
fn picard_failures_keep_their_words() {
    let fail = |bam: &str, vcf: &str| -> String {
        let input = format!("I={}", data(bam));
        let vcf = format!("V={}", data(vcf));
        run(&[&input, &vcf]).unwrap_err().to_string()
    };
    assert_eq!(
        fail("sets_noindex.bam", "sets.vcf"),
        "INPUT file must have an index."
    );
    assert!(fail("dictlen.bam", "sets.vcf").contains("does not match sequence dictionary for ("),);
    assert_eq!(
        fail("rxlen.bam", "sets.vcf"),
        "lengths of strings must equal, found 'AAAA' and 'AAAAA'."
    );
    assert!(fail("sets.bam", "nocontig.vcf").contains("names a contig with no ##contig line"),);
    assert!(
        fail("noqual.bam", "sets.vcf").contains("has no base qualities (QUAL *) at a het site")
    );
    assert!(fail("qxint.bam", "sets.vcf").contains("Value for tag QX is not a String"));
    assert!(fail("nomc.bam", "sets.vcf").contains("MC"));
}

#[test]
fn overlap_keeps_query_records() {
    let mut state: u64 = 0x2545_f491_4f6c_dd1d;
    let mut next = |bound: u64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state % bound
    };
    for _ in 0..10_000 {
        let mut sites = Vec::new();
        for _ in 0..next(6) {
            let pos = 1 + next(300) as i32;
            sites.push(Site {
                contig: next(2) as usize,
                pos,
                end: pos,
                alleles: *b"AC",
            });
        }
        let overlap = Overlap::new(&sites);
        let contig = next(3) as usize;
        let start = 1 + next(300) as i32;
        let end = start - 1 + next(80) as i32;
        let brute = sites
            .iter()
            .any(|s| s.contig == contig && s.pos <= end && start <= s.end);
        assert_eq!(
            overlap.keeps(contig, start, end),
            brute,
            "{sites:?} {contig} {start} {end}"
        );
    }
}

/// A site at 100 whose genotype is `A/C`.
fn site() -> Site {
    Site {
        contig: 0,
        pos: 100,
        end: 100,
        alleles: *b"AC",
    }
}

fn options(extra: &[&str]) -> Options {
    let mut argv = vec!["I=x.bam".to_owned(), "V=x.vcf".to_owned()];
    argv.extend(extra.iter().map(|a| (*a).to_owned()));
    Options::from_invocation(&TOOL.parse(&argv).expect("parse")).expect("options")
}

/// Two first-of-pair reads at 91 with `A` at the site, `RX` and `QX`.
fn two_records(rx0: &str, rx1: &str, qx0: &str, qx1: &str) -> [RawRecord; 2] {
    let make = |name: &str, rx: &str, qx: &str| {
        let tags = Tags::from_unsorted(vec![
            (*b"RX", TagValue::String(rx.as_bytes().to_vec())),
            (*b"QX", TagValue::String(qx.as_bytes().to_vec())),
        ]);
        let bases = vec![b'A'; 20];
        let qualities = vec![30u8; 20];
        RawRecord::from_fields(&Fields {
            name: name.as_bytes(),
            flags: 0x1 | 0x2 | 0x40,
            reference_id: 0,
            alignment_start: 91,
            mapping_quality: 60,
            cigar: &[(20, 0)],
            mate_reference_id: 0,
            mate_alignment_start: 200,
            template_length: 130,
            bases: &bases,
            qualities: Some(&qualities),
            tags: &tags,
        })
        .expect("record")
    };
    [make("r0", rx0, qx0), make("r1", rx1, qx1)]
}
