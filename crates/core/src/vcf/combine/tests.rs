use super::*;
use crate::vcf::merge_header::smart_merge;

const META: &str = "##FILTER=<ID=DUPE,Description=\"d\">\n\
                    ##FILTER=<ID=TRIALLELIC,Description=\"t\">\n\
                    ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
                    ##FORMAT=<ID=IGC,Number=1,Type=Float,Description=\"i\">\n\
                    ##FORMAT=<ID=X,Number=1,Type=Integer,Description=\"x\">\n\
                    ##FORMAT=<ID=GTA,Number=1,Type=String,Description=\"a\">\n\
                    ##FORMAT=<ID=FT,Number=1,Type=String,Description=\"f\">\n\
                    ##INFO=<ID=AC,Number=A,Type=Integer,Description=\"c\">\n\
                    ##INFO=<ID=AF,Number=A,Type=Float,Description=\"f\">\n\
                    ##INFO=<ID=AN,Number=1,Type=Integer,Description=\"n\">\n\
                    ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
                    ##INFO=<ID=ALLELE_A,Number=1,Type=String,Description=\"a\">\n\
                    ##INFO=<ID=SOURCE,Number=1,Type=String,Description=\"s\">\n\
                    ##contig=<ID=1,length=1000>\n";

fn header(samples: &[&str]) -> Arc<VcfHeader> {
    let columns = if samples.is_empty() {
        String::new()
    } else {
        format!("\tFORMAT\t{}", samples.join("\t"))
    };
    let text = format!(
        "##fileformat=VCFv4.2\n{META}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO{columns}\n"
    );
    Arc::new(VcfHeader::read(&mut text.as_bytes()).expect("a header"))
}

/// The combiner of `inputs`, its output header holding each input's sorted
/// names in input order.
fn combiner(inputs: &[Arc<VcfHeader>]) -> Combiner {
    let refs: Vec<&VcfHeader> = inputs.iter().map(Arc::as_ref).collect();
    let mut samples = Vec::new();
    for input in inputs {
        let mut names = input.samples().to_vec();
        names.sort_by(|a, b| java_compare(a, b));
        samples.extend(names);
    }
    let output = smart_merge(&refs)
        .expect("merges")
        .into_header(samples)
        .expect("a header");
    Combiner::new(inputs, Arc::new(output), false)
}

fn merge(inputs: &[Arc<VcfHeader>], lines: &[&str]) -> Result<String, String> {
    let mut out = String::new();
    combiner(inputs).merge(lines, &mut out)?;
    Ok(out)
}

#[test]
fn genotypes_are_pooled_and_counted_anew() {
    let inputs = [header(&["B1"]), header(&["S2", "S1"])];
    let out = merge(
        &inputs,
        &[
            "1\t10\trs1\tA\tC\t.\tPASS\tALLELE_A=A;AC=9;AN=9\tGT:X:IGC:GTA\t0/1:5:0.5:./.",
            "1\t10\trs1\ta\tc\t30\tDUPE\tALLELE_A=A;AN=3\tGT:IGC\t1/1:0.25\t./.:0.75",
        ],
    )
    .expect("merges");
    assert_eq!(
        out,
        "1\t10\trs1\tA\tC\t30\tDUPE\tAC=3;AF=0.750;ALLELE_A=A;AN=4\tGT:GTA:IGC:X\t\
         0/1:./.:0.5:5\t./.:.:0.75\t1/1:.:0.25"
    );
}

#[test]
fn one_input_rewrites_format_in_sorted_order() {
    let inputs = [header(&["A1"])];
    let out = merge(&inputs, &["1\t5\t.\tG\tT,C\t.\t.\t.\tGT:X:IGC\t1/2:7:0.1"]).expect("merges");
    assert_eq!(
        out,
        "1\t5\t.\tG\tT,C\t.\t.\tAC=1,1;AF=0.500,0.500;AN=2\tGT:IGC:X\t1/2:0.1:7"
    );
    // No alternate: AC and AF are dropped, AN put.
    let out = merge(&inputs, &["1\t6\t.\tG\t.\t.\t.\tAC=1;AF=1\tGT\t0/0"]).expect("merges");
    assert_eq!(out, "1\t6\t.\tG\t.\t.\t.\tAN=2\tGT\t0/0");
}

#[test]
fn filtered_genotypes_count_nowhere() {
    let inputs = [header(&["A1", "A2"])];
    let out = merge(
        &inputs,
        &["1\t5\t.\tG\tT\t.\t.\t.\tGT:FT\t1/1:lowq\t0/1:PASS"],
    )
    .expect("merges");
    assert_eq!(
        out,
        "1\t5\t.\tG\tT\t.\t.\tAC=1;AF=0.500;AN=2\tGT:FT\t1/1:lowq\t0/1:PASS"
    );
}

#[test]
fn sites_only_inputs_keep_their_counts() {
    let inputs = [header(&[]), header(&[])];
    let out = merge(
        &inputs,
        &[
            "1\t5\t.\tG\tT\t.\t.\tAC=7;AF=0.3;AN=20",
            "1\t5\t.\tG\tT\t.\tPASS\tAC=1",
        ],
    )
    .expect("merges");
    assert_eq!(out, "1\t5\t.\tG\tT\t.\tPASS\tAC=7;AF=0.3;AN=20");
}

#[test]
fn quality_and_filters_follow_picard() {
    let inputs = [header(&[]), header(&[]), header(&[])];
    let line = |qual: &str, filter: &str| format!("1\t5\t.\tG\tT\t{qual}\t{filter}\t.");
    let cases = [
        (["-10", "-1", "20"], [".", ".", "."], "20\t."),
        (["15", "20", "."], ["PASS", ".", "."], "15\tPASS"),
        (
            [".", ".", "."],
            ["TRIALLELIC", "DUPE;TRIALLELIC", "PASS"],
            ".\tDUPE;TRIALLELIC",
        ),
    ];
    for (quals, filters, expected) in cases {
        let lines: Vec<String> = quals.iter().zip(filters).map(|(q, f)| line(q, f)).collect();
        let refs: Vec<&str> = lines.iter().map(String::as_str).collect();
        let out = merge(&inputs, &refs).expect("merges");
        assert_eq!(out, format!("1\t5\t.\tG\tT\t{expected}\t."), "{lines:?}");
    }
    let lines = [line(".", "NOPE"), line(".", ".")];
    let refs: Vec<&str> = lines.iter().map(String::as_str).collect();
    assert!(
        merge(&inputs[..2], &refs)
            .unwrap_err()
            .starts_with("Key NOPE found in VariantContext field FILTER at 1:5")
    );
}

#[test]
fn site_mismatches_fail_with_picard_sentences() {
    let inputs = [header(&[]), header(&[])];
    let first = "1\t5\trs1\tG\tT,C\t.\t.\t.";
    let cases = [
        (
            "1\t6\trs1\tG\tT,C\t.\t.\t.",
            "Mismatch in loci among input VCFs",
        ),
        (
            "1\t5\trs2\tG\tT,C\t.\t.\t.",
            "Mismatch in ID field among input VCFs",
        ),
        (
            "1\t5\trs1\tA\tT,C\t.\t.\t.",
            "Mismatch in REF allele among input VCFs",
        ),
        (
            "1\t5\trs1\tG\tT\t.\t.\t.",
            "Mismatch in ALT allele count among input VCFs",
        ),
        (
            "1\t5\trs1\tG\tT,A\t.\t.\t.",
            "Mismatch in ALT allele among input VCFs for 1.5",
        ),
    ];
    for (second, message) in cases {
        assert_eq!(merge(&inputs, &[first, second]), Err(message.to_owned()));
    }
    assert!(merge(&inputs, &[first, "1\t5\trs1\tg\tt,c\t.\t.\t."]).is_ok());
}

#[test]
fn info_values_are_checked_one_way() {
    let inputs = [header(&[]), header(&[])];
    let first = "1\t5\t.\tG\tT\t.\t.\tALLELE_A=G;SOURCE=a;AC=1";
    assert!(merge(&inputs, &[first, "1\t5\t.\tG\tT\t.\t.\tSOURCE=b;AF=0.1"]).is_ok());
    assert_eq!(
        merge(&inputs, &[first, "1\t5\t.\tG\tT\t.\t.\tALLELE_A=C"]),
        Err("Values for attribute 'ALLELE_A' disagrees among input VCFs".to_owned())
    );
    assert_eq!(
        merge(&inputs, &[first, "1\t5\t.\tG\tT\t.\t.\tALLELE_A=G;XX=1"]),
        Err("Attribute 'XX' not found in all VCFs".to_owned())
    );
}

#[test]
fn info_depth_above_zero_fails_as_picard_fails() {
    let inputs = [header(&[]), header(&[])];
    let with = |dp: &str| format!("1\t5\t.\tG\tT\t.\t.\t{dp}");
    for (a, b, result) in [
        ("DP=0", "DP=0", Ok(())),
        ("DP", "DP", Ok(())),
        (
            "DP=5",
            "DP=5",
            Err("java.lang.UnsupportedOperationException".to_owned()),
        ),
        (
            "DP=.",
            "DP=.",
            Err("java.lang.NumberFormatException: For input string: \".\"".to_owned()),
        ),
    ] {
        let (a, b) = (with(a), with(b));
        assert_eq!(merge(&inputs, &[&a, &b]).map(|_| ()), result, "{a} {b}");
    }
}
