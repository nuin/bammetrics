use super::*;

const HEADER: &str = "##fileformat=VCFv4.2\n\
##contig=<ID=c1,length=5000>\n\
##FILTER=<ID=LowQual,Description=\"l\">\n\
##INFO=<ID=FS,Number=1,Type=Float,Description=\"f\">\n\
##INFO=<ID=QD,Number=1,Type=Float,Description=\"q\">\n\
##INFO=<ID=FL,Number=0,Type=Flag,Description=\"flag\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n\
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">\n\
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"p\">\n\
##FORMAT=<ID=GL,Number=G,Type=Float,Description=\"l\">\n";

fn header(samples: &str) -> VcfHeader {
    let text = format!("{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO{samples}\n");
    let mut header = VcfHeader::read(&mut text.as_bytes()).expect("a header");
    for line in header_lines() {
        header.add_if_absent(line);
    }
    header
}

fn filter(samples: &str, t: Thresholds, line: &str) -> Result<String, String> {
    let h = header(samples);
    let mut out = String::new();
    RecordFilter::new(&h, t).edit(&h, line, None, &mut out)?;
    Ok(out)
}

fn strict() -> Thresholds {
    Thresholds {
        min_ab: 0.3,
        min_dp: 5,
        min_gq: 10,
        max_fs: 60.0,
        min_qd: 2.0,
    }
}

const AB: &str = "\tFORMAT\tA\tB";

#[test]
fn genotype_types_follow_htsjdk() {
    use GenotypeType::*;
    for (alleles, expected) in [
        (vec![], Unavailable),
        (vec![None, None], NoCall),
        (vec![None, Some(1)], Mixed),
        (vec![None, Some(0)], Mixed),
        (vec![Some(0)], HomRef),
        (vec![Some(1)], HomVar),
        (vec![Some(0), Some(0)], HomRef),
        (vec![Some(1), Some(1)], HomVar),
        (vec![Some(1), Some(0)], Het),
        (vec![Some(0), Some(0), Some(1)], Het),
    ] {
        assert_eq!(genotype_type(&alleles), expected, "{alleles:?}");
    }
}

/// Probed on Picard 3.5.0 (`p1.vcf`): two `0/1` samples with AD `2,18` and
/// `3,17` sum to 5/35, under 0.3.
#[test]
fn allele_balance_sums_each_allele_list() {
    let line = "c1\t10\t.\tA\tC\t50\tPASS\t.\tGT:AD:GQ:DP\t0/1:2,18:30:20\t0/1:3,17:30:20";
    assert_eq!(
        filter(AB, strict(), line).as_deref(),
        Ok("c1\t10\t.\tA\tC\t50\tAlleleBalance\t.\tGT:AD:DP:GQ\t0/1:2,18:20:30\t0/1:3,17:20:30")
    );
    // 0/1 and 1/0 are two groups: 2+... each balanced on its own.
    let line = "c1\t10\t.\tA\tC\t50\tPASS\t.\tGT:AD:GQ:DP\t0/1:9,11:30:20\t1/0:2,18:30:20";
    // 1/0 takes AD[1]=18 then AD[0]=2: 2/20 under 0.3.
    assert!(filter(AB, strict(), line).is_ok_and(|o| o.contains("\tAlleleBalance\t")));
    let line = "c1\t10\t.\tA\tC\t50\tPASS\t.\tGT:AD:GQ:DP\t0/1:9,11:30:20\t1/0:11,9:30:20";
    assert!(filter(AB, strict(), line).is_ok_and(|o| o.contains("\tPASS\t")));
    // 1/2 uses AD[1] and AD[2].
    let line = "c1\t10\t.\tA\tC,G\t50\tPASS\t.\tGT:AD:GQ:DP\t1/2:2,18,5:30:20\t0/0:9:30:20";
    assert!(filter(AB, strict(), line).is_ok_and(|o| o.contains("\tAlleleBalance\t")));
    // Hom genotypes and no AD count nowhere.
    let line = "c1\t10\t.\tA\tC\t50\tPASS\t.\tGT:AD:GQ:DP\t1/1:0,20:30:20\t0/1:.:30:20";
    assert!(filter(AB, strict(), line).is_ok_and(|o| o.contains("\tPASS\t")));
}

#[test]
fn allele_balance_sums_wrap_and_short_ad_fails() {
    let call = |ad: &'static [i32]| Call {
        alleles: &[Some(0), Some(1)],
        gq: None,
        dp: None,
        ad: Some(ad),
    };
    // Two genotypes of 2^31-1 and 1: the first sum wraps negative, so the
    // total is not over 0 and the group never filters.
    let wrapped = [call(&[i32::MAX, 1]), call(&[1, 1])];
    assert_eq!(allele_balance(&wrapped, 0.9), Ok(false));
    // A short AD fails at MIN_AB 0 too (probed `p4`).
    let short = [call(&[5])];
    assert_eq!(
        allele_balance(&short, 0.0),
        Err(
            "java.lang.ArrayIndexOutOfBoundsException: Index 1 out of bounds for length 1"
                .to_owned()
        )
    );
    let line = "c1\t10\t.\tA\tC\t50\tPASS\t.\tGT:AD\t0/1:5\t0/0:5";
    assert!(filter(AB, Thresholds::default(), line).is_err());
}

#[test]
fn strand_bias_and_qd_parse_as_java() {
    let site =
        |info: &str| format!("c1\t10\t.\tA\tC\t50\tPASS\t{info}\tGT:GQ:DP\t0/0:30:20\t0/0:30:20");
    let cases = [
        ("FS=70", "StrandBias"),
        ("FS=60", "PASS"),
        ("FS=Infinity", "StrandBias"),
        ("FS=-inf", "PASS"),
        ("FS=nan", "PASS"),
        ("FS=1e2", "StrandBias"),
        ("FS=0x1p7", "StrandBias"),
        ("QD=1.5", "LowQD"),
        ("QD=-1", "PASS"),
        ("QD=nan", "PASS"),
        ("QD=2", "PASS"),
        ("FS=70;QD=1", "LowQD;StrandBias"),
    ];
    for (info, expected) in cases {
        let out = filter(AB, strict(), &site(info)).expect(info);
        let column: Vec<&str> = out.split('\t').collect();
        assert_eq!(column[6], expected, "{info}");
    }
    for bad in ["FS=.", "FS=", "FS=1,2", "QD=abc", "FS", "QD=1,2"] {
        assert!(filter(AB, strict(), &site(bad)).is_err(), "{bad}");
    }
    // A flag `FS` the header does not declare: Boolean cast.
    let h = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    let mut header = VcfHeader::read(&mut h.as_bytes()).expect("a header");
    for line in header_lines() {
        header.add_if_absent(line);
    }
    let mut out = String::new();
    let result = RecordFilter::new(&header, Thresholds::default()).edit(
        &header,
        "c1\t10\t.\tA\tC\t50\tPASS\tFS",
        None,
        &mut out,
    );
    assert!(result.is_err_and(|e| e.contains("java.lang.Boolean")));
}

/// Probed: a missing GQ or DP is -1, so the defaults filter it; two
/// filters print sorted; the input FT and FILTER are replaced.
#[test]
fn genotype_filters_and_all_filtered() {
    let d = Thresholds::default();
    let line = "c1\t10\t.\tA\tC\t50\tLowQual\t.\tGT:GQ:DP:FT\t./.:0:.:q1;q2\t0/0:150:20:PASS";
    assert_eq!(
        filter(AB, d, line).as_deref(),
        Ok("c1\t10\t.\tA\tC\t50\tPASS\t.\tGT:DP:FT:GQ\t./.:.:LowDP:0\t0/0:20:PASS:99")
    );
    // Only variant sample filtered: AllGtsFiltered.
    let line = "c1\t10\t.\tA\tC\t50\t.\t.\tGT:GQ:DP\t0/1:3:3\t0/0:30:20";
    assert_eq!(
        filter(AB, strict(), line).as_deref(),
        Ok(
            "c1\t10\t.\tA\tC\t50\tAllGtsFiltered\t.\tGT:DP:FT:GQ\t0/1:3:LowDP;LowGQ:3\t0/0:20:PASS:30"
        )
    );
    // One filtered and one passing variant sample.
    let line = "c1\t10\t.\tA\tC\t50\t.\t.\tGT:GQ:DP\t0/1:3:20\t1/1:30:20";
    assert!(filter(AB, strict(), line).is_ok_and(|o| o.contains("\tPASS\t")));
    // Hom-ref only and no-call only never get it.
    for gts in ["0/0:3:3\t0/0:3:3", "./.:3:3\t./.:3:3"] {
        let line = format!("c1\t10\t.\tA\tC\t50\t.\t.\tGT:GQ:DP\t{gts}");
        assert!(
            filter(AB, strict(), &line).is_ok_and(|o| o.contains("\tPASS\t")),
            "{gts}"
        );
    }
    // A mixed ./1 is a variant sample.
    let line = "c1\t10\t.\tA\tC\t50\t.\t.\tGT:GQ:DP\t./1:3:3\t0/0:30:20";
    assert!(filter(AB, strict(), line).is_ok_and(|o| o.contains("\tAllGtsFiltered\t")));
    // GL becomes PL; haploid calls.
    let line = "c1\t10\t.\tA\tC\t50\t.\t.\tGT:GQ:DP:GL\t1:30:20:-1,0\t0:30:20:0,-1";
    assert_eq!(
        filter(AB, d, line).as_deref(),
        Ok("c1\t10\t.\tA\tC\t50\tPASS\t.\tGT:DP:GQ:PL\t1:20:30:10,0\t0:20:30:0,10")
    );
}

#[test]
fn sites_only_records_take_pass_and_keep_info() {
    let line = "c1\t10\t.\tA\tC\t50\tLowQual\tFL;FS=3.5";
    assert_eq!(
        filter("", Thresholds::default(), line).as_deref(),
        Ok("c1\t10\t.\tA\tC\t50\tPASS\tFL;FS=3.5")
    );
}

#[test]
fn header_lines_are_added_first_wins() {
    let text = format!(
        "{HEADER}##FILTER=<ID=AlleleBalance,Description=\"mine\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    );
    let mut h = VcfHeader::read(&mut text.as_bytes()).expect("a header");
    let added: Vec<bool> = header_lines()
        .into_iter()
        .map(|l| h.add_if_absent(l))
        .collect();
    assert_eq!(added, [true, true, false, true, true]);
    let text = h.text();
    assert!(text.contains("##FILTER=<ID=AlleleBalance,Description=\"mine\">\n"));
    assert!(
        text.contains("##FORMAT=<ID=FT,Number=.,Type=String,Description=\"Genotype filters.\">\n")
    );
}

/// A line read from a BCF: the filters read the stored float and the
/// uncapped `GQ` of the side record, not the printed line.
#[test]
fn a_bcf_side_record_is_read_for_qd_fs_and_gq() {
    let h = header("\tFORMAT\tS1");
    let line = "c1\t10\t.\tA\tC\t50\tPASS\tFS=60.00;QD=2.00\tGT:DP:GQ\t0/1:30:99";
    let side = SideRecord {
        info_floats: vec![
            ("FS".to_owned(), vec![60.004_f32]),
            ("QD".to_owned(), vec![1.999_999_9_f32]),
        ],
        gq_uncapped: vec![Some(150)],
        ..SideRecord::default()
    };
    let t = Thresholds {
        min_gq: 120,
        ..strict()
    };
    let mut text = String::new();
    RecordFilter::new(&h, t)
        .edit(&h, line, None, &mut text)
        .expect("text");
    assert!(text.contains("\tAllGtsFiltered\t"), "{text}");
    assert!(text.contains("LowGQ"), "{text}");
    let mut typed = String::new();
    RecordFilter::new(&h, t)
        .edit(&h, line, Some(&side), &mut typed)
        .expect("typed");
    assert!(typed.contains("\tLowQD;StrandBias\t"), "{typed}");
    assert!(!typed.contains("LowGQ"), "{typed}");
}
