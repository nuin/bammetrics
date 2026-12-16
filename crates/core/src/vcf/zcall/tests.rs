use super::*;
use crate::pedigree::ZCallPed;

fn header(extra: &str) -> VcfHeader {
    let text = format!(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=c1,length=1000>\n\
         ##INFO=<ID=AC,Number=A,Type=Integer,Description=\"ac\">\n\
         ##INFO=<ID=AF,Number=A,Type=Float,Description=\"af\">\n\
         ##INFO=<ID=AN,Number=1,Type=Integer,Description=\"an\">\n\
         ##INFO=<ID=ALLELE_A,Number=1,Type=String,Description=\"a\">\n\
         ##INFO=<ID=ALLELE_B,Number=1,Type=String,Description=\"b\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         ##FORMAT=<ID=IGC,Number=1,Type=Float,Description=\"i\">\n\
         {extra}\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
    );
    VcfHeader::read(&mut text.as_bytes()).expect("a header")
}

fn output() -> VcfHeader {
    let mut h = header("");
    for (id, desc) in [
        ("zthresh_X", "zCall X threshold"),
        ("zthresh_Y", "zCall Y threshold"),
    ] {
        h.add_if_absent(crate::vcf::StructuredLine::Info {
            id: id.to_owned(),
            number: crate::vcf::Count::Fixed(1),
            ty: "Float".to_owned(),
            description: desc.to_owned(),
        });
    }
    for (id, desc) in [
        ("GTA", "Illumina Autocall Genotype"),
        ("GTZ", "zCall Genotype"),
    ] {
        h.add_if_absent(crate::vcf::StructuredLine::Format {
            id: id.to_owned(),
            number: crate::vcf::Count::Fixed(1),
            ty: "String".to_owned(),
            description: desc.to_owned(),
        });
    }
    h
}

fn ped(alleles: &str) -> ZCallPed {
    static NEXT: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let n = NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!("zcall-edit-{}-{n}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("dir");
    let ped = dir.join("a.ped");
    let map = dir.join("a.map");
    let fields: Vec<&str> = alleles.split(' ').collect();
    std::fs::write(&ped, format!("f i 0 0 0 0 {}\n", alleles)).expect("ped");
    let lines: String = (0..fields.len() / 2)
        .map(|i| format!("1 rs{} 0 {}\n", i + 1, i + 1))
        .collect();
    std::fs::write(&map, lines).expect("map");
    ZCallPed::read(&ped, &map).expect("reads")
}

fn run(line: &str, alleles: &str, thresholds: &[(&str, &str, &str)]) -> Result<String, String> {
    let thresholds: HashMap<String, (String, String)> = thresholds
        .iter()
        .map(|(k, x, y)| ((*k).to_owned(), ((*x).to_owned(), (*y).to_owned())))
        .collect();
    let ped = ped(alleles);
    let edit = ZCallEdit::new(&header(""), &output());
    let mut out = String::new();
    edit.edit(
        line,
        &Sides {
            ped: &ped,
            thresholds: &thresholds,
        },
        &mut out,
    )?;
    Ok(out)
}

#[test]
fn alleles_are_created_as_htsjdk_creates_them() {
    assert_eq!(create_allele("a", false).expect("a").bases, "A");
    assert!(!create_allele(".", false).expect("no-call").is_called());
    assert_eq!(create_allele("*", false).expect("span").bases, "*");
    for (text, reference, message) in [
        (
            "*",
            true,
            "Cannot tag a spanning deletions allele as the reference allele",
        ),
        ("Q", false, "Illegal base [Q] seen in the allele"),
        ("CXG", false, "Unexpected base in allele bases 'CXG'"),
        ("null", false, "Unexpected base in allele bases 'NULL'"),
        (
            "<DEL>",
            true,
            "Cannot tag a symbolic allele as the reference allele",
        ),
        ("", false, "Null alleles are not supported"),
    ] {
        let err = create_allele(text, reference).expect_err(text);
        assert!(err.ends_with(message), "{err}");
    }
    assert!(format_allele("C*").expect("ref").reference);
    assert!(format_allele("**").is_err());
}

#[test]
fn a_record_gets_the_zcall_genotype() {
    let line = "c1\t10\trs1\tC\tA\t.\t.\tALLELE_A=C*;ALLELE_B=A\tGT:IGC:GQ\t0|1:0.9:30";
    let out = run(line, "A B", &[("rs1", "0.5", "0.25")]).expect("edits");
    assert_eq!(
        out,
        "c1\t10\trs1\tC\tA\t.\t.\tAC=1;AF=0.500;ALLELE_A=C*;ALLELE_B=A;AN=2;zthresh_X=0.5;zthresh_Y=0.25\tGT:GTA:GTZ:IGC\t0/1:0/1:0/1:0.9"
    );
}

#[test]
fn failures_carry_the_exception_and_its_message() {
    let line = "c1\t10\trs1\tC\tA\t.\t.\tALLELE_A=C;ALLELE_B=A\tGT:IGC\t0/1:0.9";
    let err = run(line, "A B", &[]).expect_err("fails");
    assert_eq!(
        err,
        "java.lang.IllegalStateException: Allele in genotype C not in the variant context [C*, A]"
    );
    let line = "c1\t10\trs1\tC\tA\t.\t.\tALLELE_A=C*;ALLELE_B=A\tGT\t0/1";
    let err = run(line, "A B", &[]).expect_err("fails");
    assert_eq!(err, "java.lang.UnsupportedOperationException");
    let line = "c1\t10\trs1\tC\tA\t.\t.\tALLELE_A=C*;ALLELE_B=A\tGT:IGC\t1:0.9";
    let err = run(line, "A B", &[]).expect_err("fails");
    assert_eq!(
        err,
        "java.lang.IndexOutOfBoundsException: Index 1 out of bounds for length 1"
    );
    let line = "c1\t10\trs1\tC\tA\t.\t.\tALLELE_A=C*;ALLELE_B=A\tGT:IGC\t0/1:0.9";
    assert_eq!(
        run(line, "a B", &[]).expect_err("fails"),
        "picard.PicardException: Illegal allele: a"
    );
}

#[test]
fn counts_and_frequencies_follow_the_zcall_alleles() {
    let line = "c1\t10\trs1\tC\tA,G\t.\t.\tALLELE_A=C*;ALLELE_B=G\tGT:IGC\t0/1:0.9";
    let out = run(line, "B B", &[]).expect("edits");
    assert!(out.contains("AC=0,2;AF=0.00,1.00;"), "{out}");
    let out = run(line, "0 0", &[]).expect("edits");
    assert!(
        out.contains("AC=0,0;AF=0.00,0.00;ALLELE_A=C*;ALLELE_B=G;AN=0"),
        "{out}"
    );
    assert!(out.ends_with("GT:GTA:GTZ:IGC\t./.:0/1:./.:0.9"), "{out}");
    let line = "c1\t10\trs1\tC\t.\t.\t.\tALLELE_A=C*;ALLELE_B=G;AC=5\tGT:IGC\t0/0:0.9";
    let out = run(line, "A A", &[]).expect("edits");
    assert!(out.contains("\tALLELE_A=C*;ALLELE_B=G;AN=2\t"), "{out}");
}
