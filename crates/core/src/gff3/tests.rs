use super::url::{url_decode, url_encode};
use super::*;

fn decode_all(lines: &[&str]) -> (Vec<Feature>, Vec<String>, Codec<'static>) {
    let warnings = std::rc::Rc::new(std::cell::RefCell::new(Vec::new()));
    let sink = warnings.clone();
    let mut codec = Codec::new(move |w: &str| sink.borrow_mut().push(w.to_owned()));
    let mut features = Vec::new();
    for line in lines {
        if let Some(f) = codec.decode_line(line).expect("decode") {
            features.push(f);
        }
    }
    let warned = warnings.borrow().clone();
    (features, warned, codec)
}

fn decode_error(lines: &[&str]) -> GffError {
    let mut codec = Codec::new(|_| {});
    for line in lines {
        if let Err(e) = codec.decode_line(line) {
            return e;
        }
    }
    panic!("{lines:?} decoded")
}

fn feature(attributes: &str) -> String {
    format!("c1\tsrc\tgene\t1\t10\t.\t+\t.\t{attributes}")
}

fn line_of(f: &Feature) -> String {
    let mut out = Vec::new();
    Gff3Writer::new(&mut out).unwrap().feature(f).unwrap();
    String::from_utf8(out).unwrap()
}

#[test]
fn url_decode_plus_and_escapes() {
    assert_eq!(url_decode("a+b%20c%2B%c3%A9").unwrap(), "a b c+é");
    assert_eq!(url_decode("plain").unwrap(), "plain");
    // Probe on Picard 3.5.0: each malformed run is one U+FFFD.
    assert_eq!(url_decode("b%C3").unwrap(), "b\u{FFFD}");
    assert_eq!(url_decode("b%C3x%A9").unwrap(), "b\u{FFFD}x\u{FFFD}");
    assert_eq!(url_decode("%E2%82").unwrap(), "\u{FFFD}");
    assert_eq!(url_decode("x%F0%9F%98%80y").unwrap(), "x\u{1F600}y");
    assert_eq!(url_decode("%00").unwrap(), "\0");
    assert_eq!(url_decode("é+😀").unwrap(), "é 😀");
}

#[test]
fn url_decode_bad_hex_fails() {
    let bad = |c: char, code: u32| {
        format!(
            "URLDecoder: Illegal hex characters in escape (%) pattern - not a hexadecimal digit: \"{c}\" = {code}"
        )
    };
    assert_eq!(url_decode("b%zz").unwrap_err(), bad('z', 122));
    assert_eq!(url_decode("%2z").unwrap_err(), bad('z', 122));
    assert_eq!(url_decode("%z2").unwrap_err(), bad('z', 122));
    assert_eq!(url_decode("%+1").unwrap_err(), bad('+', 43));
    assert_eq!(url_decode("%-1").unwrap_err(), bad('-', 45));
    assert_eq!(url_decode("%%41").unwrap_err(), bad('%', 37));
    assert_eq!(url_decode("%A9%zz").unwrap_err(), bad('z', 122));
}

#[test]
fn url_decode_trailing_percent_fails() {
    let incomplete = "URLDecoder: Incomplete trailing escape (%) pattern";
    for text in ["%", "a%", "%2", "b%", "%41%", "%41%4"] {
        assert_eq!(url_decode(text).unwrap_err(), incomplete, "{text:?}");
    }
}

#[test]
fn url_encode_keeps_space() {
    assert_eq!(url_encode("a b"), "a b");
    assert_eq!(url_encode("aZ09.-*_"), "aZ09.-*_");
    assert_eq!(url_encode("~/+;=,%"), "%7E%2F%2B%3B%3D%2C%25");
    assert_eq!(url_encode("é"), "%C3%A9");
    assert_eq!(url_encode("\u{FFFD}"), "%EF%BF%BD");
    assert_eq!(url_encode("\u{1F600}"), "%F0%9F%98%80");
    assert_eq!(url_encode(""), "");
}

#[test]
fn gff_feature_line_decodes() {
    let (features, warned, _) = decode_all(&[
        "##gff-version 3",
        "chr%41\tsrc~x\tm+RNA\t+7\t20\t1e1\t?\t2\t ID = a%2Cb ; Note = x , y%3B ;Parent=p1,p2",
    ]);
    assert!(warned.is_empty());
    let f = &features[0];
    assert_eq!(
        (f.contig.as_str(), f.source.as_str(), f.kind.as_str()),
        ("chrA", "src~x", "m RNA")
    );
    assert_eq!((f.start, f.end, f.score, f.phase), (7, 20, 10.0, 2));
    assert_eq!(f.strand, Strand::None);
    assert_eq!(f.id(), Some("a,b"));
    assert_eq!(f.attribute("Note"), ["x", "y;"]);
    assert_eq!(f.attribute("Parent"), ["p1", "p2"]);
    assert!(f.attribute("Missing").is_empty());
    assert_eq!(
        line_of(f),
        "##gff-version 3.1.25\nchrA\tsrc%7Ex\tm RNA\t7\t20\t10.0\t.\t2\tID=a%2Cb;Note=x,y%3B;Parent=p1,p2\n"
    );
}

#[test]
fn gff_strand_decodes_as_probed() {
    // Probe on Picard 3.5.0: `++`, an empty field and `?` all write `.`.
    for (text, strand) in [
        ("+", Strand::Positive),
        ("-", Strand::Negative),
        (".", Strand::None),
        ("?", Strand::None),
        ("++", Strand::None),
        ("", Strand::None),
    ] {
        let line = format!("c1\ts\tt\t2\t5\t.\t{text}\t.\tID=b");
        let (features, _, _) = decode_all(&[&line]);
        assert_eq!(features[0].strand, strand, "{text:?}");
    }
}

#[test]
fn gff_attribute_trailing_semicolon_fails() {
    for attributes in ["ID=a;", "k", "a=b=c", "ID=a;;Note=b"] {
        let error = decode_error(&[&feature(attributes)]);
        assert_eq!(
            error,
            GffError::Tribble(format!("Attribute string {attributes} is invalid")),
            "{attributes}"
        );
    }
    // `=x`, `k=` and `ID=` are fine: an empty key or value.
    let (features, _, _) = decode_all(&[&feature("=x;k=;ID=")]);
    assert_eq!(
        features[0].attributes,
        [
            ("".into(), vec!["x".into()]),
            ("k".into(), vec!["".into()]),
            ("ID".into(), vec!["".into()])
        ]
    );
    assert_eq!(features[0].id(), Some(""));
    for attributes in ["ID=a,b", "Name=a,b", "ID=a%2Cb,c"] {
        assert_eq!(
            decode_error(&[&feature(attributes)]),
            GffError::Tribble("Attribute has multiple values when only one expected".into())
        );
    }
}

#[test]
fn gff_repeated_key_keeps_first_place_last_value() {
    let (features, _, _) = decode_all(&[&feature("Z=1;A=2;Z=3"), &feature("ID=g1;ID=g2;Name=n")]);
    assert_eq!(
        features[0].attributes,
        [
            ("Z".into(), vec!["3".into()]),
            ("A".into(), vec!["2".into()])
        ]
    );
    assert!(line_of(&features[0]).ends_with("\tZ=3;A=2\n"));
    assert_eq!(features[1].id(), Some("g2"));
    assert!(line_of(&features[1]).ends_with("\tID=g2;Name=n\n"));
}

#[test]
fn gff_blank_line_column_count_error() {
    assert_eq!(
        decode_error(&["##gff-version 3", &feature("ID=a"), ""]),
        GffError::Tribble("Found an invalid number of columns in the given Gff3 file at line + 3 - Given: 1 Expected: 9 : ".into())
    );
    let ten = format!("{}\t", feature("ID=a"));
    assert_eq!(
        decode_error(&[&ten]),
        GffError::Tribble(format!(
            "Found an invalid number of columns in the given Gff3 file at line + 1 - Given: 10 Expected: 9 : {ten}"
        ))
    );
}

#[test]
fn gff_numbers_fail_with_the_line() {
    for (start, score, phase) in [
        ("x", ".", "."),
        ("1", ".f", "."),
        ("1", ".", "x"),
        ("1", ".", "2147483648"),
        (" 1", ".", "."),
    ] {
        let line = format!("c1\ts\tt\t{start}\t10\t{score}\t+\t{phase}\tID=a");
        assert_eq!(
            decode_error(&["##gff-version 3", &line]),
            GffError::Tribble(format!(
                "Cannot read integer value for start/end position from line 2.  Line is: {line}"
            ))
        );
    }
    // The contig is decoded before the start is parsed.
    assert_eq!(
        decode_error(&["c%zz\ts\tt\tx\t10\t.\t+\t.\t."]),
        GffError::Raw("URLDecoder: Illegal hex characters in escape (%) pattern - not a hexadecimal digit: \"z\" = 122".into())
    );
    let (features, _, _) = decode_all(&["c1\ts\tt\t1\t10\t .5f \t+\t.\t."]);
    assert_eq!(features[0].score, 0.5);
    assert!(features[0].attributes.is_empty());
}

#[test]
fn gff_sequence_region_twice_fails() {
    assert_eq!(
        decode_error(&[
            "##sequence-region c1 1 10",
            "##sequence-region  c%31 01 010"
        ]),
        GffError::Tribble("directive for sequence-region c1 included more than once.".into())
    );
    let (_, _, codec) = decode_all(&["##sequence-region c%7E 1 10", "##sequence-region\tc2 3 4"]);
    let regions: Vec<_> = codec
        .sequence_regions()
        .iter()
        .map(|r| (r.contig.as_str(), r.start, r.end))
        .collect();
    assert_eq!(regions, [("c~", 1, 10), ("c2", 3, 4)]);
    // A contig with a space matches the pattern and fails parseInt.
    assert_eq!(
        decode_error(&["##sequence-region my contig 1 10"]),
        GffError::Number("For input string: \"contig\"".into())
    );
    assert_eq!(
        decode_error(&["##sequence-region c1 1 99999999999"]),
        GffError::Number("For input string: \"99999999999\"".into())
    );
}

#[test]
fn gff_feature_outside_region_fails() {
    assert_eq!(
        decode_error(&["##sequence-region c1 1 10", "c1\ts\tt\t5\t20\t.\t+\t.\t."]),
        GffError::Tribble(
            "feature at c1:5-20 not contained in specified sequence region (c1:1-10".into()
        )
    );
    // A region declared after the feature does not apply to it.
    decode_all(&["c1\ts\tt\t5\t20\t.\t+\t.\t.", "##sequence-region c1 1 10"]);
    // A circular landmark makes a later feature outside the region legal.
    decode_all(&[
        "##sequence-region c1 1 10",
        "c1\ts\tregion\t1\t10\t.\t+\t.\tIs_circular=TRUE",
        "c1\ts\tt\t8\t20\t.\t+\t.\t.",
    ]);
    assert_eq!(
        decode_error(&[
            "##sequence-region c1 1 10",
            "c1\ts\tregion\t1\t10\t.\t+\t.\tIs_circular=true,false"
        ]),
        GffError::Tribble("Attribute has multiple values when only one expected".into())
    );
    assert_eq!(
        decode_error(&[
            "##sequence-region c1 1 10",
            "c1\ts\tregion\t1\t10\t.\t+\t.\tIs_circular=true",
            "c1\ts\tt\t11\t20\t.\t+\t.\t.",
        ]),
        GffError::Tribble(
            "feature at c1:11-20 not contained in specified sequence region (c1:1-10".into()
        )
    );
}

#[test]
fn gff_unknown_directive_warns() {
    let (features, warned, codec) = decode_all(&[
        "##gff-version 3",
        "##foo bar",
        "##",
        "##sequence-region c1 1 10 ",
        "##gff-version 2",
        "#",
        "#a comment",
        "###",
        &feature("ID=a"),
    ]);
    assert_eq!(features.len(), 1);
    assert_eq!(
        warned,
        [
            "ignoring directive ##foo bar",
            "ignoring directive ##",
            "ignoring directive ##sequence-region c1 1 10 ",
            "ignoring directive ##gff-version 2",
        ]
    );
    assert_eq!(codec.comments(), ["", "a comment"]);
    assert!(codec.sequence_regions().is_empty());
}

#[test]
fn gff_fasta_section_ends_parsing() {
    let (features, _, codec) = decode_all(&[
        &feature("ID=a"),
        "##FASTA",
        "#late",
        &feature("ID=b"),
        "garbage",
    ]);
    assert_eq!(features.len(), 1);
    assert!(codec.comments().is_empty());
    let (features, _, _) = decode_all(&[">seq", &feature("ID=b"), "ACGT"]);
    assert!(features.is_empty());
}

#[test]
fn gff_writer_score_double_to_string() {
    let base = Feature {
        contig: "c 1/é".into(),
        source: ".".into(),
        kind: "gene".into(),
        start: 3,
        end: 9,
        score: -1.0,
        strand: Strand::Negative,
        phase: -1,
        attributes: Vec::new(),
    };
    let line = |score: f64, phase: i32| {
        line_of(&Feature {
            score,
            phase,
            ..base.clone()
        })
    };
    assert_eq!(
        line(-1.0, -1),
        "##gff-version 3.1.25\nc 1%2F%C3%A9\t.\tgene\t3\t9\t.\t-\t.\t.\n"
    );
    assert!(line(10.0, 0).ends_with("\t10.0\t-\t0\t.\n"));
    assert!(line(1e-5, 2).ends_with("\t1.0E-5\t-\t2\t.\n"));
    assert!(line(1e11, 2).ends_with("\t1.0E11\t-\t2\t.\n"));
    assert!(line(-0.0, 2).ends_with("\t-0.0\t-\t2\t.\n"));
    assert!(line(-3.0, 2).ends_with("\t.\t-\t2\t.\n"));
    assert!(line(f64::NAN, 2).ends_with("\tNaN\t-\t2\t.\n"));
    assert!(line(f64::INFINITY, 2).ends_with("\tInfinity\t-\t2\t.\n"));
    let mut out = Vec::new();
    let mut writer = Gff3Writer::new(&mut out).unwrap();
    writer.comment("café ").unwrap();
    writer
        .sequence_region(&SequenceRegion {
            contig: "c/1".into(),
            start: 1,
            end: 10,
        })
        .unwrap();
    writer.flush_directive().unwrap();
    let keyed = Feature {
        attributes: vec![("k=y".into(), vec!["a b".into(), "".into()])],
        ..base.clone()
    };
    writer.feature(&keyed).unwrap();
    assert_eq!(
        String::from_utf8(out).unwrap(),
        "##gff-version 3.1.25\n#café \n##sequence-region c%2F1 1 10\n###\nc 1%2F%C3%A9\t.\tgene\t3\t9\t.\t-\t.\tk=y=a b,\n"
    );
}

#[test]
fn round_trip_key_with_equals_fails() {
    let (features, _, _) = decode_all(&[
        &feature("a%3Db=1"),
        &feature("a%25=1"),
        &feature("k%2Cb=1"),
        &feature("ID=%20a"),
        &feature("ID=x;Note=%C3%A9"),
    ]);
    assert_eq!(
        round_trip(&features[0]).unwrap_err(),
        GffError::Tribble("Attribute string a=b=1 is invalid".into())
    );
    assert_eq!(
        round_trip(&features[1]).unwrap_err(),
        GffError::Raw("URLDecoder: Incomplete trailing escape (%) pattern".into())
    );
    // A key holding `,` comes back whole: keys are not split.
    assert_eq!(round_trip(&features[2]).unwrap().attributes[0].0, "k,b");
    // A value with a space at its edge is written raw and trimmed back.
    assert_eq!(features[3].id(), Some(" a"));
    assert_eq!(round_trip(&features[3]).unwrap().id(), Some("a"));
    let back = round_trip(&features[4]).unwrap();
    assert_eq!(back.attributes, features[4].attributes);
}

#[test]
fn can_decode_reads_the_first_lines() {
    let dir = std::env::temp_dir().join(format!("bammetrics-gff3-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let check = |name: &str, text: &str| {
        let path = dir.join(name);
        std::fs::write(&path, text).unwrap();
        can_decode(&path)
    };
    let good = "##gff-version 3\n# c\n##sequence-region c1 1 10\nc1\ts\tt\t+7\t10\t.\t?\t.\t.\n";
    assert_eq!(check("a.gff3", good), Ok(true));
    assert_eq!(check("a.gff", good), Ok(true));
    assert_eq!(check("a.txt", good), Ok(false));
    assert_eq!(check("a.GFF3", good), Ok(false));
    for version in [
        "##gff-version 3.",
        "##gff-version  3.1.2",
        "##gff-version\t3..1",
    ] {
        assert_eq!(
            check("v.gff3", &good.replacen("##gff-version 3", version, 1)),
            Ok(true),
            "{version}"
        );
    }
    for version in [
        "##gff-version 3 ",
        "",
        "##gff-version 2",
        "##gff-version 3a",
    ] {
        assert_eq!(
            check("v.gff3", &good.replacen("##gff-version 3", version, 1)),
            Ok(false),
            "{version:?}"
        );
    }
    assert_eq!(check("h.gff3", "##gff-version 3\n# only\n"), Ok(false));
    assert_eq!(
        check("m.gff3", "##gff-version 3\nc1\ts\tt\t1\t10\t.\t+\t.\t.\t\n"),
        Ok(false)
    );
    assert_eq!(
        check("s.gff3", "##gff-version 3\nc1\ts\tt\t1\t10\t.\tx\t.\t.\n"),
        Ok(false)
    );
    assert_eq!(
        check("n.gff3", "##gff-version 3\nc1\ts\tt\t 1\t10\t.\t+\t.\t.\n"),
        Ok(false)
    );
    assert_eq!(
        check(
            "f.gff3",
            "##gff-version 3\n###\n##FASTA\nc1\ts\tt\t1\t10\t.\t+\t.\t.\n"
        ),
        Ok(true)
    );
    // Gzip text under a plain name, and text under a gzip name.
    assert_eq!(check("t.gff3.gz", good), Ok(false));
    assert_eq!(
        check("e.gff3", ""),
        Err(GffError::Raw(
            "Cannot invoke \"java.lang.CharSequence.length()\" because \"this.text\" is null"
                .into()
        ))
    );
    let gz = dir.join("z.gff3.gz");
    let mut writer = noodles::bgzf::io::Writer::new(std::fs::File::create(&gz).unwrap());
    std::io::Write::write_all(&mut writer, good.as_bytes()).unwrap();
    writer.finish().unwrap();
    assert_eq!(can_decode(&gz), Ok(true));
    assert_eq!(can_decode(&dir.join("missing.gff3")), Ok(false));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn check_extension_names_the_path() {
    assert!(check_extension(Path::new("x.gff3")).is_ok());
    assert!(check_extension(Path::new("x.gff.gz")).is_ok());
    assert_eq!(
        check_extension(Path::new("x.out.GFF3")).unwrap_err(),
        GffError::Tribble("File x.out.GFF3 does not have extension consistent with gff3".into())
    );
}

#[test]
fn errors_name_the_source_as_the_reader_does() {
    let path = Path::new("/abs/b.gff3");
    let tribble = GffError::Tribble("Attribute string ID=a; is invalid".into());
    assert_eq!(
        tribble.into_message(path, None),
        "Attribute string ID=a; is invalid, for input source: /abs/b.gff3"
    );
    let raw = GffError::Raw("URLDecoder: Incomplete trailing escape (%) pattern".into());
    assert_eq!(
        raw.into_message(path, None),
        "URLDecoder: Incomplete trailing escape (%) pattern"
    );
    let number = GffError::Number("For input string: \"x\"".into());
    assert_eq!(
        number.clone().into_message(path, None),
        "Error parsing LineIteratorImpl(SynchronousLineReader) at the first record, for input source: /abs/b.gff3"
    );
    assert_eq!(
        number.into_message(path, Some(("c1", 5, 9))),
        "Error parsing LineIteratorImpl(SynchronousLineReader) just after record at: c1:5-9, for input source: /abs/b.gff3"
    );
}
