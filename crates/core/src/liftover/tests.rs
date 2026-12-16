use super::*;

fn parse(text: &str) -> crate::error::Result<ChainSet> {
    ChainSet::parse(text.as_bytes(), "t.chain")
}

fn error(text: &str) -> String {
    match parse(text) {
        Ok(_) => panic!("{text:?} parsed"),
        Err(e) => e.to_string(),
    }
}

fn query<'a>(contig: &'a str, start: i32, end: i32) -> Query<'a> {
    Query {
        contig,
        start,
        end,
        negative: false,
        name: Some("q"),
    }
}

/// Chain 1: `a1` to `b1` on `+`, three blocks: a gap in the source only,
/// then a gap in the target only. Chain 2: part of `a1` to `b2` on `-`.
const TWO_CHAINS: &str = "chain 100 a1 1000 + 0 300 b1 1200 + 100 420 1\n\
                          100 50 0\n50 0 70\n100\n\n\
                          chain 50 a1 1000 + 80 120 b2 500 - 0 40 2\n40\n";

fn lift(set: &ChainSet, q: &Query, min_match: f64) -> Option<Lifted> {
    let mut lifter = Lifter::new(set, |_| {});
    lifter.lift(q, min_match).expect("lift")
}

fn lifted(contig: &str, start: i32, end: i32, negative: bool) -> Option<Lifted> {
    Some(Lifted {
        contig: contig.to_owned(),
        start,
        end,
        negative,
    })
}

#[test]
fn chain_worked_example_negative_strand() {
    let set = parse("chain 1000 A 100 + 10 60 B 200 - 20 70 1\n50\n").unwrap();
    assert_eq!(set.len(), 1);
    assert_eq!(
        lift(&set, &query("A", 11, 20), 0.95),
        lifted("B", 171, 180, true)
    );
    let negative = Query {
        negative: true,
        ..query("A", 11, 20)
    };
    assert_eq!(lift(&set, &negative, 0.95), lifted("B", 171, 180, false));
}

#[test]
fn chain_lifts_across_gaps() {
    let set = parse(TWO_CHAINS).unwrap();
    // Inside the first block.
    assert_eq!(
        lift(&set, &query("a1", 1, 50), 0.95),
        lifted("b1", 101, 150, false)
    );
    // Over the source-only gap: the span covers it, 20 of 21 bases match.
    assert_eq!(
        lift(&set, &query("a1", 150, 170), 0.95),
        lifted("b1", 201, 220, false)
    );
    assert_eq!(
        lift(&set, &query("a1", 141, 160), 0.5),
        lifted("b1", 201, 210, false)
    );
    // Over the target-only gap: the lifted span is 70 bases longer.
    assert_eq!(
        lift(&set, &query("a1", 191, 210), 0.95),
        lifted("b1", 241, 330, false)
    );
    // In a gap: no block, no lift.
    assert_eq!(lift(&set, &query("a1", 121, 150), 0.0), None);
    // Off every chain, and an unknown contig.
    assert_eq!(lift(&set, &query("a1", 301, 310), 0.0), None);
    assert_eq!(lift(&set, &query("zz", 1, 10), 0.0), None);
    // The threshold is `length >= minMatch * size` in double: 19 of 20.
    assert_eq!(
        lift(&set, &query("a1", 282, 301), 0.95),
        lifted("b1", 402, 420, false)
    );
    assert_eq!(lift(&set, &query("a1", 283, 302), 0.95), None);
}

#[test]
fn two_passing_chains_give_none() {
    let set = parse(TWO_CHAINS).unwrap();
    // 91..110: 10 bases on chain 1, 20 on chain 2.
    assert_eq!(
        lift(&set, &query("a1", 91, 110), 0.95),
        lifted("b2", 471, 490, true)
    );
    assert_eq!(lift(&set, &query("a1", 91, 110), 0.5), None);
}

#[test]
fn equal_chains_collapse() {
    let twice = format!("{TWO_CHAINS}\nchain 50 a1 1000 + 80 120 b2 500 - 0 40 2\n40\n");
    let set = parse(&twice).unwrap();
    assert_eq!(set.overlaps("a1", 91, 110).len(), 2);
    assert_eq!(
        lift(&set, &query("a1", 91, 110), 0.95),
        lifted("b2", 471, 490, true)
    );
    // Another id makes another chain: two pass, none lifts.
    let other = format!("{TWO_CHAINS}\nchain 50 a1 1000 + 80 120 b2 500 - 0 40 3\n40\n");
    let set = parse(&other).unwrap();
    assert_eq!(set.overlaps("a1", 91, 110).len(), 3);
    assert_eq!(lift(&set, &query("a1", 91, 110), 0.95), None);
}

#[test]
fn below_threshold_logged_once_per_interval() {
    let set = parse(TWO_CHAINS).unwrap();
    let mut lines = Vec::new();
    let mut lifter = Lifter::new(&set, |line: &str| lines.push(line.to_owned()));
    assert_eq!(lifter.lift(&query("a1", 71, 130), 0.95).unwrap(), None);
    assert_eq!(lifter.failed_below_threshold(), 1);
    assert_eq!(
        lifter.lift(&query("a1", 1, 50), 0.95).unwrap(),
        lifted("b1", 101, 150, false)
    );
    assert_eq!(lifter.failed_below_threshold(), 1);
    lifter.log_failed = false;
    assert_eq!(lifter.lift(&query("a1", 71, 130), 0.95).unwrap(), None);
    assert_eq!(lifter.failed_below_threshold(), 2);
    drop(lifter);
    lines.sort();
    assert_eq!(
        lines,
        [
            "Interval q failed to match chain 1 because intersection length 30 < minMatchSize 57.0 (0.5 < 0.95)",
            "Interval q failed to match chain 2 because intersection length 40 < minMatchSize 57.0 (0.6666667 < 0.95)",
        ]
    );
}

#[test]
fn diagnostic_lines_as_partial_liftover_prints_them() {
    let set = parse(TWO_CHAINS).unwrap();
    let lifter = Lifter::new(&set, |_| {});
    let mut lines = lifter.diagnostic(&query("a1", 71, 130)).unwrap();
    lines.sort();
    assert_eq!(
        lines,
        [
            "a1:71-130\t+\tq intersection null (len 60)=>b1:171-200\t+\tq(+) using chain 1 ; pct matched 0.5",
            "a1:81-120\t+\tq intersection null (len 40)=>b2:461-500\t-\tq(-) using chain 2 ; pct matched 0.6666667",
        ]
    );
    assert_eq!(
        lifter.diagnostic(&query("a1", 131, 150)).unwrap(),
        ["a1:131-150\t+\tq intersection null (len 20)=>null using chain 1"]
    );
}

#[test]
fn zero_length_interval_fails() {
    let set = parse(TWO_CHAINS).unwrap();
    let mut lifter = Lifter::new(&set, |_| {});
    let error = lifter
        .lift(&query("a1", 11, 10), 0.95)
        .unwrap_err()
        .to_string();
    assert_eq!(
        error,
        "Zero-length interval cannot be lifted over.  Interval: q"
    );
    let unnamed = Query {
        name: None,
        ..query("a1", 11, 10)
    };
    let error = lifter.lift(&unnamed, 0.95).unwrap_err().to_string();
    assert_eq!(
        error,
        "Zero-length interval cannot be lifted over.  Interval: null"
    );
}

#[test]
fn zero_size_block_inside_query_fails() {
    // Blocks 0..10, 15..15 (no base) and 20..30.
    let set = parse("chain 1 A 100 + 0 30 B 100 + 0 30 4\n10 5 5\n0 5 5\n10\n").unwrap();
    let mut lifter = Lifter::new(&set, |_| {});
    let error = lifter
        .lift(&query("A", 1, 30), 0.95)
        .unwrap_err()
        .to_string();
    assert_eq!(error, "Should have been some intersection.");
    assert_eq!(
        lifter.lift(&query("A", 1, 10), 0.95).unwrap(),
        lifted("B", 1, 10, false)
    );
}

#[test]
fn negative_block_size_linear_path() {
    // Block sizes 10, -5 and 0: validate passes, the blocks are not in
    // order of their ends, so the lift walks them all as htsjdk does.
    let set = parse("chain 1 A 100 + 0 20 B 100 + 0 20 7\n10 5 5\n-5 10 10\n0\n").unwrap();
    assert!(!set.chain(0).ordered());
    assert_eq!(
        lift(&set, &query("A", 3, 8), 0.95),
        lifted("B", 3, 8, false)
    );
    let mut lifter = Lifter::new(&set, |_| {});
    let error = lifter
        .lift(&query("A", 1, 20), 0.0)
        .unwrap_err()
        .to_string();
    assert_eq!(error, "Should have been some intersection.");
    let ordered = parse(TWO_CHAINS).unwrap();
    assert!(ordered.chain(0).ordered());
}

#[test]
fn chain_parse_messages_name_the_line() {
    let at = |message: &str, line: u32| format!("{message} in chain file t.chain at line {line}");
    assert_eq!(
        error("chain 1 A 100\n"),
        at("chain line has wrong number of fields", 1)
    );
    assert_eq!(
        error("#c\nchair 1000 A 100 + 10 60 B 200 - 20 70 1\n50\n"),
        at("chain line does not start with 'chain'", 2)
    );
    assert_eq!(
        error("chain x A 100 + 10 60 B 200 - 20 70 1\n50\n"),
        at("Invalid field", 1)
    );
    assert_eq!(
        error("chain 1 A 100 + 10 60 B 200 - 20 70 2147483648\n50\n"),
        at("Invalid field", 1)
    );
    assert_eq!(
        error("chain 1 A 100 + 10 60 B 200 - 20 70 1\n50 1\n"),
        at("Block line has unexpected number of fields", 2)
    );
    assert_eq!(
        error("chain 1 A 100 + 10 60 B 200 - 20 70 1\n50\n50\n"),
        at("Terminal block seen before end of chain", 3)
    );
    assert_eq!(
        error("chain 1 A 100 + 10 60 B 200 - 20 70 1\n"),
        at("Reached end of chain without seeing terminal block", 1)
    );
    // Probe: an unterminated last line counts.
    assert_eq!(
        error("chain 1000 a1 1000 + 0 100 b1 1200 + 0 100 1\n100 0 0"),
        at("Reached end of chain without seeing terminal block", 2)
    );
    // Probe: a blank line right after the header ends the chain.
    assert_eq!(
        error("chain 1000 a1 1000 + 0 100 b1 1200 + 0 100 1\n\n"),
        at("Reached end of chain without seeing terminal block", 2)
    );
    // Probe: a raw NumberFormatException out of a block line.
    assert_eq!(
        error("chain 1000 a1 1000 + 0 100 b1 1200 + 0 100 1\n50 x 0\n50\n"),
        "java.lang.NumberFormatException: For input string: \"x\""
    );
    assert_eq!(
        error("chain 1000 a1 1000 + 0 100 b1 1200 + 0 100 1\nx\n"),
        "java.lang.NumberFormatException: For input string: \"x\""
    );
}

#[test]
fn chain_validate_messages() {
    let cases = [
        (
            "chain 1 A 0 + 0 10 B 100 + 0 10 3\n10\n",
            "fromSequenceSize is not positive: 0 for chain 3",
        ),
        (
            "chain 1 A 100 + -1 10 B 100 + 0 11 3\n11\n",
            "fromChainStart is negative: -1 for chain 3",
        ),
        (
            "chain 1 A 100 + 0 -10 B 100 + 0 10 3\n10\n",
            "fromChainEnd is negative: -10 for chain 3",
        ),
        (
            "chain 1 A 100 + 0 10 B -5 + 0 10 3\n10\n",
            "toSequenceSize is not positive: -5 for chain 3",
        ),
        (
            "chain 1 A 100 + 0 10 B 100 + -2 8 3\n10\n",
            "toChainStart is negative: -2 for chain 3",
        ),
        (
            "chain 1 A 100 + 0 10 B 100 + 0 -1 3\n10\n",
            "toChainEnd is negative: -1 for chain 3",
        ),
        (
            "chain 1 A 100 + 10 10 B 100 + 0 10 3\n0\n",
            "from length is not positive: 0 for chain 3",
        ),
        (
            "chain 1 A 100 + 0 10 B 100 + 10 5 3\n10\n",
            "to length is not positive: -5 for chain 3",
        ),
        (
            "chain 1 A 5 + 0 10 B 100 + 0 10 3\n10\n",
            "From chain length (10) < from sequence length (5) for chain 3",
        ),
        (
            "chain 1 A 100 + 0 10 B 5 + 0 10 3\n10\n",
            "To chain length (10) < to sequence length (5) for chain 3",
        ),
        (
            "chain 1  100 + 0 10 B 100 + 0 10 3\n10\n",
            "Chain 3has empty from sequence name.",
        ),
        (
            "chain 1 A 100 + 0 10  100 + 0 10 3\n10\n",
            "Chain 3has empty to sequence name.",
        ),
        (
            "chain 1 A 100 + 0 60 B 100 + 0 60 3\n50\n",
            "Last block from end != chain from end for chain 3",
        ),
        (
            "chain 1 A 100 + 0 50 B 100 + 0 70 3\n50\n",
            "Last block to end < chain to end for chain 3",
        ),
        (
            "chain 1 A 100 + 0 40 B 100 + 0 50 3\n30 -10 0\n20\n",
            "Continuous block 1 from starts before previous block ends for chain 3",
        ),
        (
            "chain 1 A 100 + 0 50 B 100 + 0 40 3\n30 0 -10\n20\n",
            "Continuous block 1 to starts before previous block ends for chain 3",
        ),
    ];
    for (text, message) in cases {
        assert_eq!(error(text), message, "{text:?}");
    }
}

#[test]
fn chain_blank_line_between_chains() {
    let set = parse(TWO_CHAINS).unwrap();
    assert_eq!(set.len(), 2);
    // A second blank line reads as a chain line of one field.
    assert_eq!(
        error("chain 1000 a1 1000 + 0 100 b1 1200 + 0 100 1\n100\n\n\n"),
        "chain line has wrong number of fields in chain file t.chain at line 4"
    );
    // Comment lines between chains are skipped and counted.
    let commented = TWO_CHAINS.replace("\n\nchain 50", "\n\n# note\n#\nchain 50");
    assert_eq!(parse(&commented).unwrap().len(), 2);
    // Tabs and a trailing space split as `split("\\s")`.
    let set = parse("chain\t1000\tA 100 + 10 60 B 200 - 20 70 1 \n50\t\n").unwrap();
    assert_eq!(set.len(), 1);
}

#[test]
fn chain_crlf() {
    let set = parse(&TWO_CHAINS.replace('\n', "\r\n")).unwrap();
    assert_eq!(set.len(), 2);
    assert_eq!(
        lift(&set, &query("a1", 91, 110), 0.95),
        lifted("b2", 471, 490, true)
    );
    let cr = parse(&TWO_CHAINS.replace('\n', "\r")).unwrap();
    assert_eq!(cr.len(), 2);
}

#[test]
fn chain_gzip() {
    use std::io::Write;
    let dir = std::env::temp_dir().join(format!("bammetrics-liftover-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let gz = dir.join("t.chain.gz");
    let mut writer = noodles::bgzf::io::Writer::new(std::fs::File::create(&gz).unwrap());
    writer.write_all(TWO_CHAINS.as_bytes()).unwrap();
    writer.finish().unwrap();
    let set = ChainSet::read(&gz).unwrap();
    assert_eq!(set.len(), 2);
    let plain = dir.join("t.chain");
    std::fs::write(&plain, TWO_CHAINS).unwrap();
    assert_eq!(ChainSet::read(&plain).unwrap().len(), 2);
    // The source name is the path as given.
    let bad = dir.join("bad.chain");
    std::fs::write(&bad, "chain 1\n").unwrap();
    let message = ChainSet::read(&bad).err().unwrap().to_string();
    assert_eq!(
        message,
        format!(
            "chain line has wrong number of fields in chain file {} at line 1",
            bad.display()
        )
    );
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn validate_to_sequences_names_the_chain_picard_names() {
    // Probes on Picard 3.5.0: getAll() order puts b9 first of four contigs
    // and `by` first of three chains on one contig.
    let four = "chain 1000 a1 1000 + 0 100 b8 1200 + 0 100 1\n100\n\n\
                chain 1000 a2 600 + 0 100 b9 500 + 0 100 2\n100\n\n\
                chain 1000 a3 600 + 0 100 b7 500 + 0 100 3\n100\n\n\
                chain 1000 a4 600 + 0 100 b6 500 + 0 100 4\n100\n";
    let set = parse(four).unwrap();
    let error = set
        .validate_to_sequences(|_| false)
        .unwrap_err()
        .to_string();
    assert_eq!(
        error,
        "Sequence b9 from chain file is not found in sequence dictionary."
    );
    let one = "chain 1000 a1 1000 + 0 100 bx 1200 + 0 100 1\n100\n\n\
               chain 1000 a1 1000 + 200 300 by 1200 + 0 100 2\n100\n\n\
               chain 5 a1 1000 + 0 100 bz 1200 + 0 100 3\n100\n";
    let set = parse(one).unwrap();
    let error = set
        .validate_to_sequences(|_| false)
        .unwrap_err()
        .to_string();
    assert_eq!(
        error,
        "Sequence by from chain file is not found in sequence dictionary."
    );
    assert!(set.validate_to_sequences(|_| true).is_ok());
    let error = set
        .validate_to_sequences(|name| name != "bz")
        .unwrap_err()
        .to_string();
    assert_eq!(
        error,
        "Sequence bz from chain file is not found in sequence dictionary."
    );
}

#[test]
fn contig_map_holds_every_target() {
    let set = parse(TWO_CHAINS).unwrap();
    let map = set.contig_map();
    assert_eq!(map.len(), 1);
    let mut targets = map["a1"].clone();
    targets.sort_unstable();
    assert_eq!(targets, ["b1", "b2"]);
}

#[test]
fn chain_hash_is_javas() {
    // `Chain.hashCode` of `chain 1000 A 100 + 10 60 B 200 - 20 70 1` with
    // block 50, worked by hand from the formula of htsjdk 5.0.0.
    let set = parse("chain 1000 A 100 + 10 60 B 200 - 20 70 1\n50\n").unwrap();
    let chain = set.chain(0);
    let bits = 1000f64.to_bits();
    let mut h = (bits ^ (bits >> 32)) as i32;
    let interval = (i32::from(b'A').wrapping_mul(31).wrapping_add(11))
        .wrapping_mul(31)
        .wrapping_add(60);
    let block = (10i32 * 31 + 20) * 31 + 50;
    for v in [
        interval,
        i32::from(b'A'),
        100,
        10,
        60,
        i32::from(b'B'),
        200,
        1,
        20,
        70,
        1,
        31 + block,
    ] {
        h = h.wrapping_mul(31).wrapping_add(v);
    }
    assert_eq!(chain.java_hash(), h);
}

#[test]
fn fixture_lifts_as_picard_lifts_it() {
    // tests/data/make_liftover_fixtures.py --picard: Picard 3.5.0's
    // LiftOverIntervalList OUTPUT and REJECT for in.interval_list.
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/liftover");
    let body = |name: &str| -> Vec<String> {
        std::fs::read_to_string(dir.join(name))
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('@'))
            .map(str::to_owned)
            .collect()
    };
    let picard_log = std::fs::read_to_string(dir.join("picard_lifted.log")).unwrap();
    for chain in ["chain.txt", "chain.txt.gz", "chain_crlf.txt"] {
        let set = ChainSet::read(&dir.join(chain)).unwrap();
        let log = std::cell::RefCell::new(String::new());
        let mut lifter = Lifter::new(&set, |line: &str| {
            log.borrow_mut()
                .push_str(&format!("INFO\tLiftOver\t{line}\n"));
        });
        let (mut lifted, mut rejected) = (Vec::new(), Vec::new());
        for line in body("in.interval_list") {
            let f: Vec<&str> = line.split('\t').collect();
            if f[0] == "zz" {
                continue;
            }
            let q = Query {
                contig: f[0],
                start: f[1].parse().unwrap(),
                end: f[2].parse().unwrap(),
                negative: f[3] == "-",
                name: Some(f[4]),
            };
            match lifter.lift(&q, 0.95).unwrap() {
                Some(l) => lifted.push(format!(
                    "{}\t{}\t{}\t{}\t{}",
                    l.contig,
                    l.start,
                    l.end,
                    if l.negative { '-' } else { '+' },
                    f[4]
                )),
                None => {
                    let length = q.end - q.start + 1;
                    log.borrow_mut().push_str(&format!(
                        "WARNING\tLiftOverIntervalList\tLiftover failed for {}:{}-{}\t{}\t{} (len {length})\n",
                        f[0], f[1], f[2], f[3], f[4]
                    ));
                    for partial in lifter.diagnostic(&q).unwrap() {
                        log.borrow_mut()
                            .push_str(&format!("INFO\tLiftOverIntervalList\t{partial}\n"));
                    }
                    rejected.push(line.clone());
                }
            }
        }
        let mut expected = body("picard_lifted.interval_list");
        expected.sort();
        lifted.sort();
        assert_eq!(lifted, expected, "{chain}");
        assert_eq!(rejected, body("picard_rejected.interval_list"), "{chain}");
        drop(lifter);
        assert_eq!(log.into_inner(), picard_log, "{chain}");
    }
    let missing = ChainSet::read(&dir.join("chain_missing.txt")).unwrap();
    let error = missing
        .validate_to_sequences(|name| ["t1", "t2", "t3"].contains(&name))
        .unwrap_err()
        .to_string();
    assert_eq!(
        error,
        "Sequence t9 from chain file is not found in sequence dictionary."
    );
}
