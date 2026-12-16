use super::*;

fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/liftover")
}

fn scratch(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-lift-{tag}-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map_or(0, |d| d.as_nanos())
    ));
    std::fs::create_dir_all(&dir).expect("scratch");
    dir
}

fn args(pairs: &[(&str, String)]) -> Vec<String> {
    pairs.iter().map(|(k, v)| format!("{k}={v}")).collect()
}

fn run(pairs: &[(&str, String)]) -> (Result<Lift>, Vec<String>) {
    let inv = TOOL.parse(&args(pairs)).expect("parse");
    let mut lines = Vec::new();
    let result = lift(&inv, &mut |level, class, message| {
        lines.push(format!("{}\t{class}\t{message}", level.name()));
    });
    (result, lines)
}

fn body(text: &str) -> Vec<&str> {
    text.lines().filter(|l| !l.starts_with('@')).collect()
}

#[test]
fn fixture_lifts_and_rejects_as_picard_does() {
    let dir = scratch("fixture");
    let f = fixtures();
    let (out, reject) = (dir.join("out.interval_list"), dir.join("rej.interval_list"));
    let (result, lines) = run(&[
        ("I", f.join("in.interval_list").display().to_string()),
        ("O", out.display().to_string()),
        ("SD", f.join("tgt.dict").display().to_string()),
        ("CHAIN", f.join("chain.txt").display().to_string()),
        ("REJECT", reject.display().to_string()),
    ]);
    let result = result.expect("lift");
    assert_eq!(result.status(), 1);
    let want = std::fs::read_to_string(f.join("picard_lifted.interval_list")).unwrap();
    let got = std::fs::read_to_string(&out).unwrap();
    assert_eq!(got, want);
    let want = std::fs::read_to_string(f.join("picard_rejected.interval_list")).unwrap();
    assert_eq!(
        body(&std::fs::read_to_string(&reject).unwrap()),
        body(&want)
    );
    assert!(
        lines[0]
            .starts_with("INFO\tLiftOverIntervalList\tLifting over 20 intervals, encompassing ")
    );
    let last = lines.last().unwrap();
    assert!(last.starts_with("INFO\tLiftOverIntervalList\tLiftover Complete. \n"));
    // The picard log of the fixture: every line but the first and the last.
    let picard = std::fs::read_to_string(f.join("picard_lifted.log")).unwrap();
    let mine = lines[1..lines.len() - 1].join("\n");
    assert_eq!(mine, picard.trim_end());
}

#[test]
fn verbosity_drops_levels() {
    let dir = scratch("verbosity");
    let f = fixtures();
    let (result, lines) = run(&[
        ("I", f.join("in.interval_list").display().to_string()),
        ("O", dir.join("o.interval_list").display().to_string()),
        ("SD", f.join("tgt.dict").display().to_string()),
        ("CHAIN", f.join("chain.txt").display().to_string()),
        ("VERBOSITY", "ERROR".to_owned()),
    ]);
    result.expect("lift");
    assert!(lines.is_empty(), "{lines:?}");
}

#[test]
fn an_output_that_is_an_input_is_refused() {
    let dir = scratch("same");
    let f = fixtures();
    let copy = dir.join("in.interval_list");
    std::fs::copy(f.join("in.interval_list"), &copy).unwrap();
    let (result, _) = run(&[
        ("I", copy.display().to_string()),
        ("O", copy.display().to_string()),
        ("SD", f.join("tgt.dict").display().to_string()),
        ("CHAIN", f.join("chain.txt").display().to_string()),
    ]);
    assert!(matches!(result, Err(Error::Usage(_))));
}

#[test]
fn a_missing_target_contig_leaves_no_file() {
    let dir = scratch("missing");
    let f = fixtures();
    let out = dir.join("o.interval_list");
    let (result, _) = run(&[
        ("I", f.join("in.interval_list").display().to_string()),
        ("O", out.display().to_string()),
        ("SD", f.join("tgt.dict").display().to_string()),
        ("CHAIN", f.join("chain_missing.txt").display().to_string()),
    ]);
    let message = result.err().expect("fails").to_string();
    assert!(
        message.contains("from chain file is not found in sequence dictionary."),
        "{message}"
    );
    assert!(!out.exists());
}

#[test]
fn summary_prints_java_general_format() {
    assert_eq!(
        summary(1, 3, 20, 60),
        "Liftover Complete. \n1 of 3 intervals failed (33.3333%) to liftover, encompassing 20 \
         of 60 bases (33.3333%)."
    );
    assert_eq!(
        summary(0, 0, 0, 0),
        "Liftover Complete. \n0 of 0 intervals failed (NaN%) to liftover, encompassing 0 of 0 \
         bases (NaN%)."
    );
    assert!(summary(2, 2, 7, 7).contains("(100.000%)"));
}
