use std::os::unix::fs::DirBuilderExt;

use super::*;

fn scratch(name: &str) -> PathBuf {
    let dir =
        std::env::temp_dir().join(format!("bammetrics-sort-vcf-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::DirBuilder::new()
        .mode(0o700)
        .create(&dir)
        .expect("scratch dir");
    dir
}

const CONTIGS: &str = "##contig=<ID=c1,length=1000>\n##contig=<ID=c2,length=1000>\n";
const KEYS: &str = "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
                    ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
                    ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n";

fn header(contigs: &str, extra: &str, samples: &[&str]) -> String {
    let columns = if samples.is_empty() {
        String::new()
    } else {
        format!("\tFORMAT\t{}", samples.join("\t"))
    };
    format!(
        "##fileformat=VCFv4.2\n{KEYS}{extra}{contigs}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\t\
         INFO{columns}\n"
    )
}

/// A record whose genotypes are `1/1:4` and `0/1:3` for two samples.
fn record(contig: &str, pos: u32, id: &str) -> String {
    format!("{contig}\t{pos}\t{id}\tA\tC\t50\t.\tDP=5\tGT:DP\t1/1:4\t0/1:3\n")
}

fn site(contig: &str, pos: u32, id: &str) -> String {
    format!("{contig}\t{pos}\t{id}\tA\tC\t50\t.\tDP=5\n")
}

fn plain(dir: &Path, name: &str, text: &str) -> PathBuf {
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
        .expect("inflate");
        return text;
    }
    String::from_utf8(bytes).expect("text")
}

fn body(path: &Path) -> Vec<String> {
    text_of(path)
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(str::to_owned)
        .collect()
}

fn ids(path: &Path) -> Vec<String> {
    body(path)
        .iter()
        .map(|l| l.split('\t').nth(2).unwrap().to_owned())
        .collect()
}

fn failure(args: &[String]) -> String {
    match run(args) {
        Ok(_) => panic!("{args:?}: no failure"),
        Err(e) => e.to_string(),
    }
}

#[test]
fn records_sort_by_contig_then_start_ties_in_input_order() {
    let dir = scratch("ties");
    let a = plain(
        &dir,
        "a.vcf",
        &format!(
            "{}{}{}{}{}",
            header(CONTIGS, "", &["A", "B"]),
            record("c2", 10, "x1"),
            record("c1", 50, "t1"),
            record("c1", 5, "x2"),
            record("c1", 50, "t2"),
        ),
    );
    let b = plain(
        &dir,
        "b.vcf",
        &format!(
            "{}{}{}",
            header(CONTIGS, "", &["A", "B"]),
            record("c1", 50, "u1"),
            record("c1", 50, "u2"),
        ),
    );
    let out = dir.join("out.vcf");
    run(&args(&[&a, &b], &out, &[])).expect("sorted");
    assert_eq!(ids(&out), ["x2", "t1", "t2", "u1", "u2", "x1"]);
    run(&args(&[&b, &a], &out, &[])).expect("sorted");
    assert_eq!(ids(&out), ["x2", "u1", "u2", "t1", "t2", "x1"]);
    assert!(dir.join("out.vcf.idx").exists());
    // Past MAX_RECORDS_IN_RAM each record is written twice: the same
    // bytes on these records.
    let again = dir.join("again.vcf");
    run(&args(&[&b, &a], &again, &["MAX_RECORDS_IN_RAM=1"])).expect("round trip");
    assert_eq!(text_of(&out), text_of(&again));
}

#[test]
fn samples_come_out_sorted_with_their_genotypes() {
    let dir = scratch("samples");
    let input = plain(
        &dir,
        "ba.vcf",
        &format!(
            "{}{}",
            header(CONTIGS, "", &["B", "A"]),
            record("c1", 5, "x")
        ),
    );
    let out = dir.join("out.vcf");
    run(&args(&[&input], &out, &[])).expect("sorted");
    let text = text_of(&out);
    assert!(text.contains("FORMAT\tA\tB\n"), "{text}");
    assert_eq!(
        body(&out),
        ["c1\t5\tx\tA\tC\t50\t.\tDP=5\tGT:DP\t0/1:3\t1/1:4"]
    );
}

#[test]
fn a_sites_only_input_first_takes_the_samples_of_the_next() {
    let dir = scratch("sites");
    let sites = plain(
        &dir,
        "sites.vcf",
        &format!("{}{}", header(CONTIGS, "", &[]), site("c1", 5, "s")),
    );
    let calls = plain(
        &dir,
        "calls.vcf",
        &format!(
            "{}{}",
            header(CONTIGS, "", &["A", "B"]),
            record("c1", 7, "x")
        ),
    );
    let out = dir.join("out.vcf");
    run(&args(&[&sites, &calls], &out, &[])).expect("sorted");
    assert_eq!(
        body(&out),
        [
            "c1\t5\ts\tA\tC\t50\t.\tDP=5\tGT\t./.\t./.",
            "c1\t7\tx\tA\tC\t50\t.\tDP=5\tGT:DP\t1/1:4\t0/1:3",
        ]
    );
    // Round trip: the same bytes.
    let again = dir.join("again.vcf");
    run(&args(&[&sites, &calls], &again, &["MAX_RECORDS_IN_RAM=1"])).expect("round trip");
    assert_eq!(text_of(&out), text_of(&again));
    let message = failure(&args(&[&calls, &sites], &out, &[]));
    assert!(
        message.contains("sites.vcf has sample names that don't match the other files."),
        "{message}"
    );
}

#[test]
fn an_input_without_contigs_takes_a_dictionary_or_fails() {
    let dir = scratch("dictionary");
    let bare = plain(
        &dir,
        "bare.vcf",
        &format!("{}{}", header("", "", &["A", "B"]), record("c1", 5, "x")),
    );
    let out = dir.join("out.vcf");
    let message = failure(&args(&[&bare], &out, &[]));
    assert!(
        message.contains("Sequence dictionary was missing or empty for the VCF: ")
            && message.contains(
                "bare.vcf Please add a sequence dictionary to this VCF or specify \
                 SEQUENCE_DICTIONARY."
            ),
        "{message}"
    );
    let dict = plain(
        &dir,
        "ref.dict",
        "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:1000\tAS:hg38\tM5:0123\n@SQ\tSN:c2\tLN:1000\n",
    );
    let sd = format!("SD={}", dict.display());
    run(&args(&[&bare], &out, &[&sd])).expect("sorted");
    let text = text_of(&out);
    assert!(
        text.contains("##contig=<ID=c1,length=1000,assembly=hg38>\n##contig=<ID=c2,length=1000>\n"),
        "{text}"
    );
    // A later input without contigs takes the first input's.
    let full = plain(
        &dir,
        "full.vcf",
        &format!(
            "{}{}",
            header(CONTIGS, "", &["A", "B"]),
            record("c2", 1, "y")
        ),
    );
    run(&args(&[&full, &bare], &out, &[])).expect("sorted");
    assert_eq!(ids(&out), ["x", "y"]);
}

#[test]
fn dictionaries_must_be_the_same() {
    let dir = scratch("same");
    let a = plain(
        &dir,
        "a.vcf",
        &format!(
            "{}{}",
            header(CONTIGS, "", &["A"]),
            "c1\t1\t.\tA\tC\t5\t.\t.\tGT\t0/1\n"
        ),
    );
    let longer = plain(
        &dir,
        "b.vcf",
        &format!(
            "{}{}",
            header(
                "##contig=<ID=c1,length=1000>\n##contig=<ID=c2,length=999>\n",
                "",
                &["A"]
            ),
            "c1\t2\t.\tA\tC\t5\t.\t.\tGT\t0/1\n"
        ),
    );
    let out = dir.join("out.vcf");
    let message = failure(&args(&[&a, &longer], &out, &[]));
    assert!(
        message.contains(
            "java.lang.AssertionError: SAM dictionaries are not the same: \
             SAMSequenceRecord(name=c2,length=999,dict_index=1,assembly=null,alternate_names=[]) \
             was found when SAMSequenceRecord(name=c2,length=1000,dict_index=1,assembly=null,\
             alternate_names=[]) was expected."
        ),
        "{message}"
    );
    // An external dictionary whose AN names the contig matches it, and one
    // with a contig fewer is a record present in only one dictionary.
    let alt = plain(
        &dir,
        "alt.dict",
        "@SQ\tSN:chr1\tLN:1000\tAN:c1,one\n@SQ\tSN:c2\tLN:1000\n",
    );
    run(&args(&[&a], &out, &[&format!("SD={}", alt.display())])).expect("alternate name");
    let short = plain(&dir, "short.dict", "@SQ\tSN:c1\tLN:1000\tAN:x,y\n");
    let message = failure(&args(&[&a], &out, &[&format!("SD={}", short.display())]));
    assert!(
        message.contains(
            "SAMSequenceRecord(name=c2,length=1000,dict_index=1,assembly=null,alternate_names=[]) \
             is present in only one dictionary."
        ),
        "{message}"
    );
}

#[test]
fn a_contig_the_header_lacks_fails_once_two_records_compare() {
    let dir = scratch("unknown");
    let one = plain(
        &dir,
        "one.vcf",
        &format!(
            "{}{}",
            header(CONTIGS, "", &["A", "B"]),
            record("c3", 5, "x")
        ),
    );
    let two = plain(
        &dir,
        "two.vcf",
        &format!(
            "{}{}{}",
            header(CONTIGS, "", &["A", "B"]),
            record("c1", 5, "y"),
            record("c3", 5, "x")
        ),
    );
    let out = dir.join("out.vcf");
    run(&args(&[&one], &out, &[])).expect("one record is never compared");
    assert_eq!(ids(&out), ["x"]);
    let message = failure(&args(&[&two], &out, &[]));
    assert!(
        message.contains("java.util.Map.get(Object)\" is null"),
        "{message}"
    );
    let gz = dir.join("out.vcf.gz");
    let message = failure(&args(&[&one], &gz, &[]));
    assert!(
        message.contains("SAMSequenceDictionary.getSequence"),
        "{message}"
    );
    assert!(!gz.exists());
    run(&args(&[&one], &gz, &["CREATE_INDEX=false"])).expect("no index");
}

#[test]
fn a_key_the_header_lacks_fails_at_every_stringency() {
    let dir = scratch("missing");
    let input = plain(
        &dir,
        "nokey.vcf",
        &format!(
            "{}c1\t900\t.\tA\tC\t50\t.\tFOO=1\tGT:DP\t1/1:4\t0/1:3\n",
            header(CONTIGS, "", &["A", "B"])
        ),
    );
    let out = dir.join("out.vcf");
    for extra in [
        &[][..],
        &["VALIDATION_STRINGENCY=LENIENT"][..],
        &["VALIDATION_STRINGENCY=LENIENT", "MAX_RECORDS_IN_RAM=1"][..],
    ] {
        let message = failure(&args(&[&input, &input], &out, extra));
        assert!(
            message.contains("Key FOO found in VariantContext field INFO at c1:900"),
            "{extra:?}: {message}"
        );
    }
    assert!(!out.exists());
}

#[test]
fn header_lines_merge_as_htsjdk_merges_them() {
    let dir = scratch("merge");
    let one = plain(
        &dir,
        "one.vcf",
        &format!(
            "{}{}",
            header(
                CONTIGS,
                "##INFO=<ID=XA,Number=1,Type=Integer,Description=\"one\">\n##source=one\n",
                &["A", "B"]
            ),
            record("c1", 5, "x")
        ),
    );
    let two = plain(
        &dir,
        "two.vcf",
        &format!(
            "{}{}",
            header(
                CONTIGS,
                "##INFO=<ID=XA,Number=2,Type=Integer,Description=\"two\">\n##source=two\n",
                &["A", "B"]
            ),
            record("c1", 6, "y")
        ),
    );
    let out = dir.join("out.vcf");
    run(&args(&[&one, &two], &out, &[])).expect("merged");
    let text = text_of(&out);
    assert!(
        text.contains("##INFO=<ID=XA,Number=.,Type=Integer,Description=\"one\">\n"),
        "{text}"
    );
    assert!(text.contains("##source=one\n") && !text.contains("##source=two"));
    let flag = plain(
        &dir,
        "flag.vcf",
        &format!(
            "{}{}",
            header(
                CONTIGS,
                "##INFO=<ID=XA,Number=0,Type=Flag,Description=\"flag\">\n",
                &["A", "B"]
            ),
            record("c1", 6, "y")
        ),
    );
    let message = failure(&args(&[&one, &flag], &out, &[]));
    assert!(
        message.contains("Incompatible header types, collision between these two types:"),
        "{message}"
    );
}

#[test]
fn bad_options_and_outputs_are_refused_before_a_file_is_made() {
    let dir = scratch("refused");
    let input = plain(
        &dir,
        "in.vcf",
        &format!(
            "{}{}",
            header(CONTIGS, "", &["A", "B"]),
            record("c1", 5, "x")
        ),
    );
    let out = dir.join("out.vcf");
    let message = failure(&args(&[&input], &out, &["MAX_RECORDS_IN_RAM=0"]));
    assert!(message.contains("maxRecordsInRam must be > 0"), "{message}");
    assert!(!out.exists());
    // An OUTPUT that is the input is refused; the input stays whole.
    let before = text_of(&input);
    assert!(run(&args(&[&input], &input, &[])).is_err());
    assert_eq!(text_of(&input), before);
    // A missing BCF fails as a missing VCF does.
    let bcf = dir.join("in.bcf");
    assert!(!failure(&args(&[&bcf], &out, &[])).is_empty());
    assert!(!out.exists());
    // A failed run keeps an earlier OUTPUT.
    std::fs::write(&out, "earlier").expect("earlier");
    let two = plain(
        &dir,
        "two.vcf",
        &format!(
            "{}{}{}",
            header(CONTIGS, "", &["A", "B"]),
            record("c1", 5, "y"),
            record("c9", 5, "x")
        ),
    );
    assert!(run(&args(&[&two], &out, &[])).is_err());
    assert_eq!(text_of(&out), "earlier");
}

/// The transform of a chain on one VCF gives the staged run's records.
#[test]
fn the_chain_transform_equals_the_tool() {
    let dir = scratch("transform");
    let mut text = header(CONTIGS, "", &["B", "A"]);
    for i in 0..2500u32 {
        let contig = if i % 3 == 0 { "c2" } else { "c1" };
        text.push_str(&record(contig, 1 + (i * 7919) % 900, &format!("r{i}")));
    }
    let input = plain(&dir, "in.vcf", &text);
    let out = dir.join("out.vcf");
    run(&args(&[&input], &out, &["MAX_RECORDS_IN_RAM=100"])).expect("sorted");
    let inv = TOOL
        .parse(&[
            format!("I={}", input.display()),
            "MAX_RECORDS_IN_RAM=100".to_owned(),
            format!("TMP_DIR={}", dir.display()),
        ])
        .expect("parse");
    let build = variant_transform(&inv).expect("transform");
    let mut lines = VcfLines::open(&input).expect("open");
    let mut header = lines.take_header().expect("header");
    let mut transform = build(&mut header).expect("built");
    let after = transform.header(&header).expect("header after");
    assert_eq!(after.samples(), ["A", "B"]);
    let mut line = String::new();
    let mut batch = Vec::new();
    while lines.next_line(&mut line).expect("line") {
        batch.push(VcfLine::text(line.clone()));
        if batch.len() == 300 {
            transform.apply(&mut batch).expect("apply");
            assert!(batch.is_empty());
        }
    }
    transform.apply(&mut batch).expect("apply");
    let mut got = Vec::new();
    loop {
        let mut out = Vec::new();
        transform.finish(&mut out).expect("finish");
        if out.is_empty() {
            break;
        }
        assert!(out.len() <= FINISH_BATCH);
        got.extend(out.into_iter().map(|l| l.text));
    }
    assert_eq!(got, body(&out));
    let counters = transform.counters();
    assert_eq!((counters.records_in, counters.records_out), (2500, 2500));
    for refused in [
        vec![
            format!("I={}", input.display()),
            format!("I={}", input.display()),
        ],
        vec![format!("I={}", input.display()), "O=x.vcf".to_owned()],
        vec![
            format!("I={}", input.display()),
            "CREATE_INDEX=true".to_owned(),
        ],
    ] {
        let inv = TOOL.parse(&refused).expect("parse");
        assert!(variant_transform(&inv).is_err(), "{refused:?}");
    }
}

/// Runs of more than 8,192 records wait in a file and take
/// `parallelSort`'s order; runs merge ties to the earlier run.
#[test]
fn records_of_one_place_take_the_order_of_picards_runs() {
    let dir = scratch("runs");
    let temp = TempDir::new(Some(&dir), "sort-vcf");
    let header = VcfHeader::read(&mut header(CONTIGS, "", &["A", "B"]).as_bytes()).expect("h");
    let comparator = Comparator::of_header(&header);
    let (run, records) = (20_000usize, 50_000usize);
    let mut pushing = Pushing::new(
        VcfSorter::new(&temp, 7_000, 1),
        DirRef::Borrowed(&temp),
        comparator.clone(),
        run as i64,
    );
    pushing.parallelism = 19;
    let mut keys = Vec::new();
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    for i in 0..records {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        let (contig, pos) = (state % 2, 1 + (state >> 8) % 40);
        keys.push((contig as u32, pos as i32));
        let line = record(
            if contig == 0 { "c1" } else { "c2" },
            pos as u32,
            &format!("r{i}"),
        );
        pushing.push(0, line.trim_end()).expect("push");
    }
    let got: Vec<usize> = pushing
        .finish()
        .expect("finish")
        .map(|item| {
            item.expect("item").line.split('\t').nth(2).unwrap()[1..]
                .parse()
                .unwrap()
        })
        .collect();
    // Each run in parallelSort's order, then the runs merged ties-earlier.
    let mut expected: Vec<(u32, i32, usize, usize)> = Vec::new();
    for (r, chunk) in keys.chunks(run).enumerate() {
        let order =
            crate::java_parallel_sort::order(chunk, 19, |a, b| comparator.compare_keys(*a, *b));
        for (at, &i) in order.iter().enumerate() {
            let (c, s) = chunk[i as usize];
            expected.push((c, s, r * run + at, r * run + i as usize));
        }
    }
    expected.sort();
    let expected: Vec<usize> = expected.into_iter().map(|e| e.3).collect();
    assert_eq!(got, expected);
    drop(temp);
    let _ = std::fs::remove_dir_all(&dir);
}

/// Push `records` tied records through a `Pushing` with runs of `run`
/// records at `parallelism`; the record numbers in sorted order and the
/// most records held in memory at once.
fn push_tied(run: usize, records: usize, parallelism: usize) -> (Vec<usize>, Vec<usize>, usize) {
    let dir = scratch(&format!("direct-{run}-{parallelism}"));
    let temp = TempDir::new(Some(&dir), "sort-vcf");
    let header = VcfHeader::read(&mut header(CONTIGS, "", &["A", "B"]).as_bytes()).expect("h");
    let comparator = Comparator::of_header(&header);
    let mut pushing = Pushing::new(
        VcfSorter::new(&temp, 7_000, 1),
        DirRef::Borrowed(&temp),
        comparator.clone(),
        run as i64,
    );
    pushing.parallelism = parallelism;
    let mut keys = Vec::new();
    let mut most = 0;
    let mut state = 0x2545_f491_4f6c_dd1du64;
    for i in 0..records {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        let (contig, pos) = (state % 2, 1 + (state >> 8) % 40);
        keys.push((contig as u32, pos as i32));
        let line = record(
            if contig == 0 { "c1" } else { "c2" },
            pos as u32,
            &format!("r{i}"),
        );
        pushing.push(0, line.trim_end()).expect("push");
        most = most.max(pushing.held());
    }
    let got: Vec<usize> = pushing
        .finish()
        .expect("finish")
        .map(|item| {
            item.expect("item").line.split('\t').nth(2).unwrap()[1..]
                .parse()
                .unwrap()
        })
        .collect();
    let mut expected: Vec<(u32, i32, usize, usize)> = Vec::new();
    for (r, chunk) in keys.chunks(run).enumerate() {
        let order = crate::java_parallel_sort::order(chunk, parallelism, |a, b| {
            comparator.compare_keys(*a, *b)
        });
        for (at, &i) in order.iter().enumerate() {
            let (c, s) = chunk[i as usize];
            expected.push((c, s, r * run + at, r * run + i as usize));
        }
    }
    expected.sort();
    drop(temp);
    let _ = std::fs::remove_dir_all(&dir);
    (got, expected.into_iter().map(|e| e.3).collect(), most)
}

/// With one thread `parallelSort` is TimSort, so a run of 1,000,000
/// records holds none in memory and the order is Picard's.
#[test]
fn one_thread_holds_no_record_whatever_the_run() {
    let (got, expected, most) = push_tied(1_000_000, 30_000, 1);
    assert_eq!(got, expected);
    assert_eq!(most, 0);
}

/// Runs of at most 8,192 records hold none in memory at any thread count.
#[test]
fn short_runs_hold_no_record() {
    let (got, expected, most) = push_tied(5_000, 30_000, 19);
    assert_eq!(got, expected);
    assert_eq!(most, 0);
}

/// The tie key `Pushing` gives each of 20,000 records of one place, in
/// push order, at parallelism 4 in runs of `run`: the record's place in
/// the sorted output, since the ties are 0 to 19,999.
pub(crate) fn pushed_ties_of_one_place(run: usize) -> Vec<u64> {
    let dir = scratch(&format!("ties-{run}"));
    let temp = TempDir::new(Some(&dir), "sort-vcf");
    let header = VcfHeader::read(&mut header(CONTIGS, "", &["A", "B"]).as_bytes()).expect("h");
    let mut pushing = Pushing::new(
        VcfSorter::new(&temp, 7_000, 1),
        DirRef::Borrowed(&temp),
        Comparator::of_header(&header),
        run as i64,
    );
    pushing.parallelism = 4;
    for i in 0..20_000 {
        pushing
            .push(0, record("c1", 7, &format!("r{i}")).trim_end())
            .expect("push");
    }
    let mut ties = vec![0u64; 20_000];
    for (at, item) in pushing.finish().expect("finish").enumerate() {
        let item = item.expect("item");
        let i: usize = item.line.split('\t').nth(2).unwrap()[1..].parse().unwrap();
        ties[i] = at as u64;
    }
    drop(temp);
    let _ = std::fs::remove_dir_all(&dir);
    ties
}

/// FNV-1a over the ties as little-endian bytes.
pub(crate) fn fingerprint(ties: &[u64]) -> u64 {
    let mut hash = 0xcbf2_9ce4_8422_2325u64;
    for byte in ties.iter().flat_map(|t| t.to_le_bytes()) {
        hash = (hash ^ u64::from(byte)).wrapping_mul(0x0100_0000_01b3);
    }
    hash
}

/// The tie keys of 20,000 records of one place at parallelism 4: runs of
/// 8,000 keep push order, runs of 20,000 take `parallelSort`'s order.
/// `sorting_collection::tests` pins the same two fingerprints.
#[test]
fn pushed_ties_of_one_place_are_pinned() {
    let short = pushed_ties_of_one_place(8_000);
    assert!(short.iter().enumerate().all(|(i, t)| i as u64 == *t));
    assert_eq!(fingerprint(&short), 0x3329_1c75_e5db_baa5);
    let long = pushed_ties_of_one_place(20_000);
    assert_eq!(
        long.iter()
            .enumerate()
            .filter(|(i, t)| *i as u64 != **t)
            .count(),
        10_000
    );
    assert_eq!(fingerprint(&long), 0x8e48_8d9c_dd8d_c225);
}
