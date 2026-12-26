//! The registration rule of the full parity program plan: a tool in `TOOLS`
//! is complete only when every place that lists tools lists it. For each
//! registered tool the test asks for
//!
//! 1. a verb in `VERBS`;
//! 2. an argument list in `crates/core/tests/glossary.rs`, the test that
//!    checks every column the tool writes against the glossary, or a line in
//!    that file's `EXEMPT` table. [`glossary_tools`] reads the keys of
//!    `args()` and the first field of each `EXEMPT` line, so a name in a
//!    comment or in an argument value does not count;
//! 3. a concordance module that names it: `tests/concordance/test_<verb>.py`
//!    or `test_<picard_name_in_snake_case>.py`, or the module [`CONCORDANCE`]
//!    gives it, or a line in [`NO_PICARD_ORACLE`] with the reason;
//! 4. its name in `docs/cli.md`;
//! 5. a row of the README tool table that starts with its name.
//!
//! Every gap of every tool is reported in one failure, each with the edit
//! that closes it. A tool added to `TOOLS` alone fails with five lines.

use std::collections::BTreeSet;
use std::fs;
use std::path::{Path, PathBuf};

use bammetrics_cli::verbs;
use bammetrics_core::registry::{self, TOOLS};

/// Tools whose concordance module is named after a group of tools: the
/// tool, then the file under `tests/concordance`. A tool with a module
/// named after itself needs no line.
const CONCORDANCE: &[(&str, &str)] = &[
    ("CollectInsertSizeMetrics", "test_foundation.py"),
    ("CollectQualityYieldMetrics", "test_read_level.py"),
    ("QualityScoreDistribution", "test_read_level.py"),
    ("MeanQualityByCycle", "test_read_level.py"),
    ("CollectBaseDistributionByCycle", "test_read_level.py"),
    ("CollectDuplicateMetrics", "test_read_level.py"),
    ("AccumulateQualityYieldMetrics", "test_read_level.py"),
    ("CollectWgsMetrics", "test_wgs_metrics.py"),
    ("CollectRawWgsMetrics", "test_wgs_metrics.py"),
    (
        "CollectWgsMetricsWithNonZeroCoverage",
        "test_wgs_metrics.py",
    ),
    ("CollectTargetedPcrMetrics", "test_hs_metrics.py"),
    ("CollectRnaSeqMetrics", "test_rna_seq_metrics.py"),
    ("CollectVariantCallingMetrics", "test_variant_tools.py"),
    ("AccumulateVariantCallingMetrics", "test_variant_tools.py"),
    ("GenotypeConcordance", "test_variant_tools.py"),
    (
        "ConvertSequencingArtifactToOxoG",
        "test_sequencing_artifact.py",
    ),
    ("CollectOxoGMetrics", "test_oxog_metrics.py"),
    (
        "CollectJumpingLibraryMetrics",
        "test_jumping_library_metrics.py",
    ),
];

/// Tools Picard 3.5.0 has no program for, each with the test that stands in
/// for the concordance module.
const NO_PICARD_ORACLE: &[(&str, &str)] = &[
    (
        "CollectCoverageGaps",
        "not a Picard tool (docs/06); crates/core/tests/coverage_gaps.rs checks every gap \
         base against the PER_BASE_COVERAGE file of CollectHsMetrics, a concordant tool",
    ),
    (
        "CollectSexCheckMetrics",
        "not a Picard tool (docs/06); the unit tests of crates/core/src/sex_check.rs check \
         the thresholds and the rows, tests/python/test_clinical_checks.py the fixture row",
    ),
    (
        "CollectMtCopyNumberMetrics",
        "not a Picard tool (docs/06 section 6); tests/python/test_mt_copy_number.py checks the \
         planted copy numbers of tests/data/make_mt_bams.py exactly and the depths against \
         samtools depth",
    ),
    (
        "CollectAdapterContentMetrics",
        "not a Picard tool (docs/06 section 7); tests/python/test_adapter_content.py checks the \
         planted percentages of tests/data/make_adapter_bams.py exactly, and docs/06 section 7.5 \
         the by-cycle table against FastQC",
    ),
    (
        "CollectDuplicateByTileMetrics",
        "not a Picard tool (docs/06 section 8); tests/python/test_duplicate_by_tile.py checks \
         the planted counts of tests/data/make_tile_bams.py exactly and the ALL row against \
         the CollectDuplicateMetrics and MarkDuplicates totals",
    ),
    (
        "CollectTelomereMetrics",
        "not a Picard tool (docs/telomere.md); tests/python/test_telomere.py checks the planted \
         counts of tests/data/make_telomere_bams.py exactly and the length estimate against \
         TelSeq's formula computed in Python",
    ),
    (
        "CollectIndexDepthMetrics",
        "not a Picard tool (docs/06 section 10); crates/cli/tests/index_depth.rs and \
         tests/python/test_index_depth.py check the planted counts of \
         tests/data/make_index_depth_bams.py exactly, tests/concordance/test_index_depth.py \
         the counts against samtools idxstats",
    ),
    (
        "CollectFastqMetrics",
        "not a Picard tool (docs/07 wave W41); tests/concordance/test_fastq_metrics.py checks \
         tier A byte-equality of the four read-level collectors on a FASTQ chain against Picard \
         3.5.0, planted truth, preset fastq, and FastQC v0.13.0 cross-checks",
    ),
    (
        "CollectVariantQcMetrics",
        "not a Picard tool (docs/07 wave W42); tests/concordance/test_variant_qc.py checks \
         exact site, TSTV, IDD, and PSC count equality against bcftools stats 1.25",
    ),
    (
        "CollectStratifiedConcordanceMetrics",
        "not a Picard tool (docs/07 wave W42); tests/concordance/test_stratified_concordance.py \
         checks planted truth, Tan et al. (2015) indel left-alignment, size-bin stratification, \
         and confident-region filtering",
    ),
    (
        "CollectIdentityMetrics",
        "not a Picard tool (docs/07 wave W43); tests/concordance/test_identity_contamination.py \
         checks embedded GRCh37/GRCh38 site sets, SiteCounts sketch round-trip, and same-sample vs \
         unrelated IBS0/IBS2/LOD discrimination",
    ),
    (
        "CollectContaminationMetrics",
        "not a Picard tool (docs/07 wave W43); tests/concordance/test_identity_contamination.py \
         checks real samtools view -s BAM mixes at 0, 1, 2, 5, and 10 percent within 0.005 at 30x \
         and STATUS=INCOMPLETE below 5,000 covered sites",
    ),
    (
        "CollectRelatednessMetrics",
        "not a Picard tool (docs/07 wave W44); tests/concordance/test_relatedness_fragment.py \
         checks explicit-path-only enforcement (directories refused) and KING-robust relatedness \
         across planted self, parent-offspring, full-sib, and unrelated sketches",
    ),
    (
        "CollectFragmentMetrics",
        "not a Picard tool (docs/07 wave W44); tests/concordance/test_relatedness_fragment.py \
         checks exact FR histogram parity with CollectInsertSizeMetrics (tier A by reuse), \
         planted short/mononucleosome/dinucleosome ratios, and 5-prime 4-mer end-motif entropy",
    ),
];

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// The texts and the directory the rule reads. `glossary` holds the tools
/// the glossary test runs or exempts.
struct Sources {
    glossary: BTreeSet<String>,
    cli_doc: String,
    readme: String,
    concordance: PathBuf,
}

impl Sources {
    fn read() -> Self {
        let text = |path: &str| {
            fs::read_to_string(root().join(path)).unwrap_or_else(|e| panic!("{path}: {e}"))
        };
        Self {
            glossary: glossary_tools(&text("crates/core/tests/glossary.rs")),
            cli_doc: text("docs/cli.md"),
            readme: text("README.md"),
            concordance: root().join("tests/concordance"),
        }
    }
}

/// `source` from the first `start` to the first `end` after it, empty
/// without `start`.
fn section<'a>(source: &'a str, start: &str, end: &str) -> &'a str {
    let Some(at) = source.find(start) else {
        return "";
    };
    let rest = &source[at..];
    &rest[..rest.find(end).unwrap_or(rest.len())]
}

/// The string literals of `code` that open a tuple or a function call: each
/// follows `(` and is followed by `,`, as in `("CollectX", vec![])` and
/// `args.insert("CollectX", ...)`. A macro's first argument
/// (`format!("S={}", path)`) is not one. Lines that start with `//` are
/// skipped.
fn leading_literals(code: &str) -> Vec<String> {
    let code: Vec<&str> = code
        .lines()
        .filter(|line| !line.trim_start().starts_with("//"))
        .collect();
    let code = code.join("\n");
    let mut found = Vec::new();
    let mut rest = code.as_str();
    while let Some(open) = rest.find('"') {
        let opens = rest[..open]
            .trim_end()
            .strip_suffix('(')
            .is_some_and(|before| !before.ends_with('!'));
        let body = &rest[open + 1..];
        let mut escaped = false;
        let close = body.char_indices().find(|&(_, c)| {
            let ends = c == '"' && !escaped;
            escaped = c == '\\' && !escaped;
            ends
        });
        let Some((close, _)) = close else {
            break;
        };
        rest = &body[close + 1..];
        if opens && rest.trim_start().starts_with(',') {
            found.push(body[..close].to_owned());
        }
    }
    found
}

/// The tools the glossary test (`crates/core/tests/glossary.rs`) covers:
/// the keys of its `args()` map and the tools of its `EXEMPT` table.
fn glossary_tools(source: &str) -> BTreeSet<String> {
    let args = section(source, "fn args(", "\n}\n");
    let exempt = section(source, "const EXEMPT", "];");
    leading_literals(args)
        .into_iter()
        .chain(leading_literals(exempt))
        .collect()
}

fn is_word(c: char) -> bool {
    c.is_ascii_alphanumeric() || c == '_'
}

/// Whether `text` holds `name` as a whole word, so `CollectWgsMetrics` is
/// not found inside `CollectWgsMetricsWithNonZeroCoverage`.
fn names(text: &str, name: &str) -> bool {
    text.match_indices(name).any(|(at, _)| {
        let before = text[..at].chars().next_back();
        let after = text[at + name.len()..].chars().next();
        !before.is_some_and(is_word) && !after.is_some_and(is_word)
    })
}

/// Whether a table row of the README starts with `name`.
fn has_readme_row(readme: &str, name: &str) -> bool {
    readme.lines().any(|line| {
        line.strip_prefix("| ")
            .and_then(|rest| rest.strip_prefix(name))
            .is_some_and(|rest| !rest.chars().next().is_some_and(is_word))
    })
}

/// The concordance module files a tool may be named in: the one
/// [`CONCORDANCE`] gives it, else the two named after it.
fn modules(name: &str, verb: Option<&str>) -> Vec<String> {
    if let Some((_, module)) = CONCORDANCE.iter().find(|(tool, _)| *tool == name) {
        return vec![(*module).to_owned()];
    }
    let mut files = vec![format!("test_{}.py", registry::snake_case(name))];
    if let Some(verb) = verb {
        files.insert(0, format!("test_{}.py", verb.replace('-', "_")));
    }
    files
}

/// What is missing for the tool `name`, one line per gap.
fn gaps(name: &str, sources: &Sources) -> Vec<String> {
    let mut gaps = Vec::new();
    let verb = verbs::for_class(name).map(|v| v.name);
    if verb.is_none() {
        gaps.push(format!(
            "{name}: no verb; add verb(\"...\", \"{name}\", Files::Single) to VERBS in \
             crates/cli/src/verbs.rs"
        ));
    }
    if !sources.glossary.contains(name) {
        gaps.push(format!(
            "{name}: no glossary argument list; add one to args() in \
             crates/core/tests/glossary.rs, or a line with the reason to its EXEMPT table"
        ));
    }
    let oracle = NO_PICARD_ORACLE.iter().any(|(tool, _)| *tool == name);
    let modules = modules(name, verb);
    let covered = modules.iter().any(|file| {
        fs::read_to_string(sources.concordance.join(file)).is_ok_and(|text| names(&text, name))
    });
    if !oracle && !covered {
        gaps.push(format!(
            "{name}: no concordance module names it; write tests/concordance/{}, or add a \
             line to CONCORDANCE or NO_PICARD_ORACLE in crates/cli/tests/registration.rs",
            modules[0]
        ));
    }
    if !names(&sources.cli_doc, name) {
        gaps.push(format!("{name}: docs/cli.md does not mention it"));
    }
    if !has_readme_row(&sources.readme, name) {
        gaps.push(format!(
            "{name}: no row of the README tool table starts with it"
        ));
    }
    gaps
}

#[test]
fn every_registered_tool_is_registered_everywhere() {
    let sources = Sources::read();
    let gaps: Vec<String> = TOOLS
        .iter()
        .flat_map(|tool| gaps(tool.name, &sources))
        .collect();
    assert!(
        gaps.is_empty(),
        "{} registration gaps:\n{}",
        gaps.len(),
        gaps.join("\n")
    );
    assert!(TOOLS.len() >= 32, "{} tools registered", TOOLS.len());
}

#[test]
fn the_exception_tables_name_registered_tools_once_with_a_reason() {
    for (tool, module) in CONCORDANCE {
        assert!(registry::find(tool).is_some(), "CONCORDANCE: {tool}");
        assert!(
            root().join("tests/concordance").join(module).is_file(),
            "CONCORDANCE: {tool}: no file {module}"
        );
        assert!(
            !NO_PICARD_ORACLE.iter().any(|(name, _)| name == tool),
            "{tool} is in both tables"
        );
    }
    for (tool, reason) in NO_PICARD_ORACLE {
        assert!(registry::find(tool).is_some(), "NO_PICARD_ORACLE: {tool}");
        assert!(reason.len() >= 40, "NO_PICARD_ORACLE: {tool}: say why");
    }
    for table in [CONCORDANCE, NO_PICARD_ORACLE] {
        for (i, (tool, _)) in table.iter().enumerate() {
            assert!(
                !table[..i].iter().any(|(name, _)| name == tool),
                "{tool} is listed twice"
            );
        }
    }
}

#[test]
fn a_tool_registered_nowhere_else_has_five_gaps() {
    let found = gaps("CollectNewThingMetrics", &Sources::read());
    let expected = [
        "no verb",
        "no glossary argument list",
        "no concordance module names it; write tests/concordance/test_collect_new_thing_metrics.py",
        "docs/cli.md does not mention it",
        "no row of the README tool table starts with it",
    ];
    assert_eq!(found.len(), expected.len(), "{found:?}");
    for (gap, start) in found.iter().zip(expected) {
        assert!(
            gap.starts_with(&format!("CollectNewThingMetrics: {start}")),
            "{gap}"
        );
    }
}

#[test]
fn each_surface_is_checked_on_its_own() {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("registration");
    fs::create_dir_all(&dir).expect("work directory");
    // `wgs` is the verb of CollectWgsMetrics, whose module CONCORDANCE names.
    fs::write(
        dir.join("test_wgs_metrics.py"),
        "TOOL = 'CollectWgsMetricsWithNonZeroCoverage'\n",
    )
    .expect("module");
    let sources = Sources {
        glossary: glossary_tools("fn args() {\n(\"CollectWgsMetrics\", vec![]),\n}\n"),
        cli_doc: "`wgs` runs CollectWgsMetricsWithNonZeroCoverage.".to_owned(),
        readme: "| CollectWgsMetricsWithNonZeroCoverage | | |\n\
                 The table above lists CollectWgsMetrics.\n"
            .to_owned(),
        concordance: dir.clone(),
    };
    let found = gaps("CollectWgsMetrics", &sources);
    assert_eq!(found.len(), 3, "{found:?}");
    assert!(found[0].contains("no concordance module names it"));
    assert!(found[1].contains("docs/cli.md"));
    assert!(found[2].contains("README"));

    fs::write(
        dir.join("test_wgs_metrics.py"),
        "TOOLS = ['CollectWgsMetrics']\n",
    )
    .expect("module");
    let sources = Sources {
        cli_doc: "`wgs` runs CollectWgsMetrics.".to_owned(),
        readme: "| CollectWgsMetrics (`INTERVALS`) | | `collect_wgs_metrics()` |\n".to_owned(),
        ..sources
    };
    assert_eq!(gaps("CollectWgsMetrics", &sources), Vec::<String>::new());
    fs::remove_dir_all(&dir).expect("remove the work directory");
}

#[test]
fn the_glossary_surface_is_an_args_key_or_an_exempt_line() {
    let source = r#"
//! A tool added to `TOOLS` needs an entry: ("InADocComment", vec![]).
const CALLS: &str = "a \"quoted\" word";
const NOTE: (&str, &str) = ("OutsideBoth", "a tuple that is neither table");
const EXEMPT: &[(&str, &str)] = &[
    // ("ExemptInAComment", "a comment line"),
    ("ExemptTool", "no committed fixture drives it"),
    (
        "ExemptOnItsOwnLine",
        "the reason, which names \"ReasonTool\", is not a tool",
    ),
];
fn args(dir: &Path) -> BTreeMap<&'static str, Vec<String>> {
    for (tool, extra) in [
        ("OneLine", vec![]),
        (
            "SplitTuple",
            vec![reference.clone(), "PROGRAM=AsAValue".to_owned()],
        ),
        ("WithAMacro", vec![format!("MacroArgument={}", dir.display())]),
    ] {
        args.insert(tool, list);
    }
    // The fixture has no @RG line, which ("InAComment", ...) refuses.
    args.insert("Inserted", vec![bam.clone()]);
    args.insert(
        "InsertedSplit",
        vec![format!("I={DATA}/a.bam"), out("AsAnArgument")],
    );
    args
}
fn files() {
    covered.insert("AfterArgs", vec![]);
}
"#;
    let found: Vec<String> = glossary_tools(source).into_iter().collect();
    assert_eq!(
        found,
        [
            "ExemptOnItsOwnLine",
            "ExemptTool",
            "Inserted",
            "InsertedSplit",
            "OneLine",
            "SplitTuple",
            "WithAMacro"
        ]
    );
    assert!(glossary_tools("no tables here").is_empty());

    let real = Sources::read().glossary;
    for tool in TOOLS {
        assert!(real.contains(tool.name), "{}", tool.name);
    }
    for name in &real {
        assert!(registry::find(name).is_some(), "{name} is not a tool");
    }
}

#[test]
fn whole_words_only() {
    assert!(names("TOOL = \"MarkDuplicates\"", "MarkDuplicates"));
    assert!(names("MarkDuplicates", "MarkDuplicates"));
    assert!(!names("MarkDuplicatesWithMateCigar", "MarkDuplicates"));
    assert!(!names("SimpleMarkDuplicates", "MarkDuplicates"));
    assert!(!names("mark_duplicates", "MarkDuplicates"));
    assert!(has_readme_row(
        "| MarkDuplicates (writes) | | |",
        "MarkDuplicates"
    ));
    assert!(!has_readme_row(
        "| MarkDuplicatesWithMateCigar | | |",
        "MarkDuplicates"
    ));
    assert!(!has_readme_row(
        "| run | MarkDuplicates | 1 s |",
        "MarkDuplicates"
    ));
}

/// The program names of `picard -h` for Picard 3.5.0, as
/// `tests/concordance/picard_programs.py --write` committed them; `make
/// concordance` runs the script without `--write` and fails when the
/// installed `picard` lists another set.
fn picard_3_5_0_programs() -> Vec<String> {
    let path = root().join("tests/data/picard_3_5_0_programs.txt");
    fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("{}: {e}", path.display()))
        .lines()
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .map(str::to_owned)
        .collect()
}

#[test]
fn all_121_picard_3_5_0_tools_are_registered() {
    let picard = picard_3_5_0_programs();
    assert_eq!(picard.len(), 121, "tests/data/picard_3_5_0_programs.txt");
    let registered: BTreeSet<&str> = TOOLS.iter().map(|t| t.name).collect();
    let missing: Vec<&str> = picard
        .iter()
        .map(String::as_str)
        .filter(|name| !registered.contains(name))
        .collect();
    assert!(
        missing.is_empty(),
        "Picard 3.5.0 programs not in TOOLS: {missing:?}"
    );
    let beyond_picard: Vec<&str> = registered
        .iter()
        .copied()
        .filter(|name| !picard.iter().any(|p| p == name))
        .collect();
    assert_eq!(beyond_picard.len(), 15, "{beyond_picard:?}");
    let tier_e: Vec<String> = readme_tiers(&Sources::read().readme)
        .into_iter()
        .filter(|(name, tier)| tier == "E" && name != "doctor")
        .map(|(name, _)| name)
        .collect();
    let mut tier_e: Vec<&str> = tier_e.iter().map(String::as_str).collect();
    tier_e.sort_unstable();
    assert_eq!(
        tier_e, beyond_picard,
        "the README's tier E rows are the TOOLS that are not Picard 3.5.0 programs"
    );
}

/// The cells of a Markdown table row, split at each `|` not escaped as `\|`.
fn cells(row: &str) -> Vec<String> {
    let mut cells = vec![String::new()];
    let mut escaped = false;
    for c in row.trim().chars() {
        if c == '|' && !escaped {
            cells.push(String::new());
        } else if let Some(cell) = cells.last_mut() {
            cell.push(c);
        }
        escaped = c == '\\';
    }
    let inner = cells.len().saturating_sub(1).max(1);
    cells[1..inner]
        .iter()
        .map(|c| c.trim().to_owned())
        .collect()
}

/// The (name, tier) of each row of the README tool table that has a tier;
/// the name is the first cell up to ` (`.
fn readme_tiers(readme: &str) -> Vec<(String, String)> {
    let rows = readme
        .lines()
        .skip_while(|line| !line.starts_with("| Tool | Wave | Tier |"))
        .skip(2)
        .take_while(|line| line.starts_with('|'));
    let mut tiers = Vec::new();
    for row in rows {
        let cells = cells(row);
        assert_eq!(
            cells.len(),
            6,
            "README tool table row with {} cells: {row}",
            cells.len()
        );
        if cells[2].is_empty() {
            continue;
        }
        let name = cells[0].split(" (").next().unwrap_or_default().to_owned();
        tiers.push((name, cells[2].clone()));
    }
    tiers
}

#[test]
fn readme_tier_counts_match_the_table() {
    let text = |path: &str| {
        fs::read_to_string(root().join(path)).unwrap_or_else(|e| panic!("{path}: {e}"))
    };
    let readme = text("README.md");
    let tiers = readme_tiers(&readme);
    for tool in TOOLS {
        let rows = tiers.iter().filter(|(name, _)| name == tool.name).count();
        assert_eq!(rows, 1, "{}: {rows} README rows with a tier", tool.name);
    }
    let extra: Vec<&str> = tiers
        .iter()
        .map(|(name, _)| name.as_str())
        .filter(|name| !TOOLS.iter().any(|t| t.name == *name))
        .collect();
    assert_eq!(extra, ["doctor"], "tiered README rows outside TOOLS");
    let count = |tier: &str| tiers.iter().filter(|(_, t)| t == tier).count();
    let [a, b, c, d, e] = ["A", "B", "C", "D", "E"].map(count);
    assert_eq!(a + b + c + d + e, tiers.len(), "a tier outside A to E");
    assert_eq!(a + b + c + d, 121, "Picard tools in tiers A to D");
    let summary = format!(
        "Tier counts of the table above: {a} A, {b} B, {c} C, {d} D, {e} E \
         ({} registry tools and `doctor`)",
        e - 1
    );
    assert!(
        readme.contains(&summary),
        "README.md: the summary line must read `{summary}`"
    );
    let known = text("KNOWN_DIFFERENCES.md");
    let registry = TOOLS.len();
    for line in [
        format!("| A | {a} |"),
        format!("| B | {b} |"),
        format!("| C | {c} |"),
        format!("| D | {d} |"),
        format!("| E | {} |", e - 1),
        format!("| **Total** | **{registry}** |"),
    ] {
        assert!(
            known.contains(&line),
            "KNOWN_DIFFERENCES.md: no line `{line}`"
        );
    }
    let status = format!(
        "across {registry} registry tools: {a} tier A, {b} tier B, {c} tier C, \
         {d} tier D (`best effort`), {} tier E",
        e - 1
    );
    assert!(
        text("docs/parity_status.md").contains(&status),
        "docs/parity_status.md: no `{status}`"
    );
}

#[test]
fn readme_cells_split_at_unescaped_bars() {
    assert_eq!(cells("| a \\| b | B |  |"), ["a \\| b", "B", ""]);
}
