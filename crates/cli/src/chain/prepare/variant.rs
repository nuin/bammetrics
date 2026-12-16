//! The steps of a chain whose source is a VCF (wave W16, docs/chaining.md
//! section 33): the stream holds VCF records, so its steps are `write`
//! (a VCF, plain or block-compressed by its name) and the taps of
//! [`stage::variant`] (`variant-calling`, `genotype-concordance`). A step
//! of the other kind is refused before the first read, naming the
//! stream's kind, and so is a variant tap on a stream of alignments.

use std::path::PathBuf;

use bammetrics_core::split_vcfs;
use bammetrics_core::stage::{self, Kind};
use bammetrics_core::vcf_writer::VcfOptions;

use super::{
    COMPRESSION_LEVEL, Context, Draft, INDEX, MD5, OUTPUT_FORMAT, Planned, PlannedFile, Position,
    Role, check_types, prefix_under, step_formats,
};
use crate::error::VerbError;
use crate::format;
use crate::grammar::Key;
use crate::qc::with_suffix;
use crate::verbs::Verb;

/// The kind of a VCF a `write` step writes.
pub const KIND: &str = "vcf";
/// The kind of the reject VCF of a `liftover-vcf` step.
pub const REJECT_KIND: &str = "reject";

/// True for a verb whose tool is a tap of a variant stream.
pub(crate) fn is_tap(verb: &Verb) -> bool {
    stage::variant::tap_of(verb.tool()).is_some()
}

/// The role of a verb on a variant stream: a tap, a transform
/// (`make-sites-only-vcf`, `filter-vcf`) or a split (`split-vcfs`); `None` for a verb
/// that is no step of one.
pub(super) fn role_of(verb: &Verb) -> Option<Role> {
    let tool = verb.tool();
    if is_tap(verb) {
        Some(Role::Tap)
    } else if stage::variant::transform_label(tool).is_some() {
        Some(Role::Transform)
    } else if stage::variant::is_split(tool) {
        Some(Role::Split)
    } else {
        None
    }
}

/// The refusal of `--keep` on a step of a variant stream, named `place`.
pub(super) fn keep_refusal(place: &str) -> VerbError {
    super::usage(format!(
        "{place}: --keep writes the stream a transform leaves as a BAM, and this stream holds \
         VCF records"
    ))
    .from("--keep")
    .hint("write PATH.vcf.gz after the step writes its records as a VCF")
}

/// The Picard arguments of a variant step: the stream as `INPUT`, then
/// the step's own, parsed and checked as the tool parses them.
fn step_invocation(
    cx: &Context,
    draft: &mut Draft,
    verb: &'static Verb,
    named: &[String],
) -> Result<(Vec<String>, bammetrics_core::registry::Invocation), VerbError> {
    verb.check_one_spelling(&draft.parsed, &draft.flags)
        .map_err(|e| draft.error(e))?;
    check_types(draft)?;
    draft.parsed.positional.insert(0, cx.source.to_owned());
    let picard = verb
        .picard_arguments(&draft.parsed, &draft.flags)
        .map_err(|e| draft.error(e))?;
    let (input, own) = picard.split_first().expect("the source is the first input");
    let mut argv = vec![input.clone()];
    argv.extend(named.iter().cloned());
    argv.extend(own.iter().cloned());
    verb.check_inputs(&draft.parsed, &argv)
        .map_err(|e| draft.error(e))?;
    let mut inv = verb
        .tool()
        .parse(&with_tmp_dir(verb.tool(), &argv, cx.tmp_dir))
        .map_err(|e| draft.core(verb, &e))?;
    inv.threads = cx.threads;
    Ok((argv, inv))
}

/// `argv` with `TMP_DIR` set to the chain's `--tmp-dir` for a tool that
/// spills (`sort-vcf`), unless the step names its own, as
/// `stage::materialize` does for a materialized step. The planned argv
/// keeps no `TMP_DIR`, so the manifest keys of a run do not depend on it.
pub(in crate::chain) fn with_tmp_dir(
    tool: &'static bammetrics_core::registry::Tool,
    argv: &[String],
    tmp_dir: Option<&std::path::Path>,
) -> Vec<String> {
    let mut argv = argv.to_vec();
    let spills = tool
        .option("TMP_DIR")
        .is_some_and(|opt| opt.kind == bammetrics_core::registry::Kind::Value);
    if let (true, Some(dir)) = (spills, tmp_dir)
        && !argv.iter().any(|arg| arg.starts_with("TMP_DIR="))
    {
        argv.push(format!("TMP_DIR={}", dir.display()));
    }
    argv
}

/// A transform of a variant stream (`make-sites-only-vcf`): it writes no
/// file but `liftover-vcf`'s `REJECT`; the stream it leaves goes on to the
/// steps after it.
pub(super) fn transform_step(
    cx: &Context,
    mut draft: Draft,
    verb: &'static Verb,
    position: Position,
) -> Result<(Planned, bool), VerbError> {
    let tool = verb.tool();
    let refusal =
        stage::variant::transform_row(tool).and_then(|row| stringency_refusal(row, cx.stringency));
    if let Some(refusal) = refusal {
        return Err(draft.usage(refusal).hint(format!(
            "run it on its own: bammetrics {} IN.vcf --validation-stringency LENIENT -o OUT.vcf.gz",
            verb.name
        )));
    }
    let (argv, inv) = step_invocation(cx, &mut draft, verb, &[])?;
    if tool.name == bammetrics_core::liftover_vcf::TOOL.name
        && inv.get("REFERENCE_SEQUENCE").is_none()
    {
        // The target is not the chain's reference: the chain's -R is never
        // taken for it, and in the short form the last step's -R is the
        // chain's.
        return Err(draft
            .usage("the target reference is the step's own --reference-sequence FASTA")
            .hint(
                "give it after + liftover-vcf: bammetrics chain IN.vcf -o OUT.vcf.gz + \
                 liftover-vcf --chain C --reject R.vcf --reference-sequence FASTA",
            ));
    }
    stage::variant::VariantStep::tool_transform(tool, &inv).map_err(|e| draft.core(verb, &e))?;
    let files = if tool.name == bammetrics_core::liftover_vcf::TOOL.name {
        bammetrics_core::liftover_vcf::step_files(&inv)
            .map_err(|e| draft.core(verb, &e))?
            .into_iter()
            .map(|path| PlannedFile {
                path,
                kind: REJECT_KIND,
            })
            .collect()
    } else {
        Vec::new()
    };
    let planned = Planned {
        number: draft.number,
        verb: verb.name,
        tool: Some(tool),
        role: Role::Transform,
        label: draft.label.clone(),
        reads: position.reads,
        leaves: position.leaves,
        segment: position.segment,
        files,
        late_prefix: None,
        stdout: false,
        command: Some(inv.command),
        argv,
        output: None,
        notes: inv.notes,
        formats: Vec::new(),
        write: None,
        vcf: None,
        inputs: inv.inputs,
    };
    Ok((planned, false))
}

/// The refusal of an index on a stream `liftover-vcf --disable-sort`
/// leaves unsorted: the index writer fails on the first record out of
/// order, after the whole read. `sort-vcf` sorts the stream again.
pub(super) fn refuse_index_on_unsorted(steps: &[Planned]) -> Result<(), VerbError> {
    let mut unsorted: std::collections::HashMap<&str, bool> = std::collections::HashMap::new();
    for step in steps {
        let reads = unsorted.get(step.reads.as_str()).copied().unwrap_or(false);
        let tool = step.tool.map(|tool| tool.name);
        if let Some(leaves) = &step.leaves {
            let state = if tool == Some(bammetrics_core::liftover_vcf::TOOL.name) {
                disable_sort(step)
            } else if tool == Some(bammetrics_core::sort_vcf::TOOL.name) {
                false
            } else {
                reads
            };
            unsorted.insert(leaves.as_str(), state);
        }
        if reads && let Some(index) = step.files.iter().find(|file| file.kind == "index") {
            return Err(super::usage(format!(
                "{}: {} is an index, and liftover-vcf --disable-sort leaves the records \
                 unsorted",
                step.label,
                index.path.display()
            ))
            .hint("drop --disable-sort, or put + sort-vcf after liftover-vcf")
            .hint("or write a VCF with no index: write OUT.vcf.gz without --index"));
        }
    }
    Ok(())
}

/// `DISABLE_SORT=true` on the step, as the tool and the planner read it.
fn disable_sort(step: &Planned) -> bool {
    step.argv
        .iter()
        .rev()
        .find_map(|arg| arg.strip_prefix("DISABLE_SORT="))
        .is_some_and(|value| value.eq_ignore_ascii_case("true"))
}

/// The refusal of the transform of `row` under the chain's `stringency`:
/// a tool that writes a key the header lacks under a stringency other than
/// `STRICT` (Picard's MakeSitesOnlyVcf) cannot be followed by the write
/// step and split-vcfs, which check every key as SplitVcfs does.
fn stringency_refusal(
    row: &stage::variant::VariantTransformRow,
    stringency: bammetrics_core::sam_text::Stringency,
) -> Option<String> {
    (row.strict_only && stringency != bammetrics_core::sam_text::Stringency::Strict).then(|| {
        format!(
            "{} writes keys the header lacks under --validation-stringency other than STRICT, \
             and the steps after it check every key",
            row.tool
        )
    })
}

/// A split of a variant stream (`split-vcfs`): its two VCFs are the step's
/// `--snp-output` and `--indel-output`, else `PREFIX.snp.vcf.gz` and
/// `PREFIX.indel.vcf.gz` under the step's `-o` or the chain's prefix.
pub(super) fn split_step(
    cx: &Context,
    mut draft: Draft,
    verb: &'static Verb,
    position: Position,
) -> Result<(Planned, bool), VerbError> {
    let tool = verb.tool();
    let own_output = draft.parsed.last(Key::Output).map(|g| g.values[0].clone());
    let (prefix, uses_prefix) = match own_output.as_deref() {
        Some("-") => {
            return Err(draft
                .usage("standard output takes one file; this step writes several")
                .hint("give the step -o PREFIX"));
        }
        Some(path) => (prefix_under(path, cx.source).0, false),
        None => (cx.base(&position.reads), true),
    };
    let given = |key: &'static str| draft.parsed.given.iter().any(|g| g.key == Key::Picard(key));
    let mut named = Vec::new();
    let mut takes_prefix = false;
    for (option, extension) in
        bammetrics_core::multiple_metrics::file_extensions(tool.name).unwrap_or_default()
    {
        if !given(option) {
            named.push(format!(
                "{option}={}",
                with_suffix(&prefix, extension).display()
            ));
            takes_prefix = true;
        }
    }
    let (mut argv, inv) = step_invocation(cx, &mut draft, verb, &named)?;
    argv.retain(|arg| !arg.starts_with("OUTPUT=") && !arg.starts_with("O="));
    stage::variant::VariantStep::tool_split(tool, &inv).map_err(|e| draft.core(verb, &e))?;
    let options = split_vcfs::Options::from_invocation(&inv).map_err(|e| draft.core(verb, &e))?;
    let notes = inv.notes;
    let mut files = Vec::new();
    for (option, path) in [
        ("SNP_OUTPUT", &options.snp_output),
        ("INDEL_OUTPUT", &options.indel_output),
    ] {
        let vcf = options
            .writer
            .for_output(option, path)
            .map_err(|e| draft.core(verb, &e))?;
        for file in vcf.files(path) {
            let kind = if file == *path {
                KIND
            } else if file == bammetrics_core::vcf_writer::index_path(path) {
                "index"
            } else {
                "md5"
            };
            files.push(PlannedFile { path: file, kind });
        }
    }
    let planned = Planned {
        number: draft.number,
        verb: verb.name,
        tool: Some(tool),
        role: Role::Split,
        label: draft.label.clone(),
        reads: position.reads,
        leaves: None,
        segment: position.segment,
        files,
        late_prefix: None,
        stdout: false,
        command: Some(inv.command),
        argv,
        output: None,
        notes,
        formats: Vec::new(),
        write: None,
        vcf: None,
        inputs: inv.inputs,
    };
    Ok((planned, uses_prefix && takes_prefix))
}

/// The words for what a stream of `kind` holds.
fn holds(kind: Kind) -> &'static str {
    match kind {
        Kind::Alignments => "alignments (the source is a BAM, CRAM or SAM file)",
        Kind::Variants => "VCF records (the source is a VCF)",
    }
}

/// The refusal of `verb` as a step on a stream of `kind`: a step reads
/// one kind of record, and a chain hands on one kind.
pub(super) fn refusal(verb: &Verb, place: &str, kind: Kind) -> VerbError {
    if verb.class == bammetrics_core::make_vcf_sample_name_map::TOOL.name
        || verb.class == bammetrics_core::gather_vcfs::TOOL.name
        || verb.class == bammetrics_core::merge_vcfs::TOOL.name
        || verb.class == bammetrics_core::combine_genotyping_array_vcfs::TOOL.name
        || verb.class == bammetrics_core::vcf_format_converter::TOOL.name
    {
        return super::not_a_step(verb, place);
    }
    if kind == Kind::Variants && verb.class == bammetrics_core::check_fingerprint::TOOL.name {
        return super::usage(format!(
            "{place}: CheckFingerprint reads a BAM stream; on a VCF it queries an index: it \
             cannot be a step of this chain"
        ))
        .hint("run it on its own: bammetrics check-fingerprint calls.vcf --genotypes G -H MAP");
    }
    if kind == Kind::Variants
        && (verb.class == bammetrics_core::crosscheck_fingerprints::TOOL.name
            || verb.class == bammetrics_core::crosscheck_read_group_fingerprints::TOOL.name
            || verb.class == bammetrics_core::calculate_fingerprint_metrics::TOOL.name)
    {
        return super::usage(format!(
            "{place}: {} reads a BAM stream in a chain; run it on its own for a VCF INPUT",
            verb.name
        ))
        .hint(format!(
            "run it on its own: bammetrics {} calls.vcf -H MAP",
            verb.name
        ));
    }
    if kind == Kind::Variants
        && (verb.class == bammetrics_core::extract_fingerprint::TOOL.name
            || verb.class == bammetrics_core::extract_fingerprint::IDENTIFY.name)
    {
        return super::usage(format!(
            "{place}: {} reads a BAM stream in a chain: a VCF stream holds no reads",
            verb.name
        ))
        .hint(format!(
            "run it on a BAM: bammetrics {} in.bam -o out.vcf -H MAP -R REF",
            verb.name
        ));
    }
    if kind == Kind::Variants && !super::is_step(verb) {
        return super::usage(format!(
            "{place}: {} reads a {} file of its own: it cannot be a step; a VCF stream takes \
             write, the taps variant-calling, genotype-concordance and \
             find-mendelian-violations, the transforms \
             make-sites-only-vcf, rename-sample-in-vcf, update-vcf-sequence-dictionary, \
             filter-vcf, fix-vcf-header, sort-vcf, liftover-vcf and merge-ped-into-vcf, and the split \
             split-vcfs",
            verb.class, verb.input
        ))
        .hint(format!(
            "run it on its own: bammetrics {} --help",
            verb.name
        ));
    }
    let reads = if role_of(verb).is_some() {
        "VCF records"
    } else {
        "alignments"
    };
    let error = super::usage(format!(
        "{place}: {} reads {reads}, and this chain's stream holds {}: it cannot be a step of \
         this chain",
        verb.class,
        holds(kind)
    ));
    match kind {
        Kind::Variants => error.hint(
            "on a VCF stream: write [PATH] writes a VCF; make-sites-only-vcf, \
             rename-sample-in-vcf, update-vcf-sequence-dictionary, filter-vcf, fix-vcf-header, \
             sort-vcf, liftover-vcf and merge-ped-into-vcf are transforms, split-vcfs a split, \
             variant-calling, \
             genotype-concordance and find-mendelian-violations are taps",
        ),
        Kind::Alignments => error.hint(format!(
            "give the chain a VCF source: bammetrics chain calls.vcf.gz {} ...",
            verb.name
        )),
    }
}

/// The refusal of the qc step on a variant stream.
pub(super) fn qc_refusal(draft: &Draft) -> VerbError {
    draft
        .usage(format!(
            "qc reads the metrics of the taps of a BAM, and this chain's stream holds {}",
            holds(Kind::Variants)
        ))
        .hint("bammetrics check DIR reads the metrics files a chain wrote")
}

/// The `write` step of a variant stream: a VCF at its path, or at
/// `PREFIX.<stream>.vcf.gz`, with its `.tbi` and `.md5` when asked for.
pub(super) fn write_step(
    cx: &Context,
    draft: &Draft,
    position: Position,
) -> Result<(Planned, bool), VerbError> {
    let parsed = &draft.parsed;
    let paths: Vec<&String> = parsed
        .positional
        .iter()
        .chain(parsed.all(Key::Output).flat_map(|given| &given.values))
        .collect();
    if let [_, second, ..] = paths.as_slice() {
        return Err(draft
            .usage(format!("one PATH expected, got {}", paths.len()))
            .from((*second).clone()));
    }
    if let Some(given) = parsed.last(OUTPUT_FORMAT) {
        return Err(draft
            .usage(format!(
                "{} picks a BAM, SAM or CRAM, and this stream holds {}: the name picks a plain \
                 (.vcf) or block-compressed (.vcf.gz) VCF, or a BCF (.bcf)",
                given.spelled,
                holds(Kind::Variants)
            ))
            .from(given.spelled.clone()));
    }
    let (path, uses_prefix) = match paths.first().map(|path| path.as_str()) {
        Some("-") => {
            return Err(draft
                .usage("a VCF is written to a file: standard output takes no VCF in a chain")
                .from("-"));
        }
        Some(path) => (PathBuf::from(path), false),
        None => (
            with_suffix(cx.prefix, &format!(".{}.vcf.gz", position.reads)),
            true,
        ),
    };
    let mut options = VcfOptions {
        threads: cx.threads,
        index: parsed.flag(INDEX),
        md5: parsed.flag(MD5),
        ..VcfOptions::default()
    };
    if let Some(given) = parsed.last(COMPRESSION_LEVEL) {
        options.compression_level = given.values[0]
            .parse()
            .ok()
            .filter(|level| *level <= 9)
            .ok_or_else(|| {
                draft
                    .usage(format!("expected 0 to 9, got {:?}", given.values[0]))
                    .from(given.spelled.clone())
            })?;
    }
    options
        .check(&path)
        .map_err(|e| draft.error(VerbError::core(super::VERB, &e)))?;
    let kinds = [KIND, "index", "md5"];
    let mut files = vec![PlannedFile {
        path: path.clone(),
        kind: kinds[0],
    }];
    let all = options.files(&path);
    for extra in &all[1..] {
        let kind = if *extra == bammetrics_core::vcf_writer::index_path(&path) {
            kinds[1]
        } else {
            kinds[2]
        };
        files.push(PlannedFile {
            path: extra.clone(),
            kind,
        });
    }
    let planned = Planned {
        number: draft.number,
        verb: super::WRITE,
        tool: None,
        role: Role::Write,
        label: draft.label.clone(),
        reads: position.reads,
        leaves: None,
        segment: position.segment,
        files,
        late_prefix: None,
        stdout: false,
        command: None,
        argv: Vec::new(),
        output: None,
        notes: Vec::new(),
        formats: Vec::new(),
        write: None,
        vcf: Some(options),
        inputs: Vec::new(),
    };
    Ok((planned, uses_prefix))
}

/// A tap of a variant stream: its Picard command line with the stream as
/// its VCF (`INPUT`, or `CALL_VCF` of `genotype-concordance`) and `OUTPUT`
/// the prefix of its files, its options checked as the tool checks them.
pub(super) fn tap_step(
    cx: &Context,
    mut draft: Draft,
    verb: &'static Verb,
    position: Position,
) -> Result<(Planned, bool), VerbError> {
    let tool = verb.tool();
    let mut formats = step_formats(cx, &draft)?;
    verb.check_one_spelling(&draft.parsed, &draft.flags)
        .map_err(|e| draft.error(e))?;
    check_types(&draft)?;
    let call_vcf = tool.option("CALL_VCF").is_some();
    if call_vcf {
        if let Some(given) = draft
            .parsed
            .given
            .iter()
            .find(|given| given.key == Key::Picard("CALL_VCF"))
        {
            return Err(draft
                .usage(format!(
                    "{} names the call VCF, and the chain's stream is the call VCF",
                    given.spelled
                ))
                .from(given.spelled.clone()));
        }
    } else {
        draft.parsed.positional.insert(0, cx.source.to_owned());
    }
    let picard = verb
        .picard_arguments(&draft.parsed, &draft.flags)
        .map_err(|e| draft.error(e))?;
    let own_output = draft.parsed.last(Key::Output).map(|g| g.values[0].clone());
    let (prefix, uses_prefix) = match own_output.as_deref() {
        Some("-") => {
            return Err(draft
                .usage("standard output takes one file; this step writes several")
                .hint("give the step -o PREFIX"));
        }
        Some(path) => (prefix_under(path, cx.source).0, false),
        None => (cx.base(&position.reads), true),
    };
    let mut argv: Vec<String> = picard
        .into_iter()
        .filter(|arg| !arg.starts_with("OUTPUT=") && !arg.starts_with("O="))
        .collect();
    if call_vcf {
        // After `TRUTH_VCF`, as the tool's own command line orders them.
        let at = argv
            .iter()
            .position(|arg| arg.starts_with("TRUTH_VCF="))
            .map_or(0, |at| at + 1);
        argv.insert(at, format!("CALL_VCF={}", cx.source));
    }
    argv.push(format!("OUTPUT={}", prefix.display()));
    verb.check_required(&draft.flags, &argv)
        .and_then(|()| verb.check_inputs(&draft.parsed, &argv))
        .map_err(|e| draft.error(e))?;
    let mut inv = tool.parse(&argv).map_err(|e| draft.core(verb, &e))?;
    inv.threads = cx.threads;
    stage::variant::VariantStep::tool_tap(tool, &inv).map_err(|e| draft.core(verb, &e))?;
    if formats.is_empty() {
        formats.push(format::Format::Picard);
    }
    let mut files = Vec::new();
    for path in stage::variant::tap_files(tool, &prefix) {
        files.push(PlannedFile {
            path: path.clone(),
            kind: "metrics",
        });
        for f in &formats[1..] {
            files.extend(
                format::files_of(&format::sibling(&path, f.extension()), *f)
                    .into_iter()
                    .map(|path| PlannedFile {
                        path,
                        kind: f.name(),
                    }),
            );
        }
    }
    let planned = Planned {
        number: draft.number,
        verb: verb.name,
        tool: Some(tool),
        role: Role::Tap,
        label: draft.label.clone(),
        reads: position.reads,
        leaves: None,
        segment: position.segment,
        files,
        // Names the keys of the tap's files (`Run.metrics` of the Python chain).
        late_prefix: Some(prefix),
        stdout: false,
        command: Some(inv.command),
        argv,
        output: None,
        notes: inv.notes,
        formats,
        write: None,
        vcf: None,
        inputs: inv.inputs,
    };
    Ok((planned, uses_prefix))
}

#[cfg(test)]
mod tests {
    use bammetrics_core::sam_text::Stringency;
    use bammetrics_core::stage::variant::{VariantTransformRow, transform_row};

    use super::stringency_refusal;

    /// A row with `strict_only: false` (RenameSampleInVcf and the other W17
    /// transforms) runs under any stringency; MakeSitesOnlyVcf keeps its
    /// refusal, worded as before.
    #[test]
    fn rename_row_allows_lenient_stringency() {
        let sites = transform_row(&bammetrics_core::make_sites_only_vcf::TOOL)
            .expect("MakeSitesOnlyVcf is a transform");
        assert!(sites.strict_only);
        let rename = VariantTransformRow {
            tool: "RenameSampleInVcf",
            label: "renamed",
            strict_only: false,
            ..*sites
        };
        for stringency in [Stringency::Strict, Stringency::Lenient, Stringency::Silent] {
            assert_eq!(stringency_refusal(&rename, stringency), None);
        }
        assert_eq!(stringency_refusal(sites, Stringency::Strict), None);
        assert_eq!(
            stringency_refusal(sites, Stringency::Lenient).as_deref(),
            Some(
                "MakeSitesOnlyVcf writes keys the header lacks under --validation-stringency \
                 other than STRICT, and the steps after it check every key"
            )
        );
    }
}
