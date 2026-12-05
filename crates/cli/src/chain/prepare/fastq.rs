//! The FASTQ side of a chain (docs/chaining.md section 38).
//!
//! A chain whose source is named `.fastq`, `.fq`, `.fastq.gz` or `.fq.gz`
//! (any case) is a FASTQ chain: its step 1 is `fastq-to-sam`, which takes
//! every `FastqToSam` option, reads the source as `FASTQ` and hands on the
//! stream `unaligned`. `fastq-to-sam` anywhere else is refused, and so is
//! `qc` in a FASTQ chain.
//!
//! `sam-to-fastq` and `sam-to-fastq-with-tags` are sinks on any alignment
//! stream: the FASTQ files of the records at their position, planned here
//! (`-o` is `FASTQ`), every file claimed when the step starts.

use std::path::{Path, PathBuf};

use bammetrics_core::sam_text::Stringency;
use bammetrics_core::{fastq_to_sam, sam_to_fastq};

use super::{Context, Draft, Planned, PlannedFile, Position, Role, check_types, split};
use crate::chain::args::{STEPS_HINT, find_step};
use crate::chain::{Spec, usage};
use crate::error::VerbError;
use crate::grammar::Key;
use crate::verbs::Verb;

/// The kind of a FASTQ file a step plans.
pub const KIND: &str = "fastq";

/// The usual first line of a FASTQ chain, for the hints.
const EXAMPLE: &str =
    "bammetrics chain R1.fastq fastq-to-sam --fastq2 R2.fastq --sample-name S + STEP ...";

/// True when the chain's source is a FASTQ by its name.
pub(super) fn is_source(path: &Path) -> bool {
    fastq_to_sam::is_fastq_name(path)
}

/// True for the verb of `FastqToSam`.
pub(crate) fn is_fastq_to_sam(verb: &Verb) -> bool {
    verb.class == fastq_to_sam::TOOL.name
}

/// True for `sam-to-fastq` and `sam-to-fastq-with-tags`.
pub(crate) fn is_sink(verb: &Verb) -> bool {
    sam_to_fastq::is_chain_sink(verb.tool())
}

/// Where `fastq-to-sam` may stand: step 1 of a FASTQ chain, nowhere else.
/// A FASTQ chain whose step 1 is another verb is refused. Asked before any
/// step is parsed.
pub(super) fn check_steps(spec: &Spec, source: &str, fastq: bool) -> Result<(), VerbError> {
    for (index, step) in spec.steps.iter().enumerate() {
        let number = index + 1;
        let Some(verb) = find_step(&step.verb).filter(|verb| is_fastq_to_sam(verb)) else {
            continue;
        };
        let place = super::place(step, &format!("step {number} ({})", verb.name));
        if !fastq {
            return Err(usage(format!(
                "{place}: {} reads FASTQ files and makes the records of a BAM, and this \
                 chain's source holds alignments: it cannot be a step here",
                verb.class
            ))
            .hint(format!(
                "it is step 1 of a chain whose source is a FASTQ (.fastq, .fq, .fastq.gz, \
                 .fq.gz): {EXAMPLE}"
            ))
            .hint(STEPS_HINT));
        }
        if number > 1 {
            return Err(usage(format!(
                "{place}: {} reads the chain's FASTQ source, so it is step 1 and comes once",
                verb.class
            ))
            .hint(EXAMPLE));
        }
    }
    let Some(first) = spec.steps.first().filter(|_| fastq) else {
        return Ok(());
    };
    let first_is_fastq = find_step(&first.verb).is_some_and(is_fastq_to_sam);
    if !first_is_fastq {
        let place = super::place(first, &format!("step 1 ({})", first.verb));
        return Err(usage(format!(
            "{place}: the source {source} is a FASTQ, and only fastq-to-sam reads one: make \
             fastq-to-sam step 1"
        ))
        .hint(EXAMPLE));
    }
    Ok(())
}

/// `qc` in a FASTQ chain: it reads the source file for its coverage, and a
/// FASTQ holds no alignment.
pub(super) fn qc_refusal(draft: &Draft) -> VerbError {
    draft
        .usage(
            "qc reads the coverage of the source's alignments, and a FASTQ chain's records are \
             unaligned",
        )
        .hint("write the unaligned BAM, align it, then run qc on the aligned BAM")
}

/// The Picard value of a stringency.
fn stringency_name(stringency: Stringency) -> &'static str {
    match stringency {
        Stringency::Strict => "STRICT",
        Stringency::Lenient => "LENIENT",
        Stringency::Silent => "SILENT",
    }
}

/// The `sam-to-fastq` or `sam-to-fastq-with-tags` step `draft`: `-o` is
/// `FASTQ`, the options checked as the tool checks them, and the files it
/// names before the read planned, the `SEQUENCE_TAG_GROUP` files among
/// them (`OUTPUT_PER_RG` plans one `<RG>` name for the files of every read
/// group, and one per tag group).
pub(super) fn sink_step(
    cx: &Context,
    mut draft: Draft,
    verb: &'static Verb,
    position: Position,
) -> Result<(Planned, bool), VerbError> {
    let tool = verb.tool();
    verb.check_one_spelling(&draft.parsed, &draft.flags)
        .map_err(|e| draft.error(e))?;
    check_types(&draft)?;
    if let Some(given) = draft.parsed.last(Key::Format) {
        return Err(draft
            .usage(format!(
                "{} has nothing to write: this step writes FASTQ files",
                given.spelled
            ))
            .from(given.spelled.clone()));
    }
    draft.parsed.positional.push(cx.source.to_owned());
    let picard = verb
        .picard_arguments(&draft.parsed, &draft.flags)
        .map_err(|e| draft.error(e))?;
    let (input, own) = picard.split_first().expect("the source is the first input");
    let mut argv = vec![input.clone()];
    match draft.parsed.last(Key::Output) {
        Some(given) if given.values[0] == "-" => {
            return Err(draft
                .usage("standard output is not a FASTQ of this step: name the file")
                .from(given.spelled.clone())
                .hint("give the step -o r_1.fastq"));
        }
        Some(given) => argv.push(format!("FASTQ={}", given.values[0])),
        None => {}
    }
    argv.extend(own.iter().cloned());
    argv.push(format!(
        "VALIDATION_STRINGENCY={}",
        stringency_name(cx.stringency)
    ));
    let mut inv = tool.parse(&argv).map_err(|e| draft.core(verb, &e))?;
    inv.threads = cx.threads;
    let opts = sam_to_fastq::options_of(tool, &inv).map_err(|e| draft.core(verb, &e))?;
    let mut files = Vec::new();
    let mut plan = |path: &PathBuf, kind: &'static str| {
        files.push(PlannedFile {
            path: path.clone(),
            kind,
        });
        if opts.md5 {
            let mut md5 = path.clone().into_os_string();
            md5.push(".md5");
            files.push(PlannedFile {
                path: md5.into(),
                kind: "md5",
            });
        }
    };
    if opts.per_rg {
        let dir = opts
            .output_dir
            .clone()
            .unwrap_or_else(|| PathBuf::from("."));
        let extension = if opts.compress_per_rg {
            ".fastq.gz"
        } else {
            ".fastq"
        };
        plan(&dir.join(format!("<RG>_1{extension}")), split::KIND);
        for path in sam_to_fastq::tag_paths(&opts, None) {
            let name = path.file_name().expect("a tag file name").to_string_lossy();
            plan(&dir.join(format!("<RG>_{name}")), split::KIND);
        }
    } else {
        for path in [&opts.fastq, &opts.second, &opts.unpaired]
            .into_iter()
            .flatten()
        {
            plan(path, KIND);
        }
        for path in sam_to_fastq::tag_paths(&opts, None) {
            plan(&path, KIND);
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
        notes: inv.notes,
        formats: Vec::new(),
        write: None,
        vcf: None,
        inputs: inv.inputs,
    };
    Ok((planned, false))
}
