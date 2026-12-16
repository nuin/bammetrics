//! The `bammetrics` command as a library: every verb's code path, so the
//! binary (`src/main.rs`) and the Python module (`crates/py`) run the same
//! engine, discovery, verdict and report code. [`main`] is the whole binary.

use std::process::ExitCode;

use bammetrics_core::{create_sequence_dictionary, registry};
use clap::error::{ContextKind, ContextValue, ErrorKind};
use clap::{CommandFactory, FromArgMatches, Parser, Subcommand};

pub mod also;
pub mod chain;
pub mod check;
pub mod collect;
pub mod config;
pub mod convert;
pub mod discover;
pub mod doctor;
pub mod engine;
pub mod error;
pub mod events;
pub mod format;
pub mod grammar;
pub mod info;
pub mod manifest;
pub mod pdf;
pub mod plan;
pub mod python;
pub mod qc;
pub mod report;
pub mod verbs;

use error::VerbError;

#[derive(Parser)]
#[command(
    name = "bammetrics",
    version,
    about = "Picard-concordant BAM QC metrics",
    after_help = "Each tool verb runs one Picard class (bammetrics tools lists them); bammetrics \
                  help VERB lists its options in every spelling.\n\n\
                  Picard syntax also works: bammetrics CollectInsertSizeMetrics I=in.bam O=out.txt [M=0.05 ...]\n\
                  bammetrics CollectAlignmentSummaryMetrics I=in.bam O=out.txt [R=ref.fa ...]\n\
                  bammetrics CollectHsMetrics I=in.bam O=out.txt BAIT_INTERVALS=b.interval_list TARGET_INTERVALS=t.interval_list"
)]
pub struct Cli {
    #[command(subcommand)]
    command: Command,
}

/// The verbs clap parses; the tool verbs, `collect` and the info verbs
/// go through the verb grammar ([`verbs`]).
#[derive(Subcommand)]
pub enum Command {
    /// Verdicts, sample pages and a run index from directories of Picard
    /// metrics files: SAMPLE.verdict.json, SAMPLE.report.html, index.html;
    /// SAMPLE.report.pdf with --pdf.
    Report(report::ReportArgs),
    /// Evaluate a preset over directories of metrics files, or read
    /// verdict.json files, and gate: print the checks and exit 10 or 11 on
    /// a bad verdict.
    Check(check::CheckArgs),
    /// The collectors a preset needs on one read of a BAM, then the
    /// verdict and the page: PREFIX.<metrics files>, PREFIX.verdict.json,
    /// PREFIX.report.html (PREFIX.report.pdf with --report pdf),
    /// PREFIX.manifest.json.
    Qc(qc::QcArgs),
    /// What qc with the same options would run: stages, collectors, which
    /// share the BAM read and why any does not, which steps --resume would
    /// skip. Nothing runs. With a chain's arguments (BAM + STEP ..., or
    /// --plan FILE) it prints the plan of that chain: bammetrics help chain.
    Plan(qc::QcArgs),
    /// One metrics file in another format: Picard text, JSON or Parquet in;
    /// Picard text, json, jsonl, tsv, csv, markdown, human, parquet, xlsx,
    /// docx or sql out.
    Convert(convert::ConvertArgs),
    /// A pre-flight check of one BAM, CRAM or SAM file: the header, the
    /// end-of-file marker and the first 10,000 records, one line per check
    /// with its status, pass, warn, fail or skip (docs/doctor.md).
    Doctor(doctor::DoctorArgs),
}

/// The text of one clap context value.
fn context_text(value: &ContextValue) -> String {
    match value {
        ContextValue::String(s) => s.clone(),
        ContextValue::Strings(v) => v.join(", "),
        other => other.to_string(),
    }
}

/// A clap usage error on `verb` in the style of the grammar verbs:
/// `bammetrics <verb>: <what> (from <option>)`, a suggestion or the valid
/// values, then the usage line.
pub fn clap_error(verb: &str, e: &clap::Error) -> VerbError {
    let context = |kind| e.get(kind).map(context_text);
    let rendered = e.render().to_string();
    let first = rendered
        .lines()
        .next()
        .unwrap_or_default()
        .trim_start_matches("error: ")
        .to_owned();
    // `--fail-on <FAIL_ON>` is written as the option alone.
    let arg = context(ContextKind::InvalidArg)
        .map(|a| a.split_whitespace().next().unwrap_or_default().to_owned());
    let value = context(ContextKind::InvalidValue).unwrap_or_default();
    let mut error = match (e.kind(), &arg) {
        (ErrorKind::MissingRequiredArgument, Some(arg)) => {
            VerbError::usage(verb, format!("missing {arg}"))
        }
        (ErrorKind::InvalidValue, Some(arg)) if value.is_empty() => {
            VerbError::usage(verb, "missing value").from(arg.clone())
        }
        // `--threads x`: clap's reason follows the quoted option.
        (ErrorKind::ValueValidation, Some(arg)) => {
            let reason = first
                .rsplit_once("': ")
                .map_or_else(String::new, |(_, r)| format!(": {r}"));
            VerbError::usage(verb, format!("invalid value {value:?}{reason}")).from(arg.clone())
        }
        (ErrorKind::InvalidValue, Some(arg)) => VerbError::usage(
            verb,
            format!(
                "invalid value {:?}",
                context(ContextKind::InvalidValue).unwrap_or_default()
            ),
        )
        .from(arg.clone()),
        (ErrorKind::UnknownArgument, Some(arg)) => {
            VerbError::usage(verb, format!("unknown option {arg}"))
        }
        (ErrorKind::ArgumentConflict, Some(arg)) => VerbError::usage(
            verb,
            format!(
                "{arg} cannot be used with {}",
                context(ContextKind::PriorArg).unwrap_or_default()
            ),
        ),
        _ => VerbError::usage(verb, first),
    };
    if let Some(suggested) = context(ContextKind::SuggestedArg) {
        error = error.hint(format!("did you mean {suggested}?"));
    } else if let Some(valid) = context(ContextKind::ValidValue) {
        error = error.hint(format!("one of: {valid}"));
    }
    match rendered.lines().find(|l| l.starts_with("Usage: ")) {
        Some(usage) => error.hint(format!("usage: {}", &usage["Usage: ".len()..])),
        None => error.hint(format!("every option: bammetrics help {verb}")),
    }
}

/// The command-line arguments as text. An argument that is not UTF-8 is a
/// usage error naming its position and its bytes as far as they decode.
fn text_arguments(args: impl Iterator<Item = std::ffi::OsString>) -> error::Result<Vec<String>> {
    args.enumerate()
        .map(|(at, arg)| {
            arg.into_string().map_err(|arg| {
                error::Error::Usage(format!(
                    "argument {} ({}) is not UTF-8 text",
                    at + 1,
                    arg.to_string_lossy()
                ))
            })
        })
        .collect()
}

/// The registry tool `name` and the arguments its Picard face runs it on:
/// `picard_args` with the positional files of `CompareSAMs` and the default
/// `OUTPUT` of `CreateSequenceDictionary`, `BuildBamIndex` and
/// `CollectIlluminaBasecallingMetrics` spelled out,
/// as `bammetrics NAME KEY=VALUE ...` takes them. An unknown name is a usage
/// error.
pub fn tool_arguments(
    name: &str,
    picard_args: &[String],
) -> error::Result<(&'static registry::Tool, Vec<String>)> {
    let tool = registry::find(name)
        .ok_or_else(|| error::Error::Usage(format!("{name} is not a tool of bammetrics")))?;
    let args = if tool.name == bammetrics_core::compare_sams::TOOL.name {
        bammetrics_core::compare_sams::picard_arguments(picard_args)?
    } else if tool.name == create_sequence_dictionary::TOOL.name {
        create_sequence_dictionary::with_default_output(picard_args)?
    } else if tool.name == bammetrics_core::build_bam_index::TOOL.name {
        bammetrics_core::build_bam_index::with_default_output(picard_args)?
    } else if tool.name == bammetrics_core::illumina_basecalling_metrics::TOOL.name {
        bammetrics_core::illumina_basecalling_metrics::with_default_output(picard_args)?
    } else {
        picard_args.to_vec()
    };
    Ok((tool, args))
}

/// The Picard face of the registry tool `name` on `picard_args`, run as
/// `bammetrics NAME KEY=VALUE ...` runs it, with nothing printed: the exit
/// code, the rows and the standard output text come back in the
/// [`registry::Status`], the log lines go through
/// [`bammetrics_core::log::note`], and every file is written. An error
/// gives the command's exit code through [`error::Error::exit_code`].
pub fn run_tool(name: &str, picard_args: &[String]) -> error::Result<registry::Status> {
    let (tool, args) = tool_arguments(name, picard_args)?;
    Ok(tool.call(&args)?)
}

/// `ValidateSamFile` on the Picard face: the report as it is found, the
/// error line on standard error under `bammetrics ValidateSamFile: `, and
/// Picard's exit code as one byte.
fn validate_sam_face(args: &[String]) -> u8 {
    let status = bammetrics_core::validate_sam::run_cli(
        args,
        &mut std::io::stdout().lock(),
        &mut std::io::stderr().lock(),
        "bammetrics ValidateSamFile: ",
    );
    u8::try_from(status).unwrap_or(u8::MAX)
}

/// Dispatch, in the order of docs/05 section 2.1: (1) a Picard class name
/// runs the Picard face, untouched; (2) a grammar verb (a tool verb,
/// `collect`, `chain`, `tools`, `presets`, `help`, `completions`, and
/// `plan` when its arguments describe a chain); (3) the clap verbs
/// `report`, `check`, `qc`, `plan`, `convert` and `doctor`. The exit code of the
/// command:
/// the Picard face exits 0 or 1, the grammar verbs 0, 1 or 2, `check` and
/// `qc --fail-on` 10 or 11 on a bad verdict, `doctor` 10 on a failed check (`bammetrics help check`).
pub fn run() -> error::Result<u8> {
    let args = text_arguments(std::env::args_os().skip(1))?;
    // `--version --json` or `-V --json` (either order) prints the listing's `bammetrics`
    // member; a first `--json` or a `--version --json` with more is usage.
    let version_json = |a: &str, b: &str| args.len() >= 2 && args[0] == a && args[1] == b;
    if ["--version", "-V"]
        .iter()
        .any(|v| version_json(v, "--json") || version_json("--json", v))
    {
        if args.len() > 2 {
            return Err(error::VerbError::usage(
                "--version",
                "--version --json takes no further argument",
            )
            .into());
        }
        events::print_stdout(&info::version_object().render());
        return Ok(0);
    }
    if args.first().is_some_and(|word| word == "--json") {
        return Err(error::VerbError::usage(
            "--json",
            "--json is only valid as `--version --json`",
        )
        .into());
    }
    if let Some((name, rest)) = args.split_first() {
        if let Some(tool) = registry::find(name) {
            if let [flag] = rest
                && (flag == "--help" || flag == "-h")
                && let Some(verb) = verbs::for_class(name)
            {
                print!("{}", verb.help());
                return Ok(0);
            }
            // Picard's exit code tells equal from NOT equal.
            if tool.name == bammetrics_core::compare_metrics::TOOL.name {
                return Ok(bammetrics_core::compare_metrics::run_cli(rest)?);
            }
            // Picard's exit code tells agreeing from disagreeing duplicate flags.
            if tool.name == bammetrics_core::check_duplicate_marking::TOOL.name {
                return Ok(bammetrics_core::check_duplicate_marking::run_cli(rest)?);
            }
            // Picard's exit code 2 for a header without a library.
            if tool.name == bammetrics_core::split_sam_by_library::TOOL.name {
                return Ok(bammetrics_core::split_sam_by_library::run_cli(rest)?);
            }
            // Standard input to standard output; no rows and no file.
            if tool.name == bammetrics_core::fifo_buffer::TOOL.name {
                return Ok(bammetrics_core::fifo_buffer::run_cli(rest)?);
            }
            // SAM text on standard output as it is read; Picard's exit code.
            if tool.name == bammetrics_core::view_sam::TOOL.name {
                return Ok(bammetrics_core::view_sam::run_cli(rest)?);
            }
            // Two positional inputs, the differences on standard output,
            // Picard's exit code.
            if tool.name == bammetrics_core::compare_sams::TOOL.name {
                return Ok(bammetrics_core::compare_sams::run_cli(rest)?);
            }
            // The log lines on standard error, exit 1 when an interval was rejected.
            if tool.name == bammetrics_core::lift_over_interval_list::TOOL.name {
                return Ok(bammetrics_core::lift_over_interval_list::run_cli(rest)?);
            }
            // The report streams to standard output or OUTPUT; Picard's exit code
            // (0 to 3, 1 for a usage error, 255 for an exception).
            if tool.name == bammetrics_core::validate_sam::TOOL.name {
                return Ok(validate_sam_face(rest));
            }
            // The outcome on standard error, exit 100 for DEFECTIVE.
            if tool.name == bammetrics_core::check_terminator_block::TOOL.name {
                return Ok(bammetrics_core::check_terminator_block::run_cli(rest)?);
            }
            // The log lines on standard error, ./errors.count and exit 1 on a failed check.
            if tool.name == bammetrics_core::check_illumina_directory::TOOL.name {
                return Ok(bammetrics_core::check_illumina_directory::run_cli(rest)?);
            }
            // Picard's ERROR line and exit 4 when a tile fails while it is read.
            if tool.name == bammetrics_core::hiseqx_pf_fail_metrics::TOOL.name {
                return Ok(bammetrics_core::hiseqx_pf_fail_metrics::run_cli(rest)?);
            }
            // Picard's ERROR lines and exit 4 when a tile fails; the tile files
            // and METRICS_FILE only when every tile and the quality check pass.
            if tool.name == bammetrics_core::extract_illumina_barcodes::TOOL.name {
                return Ok(bammetrics_core::extract_illumina_barcodes::run_cli(rest)?);
            }
            // Picard's CompareGtcFiles: warnings/errors on standard error, exit 0 or 1.
            if tool.name == bammetrics_core::arrays::compare_gtc_files::TOOL.name {
                return Ok(bammetrics_core::arrays::compare_gtc_files::run_cli(rest)?);
            }
            // Picard's CreateSequenceDictionary names its .dict when O= is absent;
            // the verb and Python write standard output and rows instead.
            if tool.name == create_sequence_dictionary::TOOL.name {
                return Ok(tool.run_cli(&create_sequence_dictionary::with_default_output(rest)?)?);
            }
            // Picard's BuildBamIndex without O= writes into the current directory;
            // the verb and Python put the index beside the BAM.
            if tool.name == bammetrics_core::build_bam_index::TOOL.name {
                return Ok(tool.run_cli(
                    &bammetrics_core::build_bam_index::with_default_output(rest)?,
                )?);
            }
            // Picard's CollectIlluminaBasecallingMetrics without O= writes
            // BASECALLS_DIR/LANE<lane>_basecalling_metrics; the verb and Python do not.
            if tool.name == bammetrics_core::illumina_basecalling_metrics::TOOL.name {
                return Ok(tool.run_cli(
                    &bammetrics_core::illumina_basecalling_metrics::with_default_output(rest)?,
                )?);
            }
            // The tool's own exit code (LiftOverHaplotypeMap 101) after its files.
            return Ok(tool.run_cli(rest)?);
        }
        if let Some(verb) = verbs::find(name) {
            return Ok(verb.run(rest)?);
        }
        match name.as_str() {
            "collect" => return Ok(collect::run(rest)?),
            chain::VERB => return Ok(chain::run(rest)?),
            // `plan` with a chain's arguments (`plan chain ...`, a `+`
            // step or `--plan FILE`) prints the chain's plan; with `qc`
            // arguments it stays the clap verb below.
            "plan" if rest.first().is_some_and(|word| word == chain::VERB) => {
                return Ok(chain::run_plan(&rest[1..])?);
            }
            "plan" if chain::is_chain(rest) => return Ok(chain::run_plan(rest)?),
            config::VERB => return Ok(config::run(rest)?),
            chain::recipes::LIST_VERB => return Ok(chain::recipes::run_list(rest)?),
            "tools" => {
                let (format, _) = info::info_format("tools", rest)?;
                match format {
                    info::InfoFormat::Json => {
                        events::print_stdout(&info::tools_listing().render());
                    }
                    info::InfoFormat::Text => print!("{}", info::tools(&Cli::command())),
                }
                return Ok(0);
            }
            "presets" => {
                print!("{}", info::presets()?);
                return Ok(0);
            }
            "help" => {
                let (format, rest) = info::info_format("help", rest)?;
                match format {
                    info::InfoFormat::Json => events::print_stdout(&info::help_json(&rest)?),
                    info::InfoFormat::Text => print!("{}", info::help(Cli::command(), &rest)?),
                }
                return Ok(0);
            }
            "completions" => {
                info::completions(Cli::command(), rest)?;
                return Ok(0);
            }
            // After every verb, a recipe's name runs it: `bammetrics prep BAM -o out.bam`.
            other if !info::CLAP_VERBS.contains(&other) && chain::recipes::exists(other) => {
                return Ok(chain::recipes::run_shorthand(other, rest)?);
            }
            other if !other.starts_with('-') && !info::CLAP_VERBS.contains(&other) => {
                return Err(info::unknown_verb(other).into());
            }
            _ => {}
        }
    }
    // `qc` and `plan` take `--no-config`, which clap does not list.
    let (clap_args, no_config) = match args.first().map(String::as_str) {
        Some("qc" | "plan") => config::strip_no_config(&args),
        _ => (args.clone(), false),
    };
    let program = std::env::args_os()
        .next()
        .unwrap_or_else(|| "bammetrics".into());
    let matches = info::command(Cli::command())
        .try_get_matches_from(std::iter::once(program).chain(clap_args.into_iter().map(Into::into)))
        .and_then(|m| Cli::from_arg_matches(&m));
    let cli = match matches {
        Ok(cli) => cli,
        Err(e) => match args.first().map(String::as_str) {
            Some(verb)
                if info::CLAP_VERBS.contains(&verb)
                    && !matches!(
                        e.kind(),
                        ErrorKind::DisplayHelp
                            | ErrorKind::DisplayVersion
                            | ErrorKind::DisplayHelpOnMissingArgumentOrSubcommand
                    ) =>
            {
                return Err(clap_error(verb, &e).into());
            }
            _ => e.exit(),
        },
    };
    match cli.command {
        Command::Report(args) => report::run(args),
        Command::Check(args) => check::run(args),
        Command::Qc(mut args) => {
            qc::reference_from_config(&mut args, "qc", no_config)?;
            Ok(engine::run(&args))
        }
        Command::Plan(mut args) => {
            qc::reference_from_config(&mut args, "plan", no_config)?;
            Ok(plan::run(&args))
        }
        Command::Convert(args) => convert::run(&args),
        Command::Doctor(args) => doctor::run(&args),
    }
}

/// On SIGINT, SIGTERM or SIGHUP, remove the spill files and partial
/// outputs registered in [`bammetrics_core::cleanup`], then end as the
/// signal's default action ends the process. A watcher thread runs the
/// removal, so nothing runs inside the signal handler itself. Only the
/// binary installs it: the Python module leaves signals to Python.
pub fn remove_files_on_signal() {
    use signal_hook::consts::{SIGHUP, SIGINT, SIGTERM};
    let Ok(mut signals) = signal_hook::iterator::Signals::new([SIGINT, SIGTERM, SIGHUP]) else {
        return;
    };
    std::thread::spawn(move || {
        if let Some(signal) = signals.forever().next() {
            // Held until the process ends: no new file is registered.
            let _registry = bammetrics_core::cleanup::remove_registered();
            let _ = signal_hook::low_level::emulate_default_handler(signal);
            std::process::exit(128 + signal);
        }
    });
}

/// The binary: [`run`], its error printed, its exit code returned.
pub fn main() -> ExitCode {
    match run() {
        Ok(code) => ExitCode::from(code),
        Err(error::Error::Verb(e)) => {
            eprintln!("{e}");
            ExitCode::from(e.code)
        }
        Err(e) => {
            eprintln!("bammetrics: {e}");
            ExitCode::from(e.exit_code())
        }
    }
}
