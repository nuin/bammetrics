//! `BpmToNormalizationManifestCsv`, mirroring Picard 3.5.0
//! (`picard.arrays.illumina.BpmToNormalizationManifestCsv`).
//!
//! Converts an Illumina Bead Pool Manifest (`.bpm`) and cluster file (`.egt`)
//! into a normalization manifest (`.bpm.csv`) with columns:
//! `Index,Name,Chromosome,Position,GenTrain Score,SNP,ILMN Strand,Customer Strand,NormID`.

use std::io::{BufWriter, Write};
use std::path::Path;

use crate::arrays::bpm::IlluminaBpmFile;
use crate::arrays::egt::InfiniumEgtFile;
use crate::cleanup::AtomicFile;
use crate::error::{Error, Result};
use crate::java::decimal_format_fixed_four;
use crate::metric::ToolOutput;
use crate::registry::{Invocation, Opt, Tool, check_writable};

pub const TOOL: Tool = Tool {
    name: "BpmToNormalizationManifestCsv",
    summary: "converts an Illumina Bead Pool Manifest (.bpm) and cluster file (.egt) into an \
              Illumina normalization manifest (.bpm.csv) with GenTrain scores and normalization \
              IDs, as Picard's BpmToNormalizationManifestCsv does. Best effort (tier D).",
    options: &[
        Opt::path(
            &["INPUT", "I"],
            "The Illumina Bead Pool Manifest (.bpm) file.",
        )
        .required(),
        Opt::path(&["CLUSTER_FILE", "CF"], "An Illumina cluster file (.egt).").required(),
        Opt::path(&["OUTPUT", "O"], "The output (.bpm.csv) file to write.")
            .written()
            .required(),
        crate::registry::STRINGENCY_NO_RECORDS,
        crate::registry::REFERENCE_NOT_DECODED,
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
    ],
    run,
    collector: None,
    status: None,
};

const HEADER: &str =
    "Index,Name,Chromosome,Position,GenTrain Score,SNP,ILMN Strand,Customer Strand,NormID";

fn run(inv: &Invocation) -> Result<ToolOutput> {
    let input = Path::new(
        inv.get("INPUT")
            .ok_or_else(|| Error::Usage("INPUT is required".to_owned()))?,
    );
    let cluster_file = Path::new(
        inv.get("CLUSTER_FILE")
            .ok_or_else(|| Error::Usage("CLUSTER_FILE is required".to_owned()))?,
    );
    let output = Path::new(
        inv.get("OUTPUT")
            .ok_or_else(|| Error::Usage("OUTPUT is required".to_owned()))?,
    );

    check_writable([output], &inv.inputs)?;

    let egt = InfiniumEgtFile::read(cluster_file)?;
    let bpm = IlluminaBpmFile::read(input)?;

    let staged = AtomicFile::new(output);
    let out_err = |source| Error::Output {
        path: output.to_path_buf(),
        source,
    };
    let file = staged.create().map_err(out_err)?;
    let mut writer = BufWriter::new(file);
    writeln!(writer, "{HEADER}").map_err(out_err)?;

    for entry in &bpm.locus_entries {
        let score = *egt.total_score.get(entry.index).ok_or_else(|| {
            Error::Metric(format!(
                "{}: BPM locus index {} out of bounds for cluster file ({} codes)",
                cluster_file.display(),
                entry.index,
                egt.num_codes
            ))
        })?;
        let score_str = decimal_format_fixed_four(f64::from(score));
        writeln!(
            writer,
            "{},{},{},{},{},{},{},{},{}",
            entry.index + 1,
            entry.name,
            entry.chrom,
            entry.map_info,
            score_str,
            entry.snp,
            entry.ilmn_strand.as_str(),
            entry.customer_strand,
            entry.normalization_id
        )
        .map_err(out_err)?;
    }

    writer.flush().map_err(out_err)?;
    drop(writer);
    staged.commit().map_err(out_err)?;

    Ok(ToolOutput::NONE)
}
