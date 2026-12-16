//! The files `BaitDesigner.doWork` writes after the design, as text:
//! `writeParametersFile`, `writeDesignFastaFile` and `writePoolFiles`.
//! Bases are bytes, written one character per byte (`StringUtil
//! .bytesToString`) and encoded as UTF-8, as the JVM's writer does.

use std::io::{self, Write};

use super::strategy::Bait;
use super::{Options, Stats};

/// `BaitDesigner.USAGE_SUMMARY`.
pub const USAGE_SUMMARY: &str = "Designs oligonucleotide baits for hybrid selection reactions.";

/// `BaitDesigner.USAGE_DETAILS`, one line as the parameters file prints it.
pub const USAGE_DETAILS: &str = concat!(
    "<p>This tool is used to design custom bait sets for hybrid selection experiments. The \
     following files are input into BaitDesigner: a (TARGET) interval list indicating the \
     sequences of interest, e.g. exons with their respective coordinates, a reference sequence, \
     and a unique identifier string (DESIGN_NAME). </p>",
    "<p>The tool will output interval_list files of both bait and target sequences as well as \
     the actual bait sequences in FastA format. At least two baits are output for each target \
     sequence, with greater numbers for larger intervals. Although the default values for both \
     bait size  (120 bases) nd offsets (80 bases) are suitable for most applications, these \
     values can be customized. Offsets represent the distance between sequential baits on a \
     contiguous stretch of target DNA sequence. </p>",
    "<p>The tool will also output a pooled set of 55,000 (default) oligonucleotides \
     representing all of the baits redundantly. This redundancy achieves a uniform \
     concentration of oligonucleotides for synthesis by a vendor as well as equal numbersof \
     each bait to prevent bias during the hybrid selection reaction. </p>",
    "<h4>Usage example:</h4>",
    "<pre>",
    "java -jar picard.jar BaitDesigner \\<br /> ",
    "     TARGET=targets.interval_list \\<br /> ",
    "     DESIGN_NAME=new_baits \\<br /> ",
    "     R=reference_sequence.fasta ",
    "</pre> ",
    "<hr />",
);

/// Bytes as Java chars, one per byte.
pub fn latin1(bytes: &[u8]) -> String {
    bytes.iter().map(|&b| char::from(b)).collect()
}

/// `writeParametersFile`: every non-private upper-case field of
/// `BaitDesigner` in declaration order, `NAME=value`, a null value's line
/// left out.
pub fn parameters(opts: &Options, stats: &Stats) -> String {
    let mut lines: Vec<(&str, Option<String>)> = vec![
        ("USAGE_SUMMARY", Some(USAGE_SUMMARY.to_owned())),
        ("USAGE_DETAILS", Some(USAGE_DETAILS.to_owned())),
        ("TARGETS", Some(opts.targets_text.clone())),
        ("DESIGN_NAME", Some(opts.design_name.clone())),
        ("LEFT_PRIMER", opts.left_primer.clone()),
        ("RIGHT_PRIMER", opts.right_primer.clone()),
        ("DESIGN_STRATEGY", Some(opts.strategy.name().to_owned())),
        ("BAIT_SIZE", Some(opts.layout.bait_size.to_string())),
        (
            "MINIMUM_BAITS_PER_TARGET",
            Some(opts.layout.minimum_baits.to_string()),
        ),
        ("BAIT_OFFSET", Some(opts.layout.bait_offset.to_string())),
        ("PADDING", Some(opts.padding.to_string())),
        (
            "REPEAT_TOLERANCE",
            Some(opts.layout.repeat_tolerance.to_string()),
        ),
        ("POOL_SIZE", Some(opts.pool_size.to_string())),
        ("FILL_POOLS", Some(opts.fill_pools.to_string())),
        (
            "DESIGN_ON_TARGET_STRAND",
            Some(opts.layout.on_target_strand.to_string()),
        ),
        ("MERGE_NEARBY_TARGETS", Some(opts.merge.to_string())),
        ("OUTPUT_AGILENT_FILES", Some(opts.agilent.to_string())),
        ("OUTPUT_DIRECTORY", Some(opts.directory_text.clone())),
    ];
    lines.extend([
        ("TARGET_TERRITORY", Some(stats.target_territory.to_string())),
        ("TARGET_COUNT", Some(stats.target_count.to_string())),
        ("BAIT_TERRITORY", Some(stats.bait_territory.to_string())),
        ("BAIT_COUNT", Some(stats.bait_count.to_string())),
        (
            "BAIT_TARGET_TERRITORY_INTERSECTION",
            Some(stats.intersection.to_string()),
        ),
        (
            "ZERO_BAIT_TARGETS",
            Some(stats.zero_bait_targets.to_string()),
        ),
        (
            "DESIGN_EFFICIENCY",
            Some(crate::java::double_to_string(stats.efficiency)),
        ),
    ]);
    let mut text = String::new();
    for (name, value) in lines {
        if let Some(value) = value {
            text.push_str(name);
            text.push('=');
            text.push_str(&value);
            text.push('\n');
        }
    }
    text
}

/// `getBaitSequence`: the primers around the bases (a null primer is
/// empty), the whole reverse complemented for an `rc` copy.
fn sequence(opts: &Options, bait: &Bait, rc: bool) -> Vec<u8> {
    let mut bases = Vec::new();
    bases.extend_from_slice(opts.left_primer.as_deref().unwrap_or("").as_bytes());
    bases.extend_from_slice(&bait.bases);
    bases.extend_from_slice(opts.right_primer.as_deref().unwrap_or("").as_bytes());
    if rc {
        bases = crate::sequence::reverse_complement(&bases);
    }
    bases
}

/// `writeBaitFasta`: `>name`, then the sequence.
pub fn write_fasta_record(
    out: &mut dyn Write,
    opts: &Options,
    bait: &Bait,
    rc: bool,
) -> io::Result<()> {
    let name = bait.interval.name.as_deref().unwrap_or("null");
    writeln!(out, ">{name}")?;
    writeln!(out, "{}", latin1(&sequence(opts, bait, rc)))
}

/// One line of an Agilent `.design.txt`: the prefix, the id as
/// `DecimalFormat("000000")` prints it, a tab and the sequence upper case.
pub fn write_agilent_line(
    out: &mut dyn Write,
    opts: &Options,
    prefix: &str,
    id: i32,
    bait: &Bait,
    rc: bool,
) -> io::Result<()> {
    let id = if id < 0 {
        format!("-{:06}", id.unsigned_abs())
    } else {
        format!("{id:06}")
    };
    let upper = latin1(&sequence(opts, bait, rc)).to_uppercase();
    writeln!(out, "{prefix}{id}\t{upper}")
}

/// The Agilent prefix: the first 8 UTF-16 units of `DESIGN_NAME`, then
/// `_`.
pub fn agilent_prefix(design_name: &str) -> String {
    let mut prefix = String::new();
    let mut units = 0;
    for c in design_name.chars() {
        units += c.len_utf16();
        if units > 8 {
            break;
        }
        prefix.push(c);
    }
    prefix.push('_');
    prefix
}

/// The number of times every bait is written across the pools: as many
/// copies as fill `POOL_SIZE` when `FILL_POOLS` and the baits are fewer,
/// else one. Zero baits write nothing (Picard spins `Integer.MAX_VALUE`
/// empty copies).
pub fn copies(opts: &Options, baits: usize) -> u64 {
    if baits == 0 {
        return 0;
    }
    let baits = baits as i64;
    if opts.fill_pools && baits < i64::from(opts.pool_size) {
        (f64::from(opts.pool_size) / baits as f64).floor() as i32 as u64
    } else {
        1
    }
}
