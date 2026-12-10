//! Picard 3.5.0 `ExtractFingerprint` and `IdentifyContaminant`: the
//! fingerprint of one sample's reads over the blocks of `HAPLOTYPE_MAP`,
//! written as a VCF of `AD`, `DP` and `PL` per block
//! ([`crate::fingerprint::vcf_out`]). The evidence of each block is
//! `HaplotypeProbabilitiesFromContaminatorSequence`: the reads are a mix of
//! two people at the contamination `C`, and the tool writes the genotype
//! likelihoods of one of them.
//!
//! `doWork` in Picard's order: `INPUT` readable (with
//! `TEST_INPUT_READABILITY`), `HAPLOTYPE_MAP` readable, `OUTPUT` writable,
//! the reference readable, the map read; `C` becomes `1 - C` unless
//! `EXTRACT_CONTAMINATION` (the contaminated person's genotypes), and must
//! then lie in 0 to 1 (the model's `validateArg`). Each read group of the
//! input is fingerprinted ([`crate::fingerprint::reads`], at most
//! `LOCUS_MAX_READS` bases per locus drawn from `java.util.Random(42)`),
//! the read groups merged by sample; one sample must remain (`Expected
//! exactly 1 fingerprint in Input file, found N`). The VCF's sample is
//! `SAMPLE_ALIAS`, else the `SM` plus `-contaminant` when the contaminant
//! is extracted; `##source` names `INPUT` as typed and `C` after the flip.
//!
//! `IdentifyContaminant` is the same tool with `EXTRACT_CONTAMINATED` in
//! place of `EXTRACT_CONTAMINATION` (inverted), `LOCUS_MAX_READS` 200 and
//! no `EXTRACT_NON_REPRESENTATIVES_TOO`. It never passes the reference to
//! its reader, so Picard fails on a CRAM; it is refused here (docs/07 R16).
//!
//! Departures, each refused before the first read with a sentence:
//! `LOCUS_MAX_READS` below 0 (Picard fails at the first locus), and the five
//! writer failures Picard logs and exits 0 on ([`vcf_out::check_writable`]).
//! Picard's `INFO`, `WARN` and `ERROR` lines are not printed (docs/07 D374).
//! The index is always written, `.idx` beside a `.vcf` and `.tbi` beside a
//! `.vcf.gz`, whatever `CREATE_INDEX` says; no `.md5`.

use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::{SystemTime, UNIX_EPOCH};

use noodles::{bam, sam};

use crate::check_fingerprint::assert_readable;
use crate::create_sequence_dictionary::file_uri;
use crate::error::{Error, Result};
use crate::fingerprint::crosscheck::{Keyed, merge_by};
use crate::fingerprint::reads::{
    ReadOptions, ReadSink, check_read_group_samples, fingerprint_reads_with,
};
use crate::fingerprint::vcf_out::{self, FingerprintVcf};
use crate::fingerprint::{CrosscheckBy, Fingerprint, IdDetails};
use crate::haplotype_map::HaplotypeMap;
use crate::locus::{Classic, Engine};
use crate::metric::ToolOutput;
use crate::pass::{self, Accumulator, Collector};
use crate::registry::{self, Invocation, Opt, Tool};
use crate::sam_text::Stringency;
use crate::vcf_writer::index_path;

/// The chain extension of ExtractFingerprint's VCF.
pub const EXTRACT_EXTENSION: &str = ".fingerprint.vcf";
/// The chain extension of IdentifyContaminant's VCF.
pub const IDENTIFY_EXTENSION: &str = ".contaminant.vcf";

const INPUT: Opt = Opt::path(&["INPUT", "I"], "The SAM, BAM or CRAM of one sample.").required();
const OUTPUT: Opt = Opt::path(
    &["OUTPUT", "O"],
    "The fingerprint VCF: block-compressed with a .tbi for .vcf.gz or .vcf.bgz, plain with an \
     .idx for .vcf. A .bcf is refused.",
)
.written()
.required();
const MAP: Opt = Opt::path(
    &["HAPLOTYPE_MAP", "H"],
    "The haplotype map: text form, or the VCF form for a .vcf or .vcf.gz name.",
)
.required();
const CONTAMINATION: Opt = Opt::float(
    &["CONTAMINATION", "C"],
    "The fraction of the reads from the other person (default 0.0).",
);
const SAMPLE_ALIAS: Opt = Opt::text(
    &["SAMPLE_ALIAS"],
    "The sample name of the VCF, and of reads without a read group under LENIENT or SILENT \
     (default: the SM of the read groups).",
);
const READABILITY: Opt = Opt::bool(
    &["TEST_INPUT_READABILITY"],
    "Check INPUT is readable before it is opened (default true).",
);
const REFERENCE: Opt = Opt::path(
    &["REFERENCE_SEQUENCE", "R"],
    "The reference FASTA with its .fai and .dict: each SNP's REF, the contig lines and the \
     index.",
)
.required();
const CREATE_INDEX: Opt = Opt::ignored_bool(
    &["CREATE_INDEX"],
    "the index is always written, as in Picard",
);
const CREATE_MD5: Opt = Opt::ignored_bool(&["CREATE_MD5_FILE"], "no .md5 is written, as in Picard");
const COMPRESSION: Opt = Opt::ignored(
    &["COMPRESSION_LEVEL"],
    "a .vcf.gz is written at level 5, as in Picard",
);

pub const TOOL: Tool = Tool {
    name: "ExtractFingerprint",
    summary: "writes OUTPUT: the fingerprint of the one sample of INPUT over the blocks of \
              HAPLOTYPE_MAP as a VCF, one record per block (every SNP with \
              EXTRACT_NON_REPRESENTATIVES_TOO) with AD, DP and PL, the genotype likelihoods of \
              the contaminated person (of the contaminant with EXTRACT_CONTAMINATION) at the \
              contamination CONTAMINATION, with an index beside it. Returns no rows.",
    options: &[
        INPUT,
        OUTPUT,
        MAP,
        CONTAMINATION,
        SAMPLE_ALIAS,
        Opt::int(
            &["LOCUS_MAX_READS"],
            "At most this many bases of a locus are used, drawn at random (seed 42); 0 uses \
             every base (default 50).",
        ),
        Opt::bool(
            &["EXTRACT_CONTAMINATION"],
            "Write the contaminant's genotypes, sample <SM>-contaminant (default false).",
        ),
        READABILITY,
        Opt::bool(
            &["EXTRACT_NON_REPRESENTATIVES_TOO"],
            "One record per SNP of each block, not only its first (default false).",
        ),
        REFERENCE,
        CREATE_INDEX,
        CREATE_MD5,
        COMPRESSION,
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
    ],
    run: |inv| run_tool(inv, false),
    collector: Some(|inv, header| collector_of(inv, header, false)),
    status: None,
};

pub const IDENTIFY: Tool = Tool {
    name: "IdentifyContaminant",
    summary: "writes OUTPUT: the fingerprint of the contaminant in INPUT (of the contaminated \
              person with EXTRACT_CONTAMINATED) at the contamination CONTAMINATION over the \
              blocks of HAPLOTYPE_MAP as a VCF, one record per block with AD, DP and PL, with an \
              index beside it. Returns no rows.",
    options: &[
        INPUT,
        OUTPUT,
        MAP,
        CONTAMINATION,
        SAMPLE_ALIAS,
        Opt::int(
            &["LOCUS_MAX_READS"],
            "At most this many bases of a locus are used, drawn at random (seed 42); 0 uses \
             every base (default 200).",
        ),
        Opt::bool(
            &["EXTRACT_CONTAMINATED"],
            "Write the contaminated person's genotypes, sample <SM> (default false).",
        ),
        READABILITY,
        REFERENCE,
        CREATE_INDEX,
        CREATE_MD5,
        COMPRESSION,
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
    ],
    run: |inv| run_tool(inv, true),
    collector: Some(|inv, header| collector_of(inv, header, true)),
    status: None,
};

/// The options as Picard reads and checks them.
#[derive(Clone, Debug)]
pub struct Options {
    /// `INPUT` as given.
    pub input: String,
    pub output: PathBuf,
    pub map: PathBuf,
    pub reference: PathBuf,
    /// The contamination of the model: `C`, or `1 - C` when the
    /// contaminated person is extracted.
    pub contamination: f64,
    pub sample_alias: Option<String>,
    pub locus_max_reads: i32,
    /// The contaminant is extracted (sample `<SM>-contaminant`).
    pub extract_contamination: bool,
    pub non_representatives: bool,
    pub test_readability: bool,
    pub stringency: Stringency,
    /// IdentifyContaminant.
    pub identify: bool,
    pub threads: usize,
}

impl Options {
    /// The options of ExtractFingerprint (`identify` false) or
    /// IdentifyContaminant, with the checks that need no file: the
    /// contamination after the flip, then `LOCUS_MAX_READS`.
    pub fn from_invocation(inv: &Invocation, identify: bool) -> Result<Self> {
        let given = |name: &str| inv.get(name).filter(|v| *v != "null");
        let path = |name: &str| {
            given(name)
                .map(PathBuf::from)
                .ok_or_else(|| Error::Usage(format!("{name} is required")))
        };
        let c = match inv.get("CONTAMINATION") {
            None => 0.0,
            Some(text) => crate::java::parse_double(text)
                .map_err(|e| Error::Usage(format!("CONTAMINATION={text}: {e}")))?,
        };
        let locus_max_reads = match inv.get("LOCUS_MAX_READS") {
            None => {
                if identify {
                    200
                } else {
                    50
                }
            }
            Some(text) => crate::java::parse_integer(text, 32)
                .map_err(|e| Error::Usage(format!("LOCUS_MAX_READS={text}: {e}")))?
                as i32,
        };
        let extract_contamination = if identify {
            !inv.flag("EXTRACT_CONTAMINATED", false)?
        } else {
            inv.flag("EXTRACT_CONTAMINATION", false)?
        };
        let contamination = if extract_contamination { c } else { 1.0 - c };
        check_contamination(contamination)?;
        if locus_max_reads < 0 {
            return Err(Error::Metric(format!(
                "LOCUS_MAX_READS must be at least 0: Picard 3.5.0 fails with \
                 IllegalArgumentException (Illegal Capacity: {locus_max_reads}) at the first locus"
            )));
        }
        Ok(Self {
            input: inv.input.to_string_lossy().into_owned(),
            output: path("OUTPUT")?,
            map: path("HAPLOTYPE_MAP")?,
            reference: path("REFERENCE_SEQUENCE")?,
            contamination,
            sample_alias: given("SAMPLE_ALIAS").map(str::to_owned),
            locus_max_reads,
            extract_contamination,
            non_representatives: !identify && inv.flag("EXTRACT_NON_REPRESENTATIVES_TOO", false)?,
            test_readability: inv.flag("TEST_INPUT_READABILITY", true)?,
            stringency: inv.stringency()?,
            identify,
            threads: inv.threads.max(1),
        })
    }

    fn tool(&self) -> &'static str {
        if self.identify {
            IDENTIFY.name
        } else {
            TOOL.name
        }
    }

    /// How the reads are fingerprinted.
    fn read_options(&self) -> ReadOptions {
        ReadOptions {
            allow_duplicates: false,
            lenient: self.stringency != Stringency::Strict,
            locus_max_reads: self.locus_max_reads,
            default_sample: self.sample_alias.clone(),
            contamination: Some(self.contamination),
        }
    }

    /// The VCF's sample: `SAMPLE_ALIAS`, else `String.format("%s%s", sample,
    /// EXTRACT_CONTAMINATION ? "-contaminant" : "")`, a null sample printed
    /// `null`.
    pub fn sample_name(&self, sample: Option<&str>) -> String {
        match &self.sample_alias {
            Some(alias) => alias.clone(),
            None => format!(
                "{}{}",
                sample.unwrap_or("null"),
                if self.extract_contamination {
                    "-contaminant"
                } else {
                    ""
                }
            ),
        }
    }

    /// The `##source` text: `INPUT` as given and the contamination after
    /// the flip, by `Double.toString`.
    pub fn source(&self) -> String {
        format!(
            "PLs derived from {} using an assumed contamination of {}",
            self.input,
            crate::java::double_to_string(self.contamination)
        )
    }
}

/// The model's `validateArg`s: at most 1, then at least 0.
pub fn check_contamination(c: f64) -> Result<()> {
    let text = crate::java::double_to_string(c);
    // NaN fails the first test, as Java's `c <= 1.0` is false for it.
    if c.partial_cmp(&1.0)
        .is_none_or(|o| o == std::cmp::Ordering::Greater)
    {
        return Err(Error::Metric(format!(
            "contamination must be <=1, found {text}"
        )));
    }
    if c < 0.0 {
        return Err(Error::Metric(format!(
            "contamination must be >=0, found {text}"
        )));
    }
    Ok(())
}

/// `identifyContaminant` after the read, then the VCF: the read groups'
/// fingerprints (in the `HashMap` order of their details) merged by
/// sample, put in a map by sample, which must hold one.
pub fn extract(
    opts: &Options,
    map: &HaplotypeMap,
    per_rg: Vec<(IdDetails, Fingerprint)>,
) -> Result<ToolOutput> {
    let keyed: Vec<Keyed> = per_rg
        .into_iter()
        .map(|(details, fp)| Keyed { details, fp })
        .collect();
    let merged = merge_by(keyed, CrosscheckBy::Sample)?;
    let mut samples: Vec<Option<String>> = Vec::with_capacity(merged.len());
    for entry in &merged {
        if samples.contains(&entry.details.sample) {
            return Err(Error::Metric(format!(
                "Two fingerprints of {} have sample {sample}: Picard 3.5.0 fails with an \
                 IllegalStateException (Duplicate key {sample})",
                opts.input,
                sample = entry.details.sample.as_deref().unwrap_or("null")
            )));
        }
        samples.push(entry.details.sample.clone());
    }
    if merged.len() != 1 {
        return Err(Error::Metric(format!(
            "Expected exactly 1 fingerprint in Input file, found {}",
            merged.len()
        )));
    }
    let entry = &merged[0];
    let sample = opts.sample_name(entry.details.sample.as_deref());
    let source = opts.source();
    let date = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| d.as_secs());
    vcf_out::write(
        &FingerprintVcf {
            fp: &entry.fp,
            map,
            reference: &opts.reference,
            sample: &sample,
            source: &source,
            representatives_only: !opts.non_representatives,
            date,
            threads: opts.threads,
        },
        &opts.output,
    )?;
    Ok(ToolOutput::NONE)
}

/// One read of the reads into the fingerprints, the VCF at the end.
pub struct Extract {
    engine: Box<Engine<Classic, ReadSink>>,
    map: Arc<HaplotypeMap>,
    opts: Options,
}

impl Accumulator for Extract {
    type Output = ToolOutput;

    fn accept(&mut self, record: &bam::Record) -> Result<()> {
        self.engine.accept(record)
    }

    fn done(&self) -> bool {
        self.engine.done()
    }

    fn finish(self) -> Result<ToolOutput> {
        let per_rg = self.engine.finish()?.sink.finish()?;
        extract(&self.opts, &self.map, per_rg)
    }
}

/// The steps once the reads' header is known, in Picard's order of
/// failures: under `STRICT` an `@RG` without `SM` fails as htsjdk's header
/// parse does; the dictionary and sort order checks and the locus engine;
/// with `refuse_cram` (IdentifyContaminant on a CRAM `INPUT`) the refusal
/// naming the first contig, where Picard fails at the first block; then
/// the writer failures Picard swallows ([`vcf_out::check_writable`]), all
/// before the first record.
fn build(
    opts: Options,
    map: Arc<HaplotypeMap>,
    header: &sam::Header,
    file_uri: &str,
    refuse_cram: bool,
) -> Result<Extract> {
    if opts.stringency == Stringency::Strict {
        check_read_group_samples(header, &opts.input, true)?;
    }
    let engine = fingerprint_reads_with(
        header,
        Arc::clone(&map),
        &opts.input,
        file_uri,
        opts.read_options(),
    )?;
    if refuse_cram {
        let contig = header
            .reference_sequences()
            .keys()
            .next()
            .map(|n| String::from_utf8_lossy(n).into_owned())
            .unwrap_or_default();
        return Err(Error::Metric(cram_refusal(&contig)));
    }
    vcf_out::check_writable(
        opts.tool(),
        &map,
        &opts.reference,
        &opts.output,
        !opts.non_representatives,
    )?;
    Ok(Extract {
        engine: Box::new(engine),
        map,
        opts,
    })
}

/// The tool as a chain tap: the map read and the VCF checked when the
/// header is known, the stream's records fingerprinted.
fn collector_of(
    inv: &Invocation,
    header: &sam::Header,
    identify: bool,
) -> Result<Box<dyn Collector>> {
    let opts = Options::from_invocation(inv, identify)?;
    let map = Arc::new(HaplotypeMap::read(&opts.map)?);
    let uri = file_uri(&inv.input)?;
    Ok(pass::boxed(build(opts, map, header, &uri, false)?, Ok))
}

/// IdentifyContaminant's refusal of a CRAM `INPUT` (docs/07 R16): Picard
/// never gives its reader the reference.
pub fn cram_refusal(contig: &str) -> String {
    format!(
        "IdentifyContaminant reads no CRAM: Picard 3.5.0 never passes REFERENCE_SEQUENCE to its \
         reader and fails with Failure getting reference bases for sequence {contig}"
    )
}

fn run_tool(inv: &Invocation, identify: bool) -> Result<ToolOutput> {
    let opts = Options::from_invocation(inv, identify)?;
    if opts.test_readability {
        assert_readable(Path::new(&opts.input))?;
    }
    assert_readable(&opts.map)?;
    crate::compare_metrics::check_writable(&opts.output.to_string_lossy())?;
    assert_readable(&opts.reference)?;
    let mut reads = vec![PathBuf::from(&opts.input), opts.map.clone()];
    reads.extend(crate::indexed_fasta::files_read(&opts.reference));
    let index = index_path(&opts.output);
    registry::check_writable([opts.output.as_path(), index.as_path()], &reads)?;
    let map = Arc::new(HaplotypeMap::read(&opts.map)?);
    let uri = file_uri(&inv.input)?;
    let cram = identify && crate::cram::is_cram(&inv.input);
    inv.read_whole(&inv.input, |header| {
        build(opts, Arc::clone(&map), header, &uri, cram)
    })
}

#[cfg(test)]
mod tests;
