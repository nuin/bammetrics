//! `GtcToVcf`, mirroring Picard 3.5.0 (`picard.arrays.GtcToVcf`).
//!
//! Converts an Illumina `.gtc` file into a sorted, indexed VCF/VCF.GZ/BCF using
//! an Extended Illumina Manifest (`.extended.csv`), cluster file (`.egt`),
//! Bead Pool Manifest (`.bpm`), and Build 37 (`AS:GRCh37`) reference sequence.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::arrays::bpm::IlluminaBpmFile;
use crate::arrays::egt::InfiniumEgtFile;
use crate::arrays::gtc::{AA_CALL, AB_CALL, BB_CALL, GtcRecord, InfiniumGtcFile, NO_CALL};
use crate::arrays::manifest::{ExtendedIlluminaManifest, ExtendedManifestRecord};
use crate::error::{Error, Result};
use crate::indexed_fasta::{self, Opened};
use crate::java::decimal_format_three;
use crate::metric::ToolOutput;
use crate::registry::{Invocation, Opt, Tool, check_writable};
use crate::vcf::{Contig, VcfHeader, VcfLines, format_vcf_double};
use crate::vcf_writer::{VcfOptions, VcfWriter, index_path};

/// The 23 Illumina control probe categories emitted as VCF header lines
/// (`ArraysControlInfo.CONTROL_INFO`).
const CONTROL_INFO: [(&str, &str); 23] = [
    ("DNP(High)", "Staining"),
    ("DNP(Bgnd)", "Staining"),
    ("Biotin(High)", "Staining"),
    ("Biotin(Bgnd)", "Staining"),
    ("Extension(A)", "Extension"),
    ("Extension(T)", "Extension"),
    ("Extension(C)", "Extension"),
    ("Extension(G)", "Extension"),
    ("TargetRemoval", "TargetRemoval"),
    ("Hyb(High)", "Hybridization"),
    ("Hyb(Medium)", "Hybridization"),
    ("Hyb(Low)", "Hybridization"),
    ("String(PM)", "Stringency"),
    ("String(MM)", "Stringency"),
    ("NSB(Bgnd)Red", "Non-SpecificBinding"),
    ("NSB(Bgnd)Purple", "Non-SpecificBinding"),
    ("NSB(Bgnd)Blue", "Non-SpecificBinding"),
    ("NSB(Bgnd)Green", "Non-SpecificBinding"),
    ("NP(A)", "Non-Polymorphic"),
    ("NP(T)", "Non-Polymorphic"),
    ("NP(C)", "Non-Polymorphic"),
    ("NP(G)", "Non-Polymorphic"),
    ("Restore", "Restoration"),
];

const GT_NAMES: [&str; 3] = ["AA", "AB", "BB"];

pub const TOOL: Tool = Tool {
    name: "GtcToVcf",
    summary: "converts an Illumina GTC file into a sorted VCF/VCF.GZ/BCF using an Extended \
              Illumina Manifest (.extended.csv), cluster file (.egt), Bead Pool Manifest (.bpm), \
              and GRCh37 reference sequence, as Picard's GtcToVcf does. Best effort (tier D).",
    options: &[
        Opt::path(&["INPUT", "I"], "GTC file to be converted.").required(),
        Opt::path(&["OUTPUT", "O"], "The output VCF file to write.")
            .written()
            .required(),
        Opt::path(
            &["EXTENDED_ILLUMINA_MANIFEST", "MANIFEST"],
            "An Extended Illumina Manifest file (.extended.csv).",
        )
        .required(),
        Opt::path(&["CLUSTER_FILE", "CF"], "An Illumina cluster file (.egt).").required(),
        Opt::path(
            &["ILLUMINA_BEAD_POOL_MANIFEST_FILE", "BPM_FILE"],
            "The Illumina Bead Pool Manifest (.bpm) file.",
        )
        .required(),
        Opt::path(
            &["REFERENCE_SEQUENCE", "R"],
            "Reference sequence FASTA (requires .dict with AS:GRCh37).",
        )
        .required(),
        Opt::text(&["SAMPLE_ALIAS"], "The sample alias.").required(),
        Opt::text(
            &["EXPECTED_GENDER", "E_GENDER"],
            "The expected gender for this sample.",
        ),
        Opt::text(
            &["PIPELINE_VERSION"],
            "The version of the pipeline used to generate this VCF.",
        ),
        Opt::int(
            &["ANALYSIS_VERSION_NUMBER"],
            "The analysis version of the data used to generate this VCF.",
        ),
        Opt::path(
            &["GENDER_GTC", "G_GTC"],
            "Optional GTC file generated to optimize gender calling.",
        ),
        Opt::path(
            &["FINGERPRINT_GENOTYPES_VCF_FILE", "FP_VCF"],
            "Optional fingerprint VCF for this sample.",
        ),
        Opt::bool(
            &["DO_NOT_ALLOW_CALLS_ON_ZEROED_OUT_ASSAYS"],
            "Fail if a call is found on an assay zeroed out in the cluster file (default false).",
        ),
        Opt::int(
            &["COMPRESSION_LEVEL"],
            "Compression level for compressed VCF outputs, 0 to 9 (default 5).",
        ),
        Opt::bool(
            &["CREATE_INDEX"],
            "Create a tabix/tribble index beside the output VCF (always indexed, as in Picard).",
        ),
        Opt::bool(
            &["CREATE_MD5_FILE"],
            "Create an MD5 digest file alongside the output VCF (default false).",
        ),
        Opt::ignored(
            &["MAX_RECORDS_IN_RAM"],
            "variants are sorted in memory by contig and position",
        ),
        Opt::ignored(&["TMP_DIR"], "variants are sorted in memory").repeated(),
        crate::registry::STRINGENCY_NO_RECORDS,
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
    ],
    run,
    collector: None,
    status: None,
};

fn remove_extension(name: &str) -> &str {
    match name.rfind('.') {
        Some(idx) => &name[..idx],
        None => name,
    }
}

fn absolute_path(path: &Path) -> String {
    if path.is_absolute() {
        path.to_string_lossy().into_owned()
    } else if let Ok(cwd) = std::env::current_dir() {
        cwd.join(path).to_string_lossy().into_owned()
    } else {
        path.to_string_lossy().into_owned()
    }
}

fn format_float_for_vcf(value: f32) -> String {
    if value.is_nan() || value.is_infinite() {
        ".".to_owned()
    } else {
        decimal_format_three(f64::from(value))
    }
}

fn read_fingerprint_sex(fp_vcf: Option<&Path>) -> Result<String> {
    let Some(path) = fp_vcf else {
        return Ok("Unknown".to_owned());
    };
    let reader = VcfLines::open(path)?;
    let mut header_text = String::new();
    reader
        .header()
        .each_line(&mut |piece| {
            header_text.push_str(piece);
            Ok(())
        })
        .map_err(|source| Error::Input {
            path: path.to_path_buf(),
            source,
        })?;
    for line in header_text.lines() {
        if let Some(val) = line.strip_prefix("##gender=") {
            let trimmed = val.trim();
            return match trimmed {
                "Male" | "Female" | "Unknown" => Ok(trimmed.to_owned()),
                other => Err(Error::Metric(format!(
                    "Unrecognized gender '{other}' in fingerprint VCF {}",
                    path.display()
                ))),
            };
        }
    }
    Ok("Unknown".to_owned())
}

fn run(inv: &Invocation) -> Result<ToolOutput> {
    let input = Path::new(
        inv.get("INPUT")
            .ok_or_else(|| Error::Usage("INPUT is required".to_owned()))?,
    );
    let output = Path::new(
        inv.get("OUTPUT")
            .ok_or_else(|| Error::Usage("OUTPUT is required".to_owned()))?,
    );
    let manifest_path = Path::new(
        inv.get("EXTENDED_ILLUMINA_MANIFEST")
            .ok_or_else(|| Error::Usage("EXTENDED_ILLUMINA_MANIFEST is required".to_owned()))?,
    );
    let cluster_path = Path::new(
        inv.get("CLUSTER_FILE")
            .ok_or_else(|| Error::Usage("CLUSTER_FILE is required".to_owned()))?,
    );
    let bpm_path =
        Path::new(inv.get("ILLUMINA_BEAD_POOL_MANIFEST_FILE").ok_or_else(|| {
            Error::Usage("ILLUMINA_BEAD_POOL_MANIFEST_FILE is required".to_owned())
        })?);
    let reference_path = inv
        .reference()
        .ok_or_else(|| Error::Usage("REFERENCE_SEQUENCE is required".to_owned()))?;
    let sample_alias = inv
        .get("SAMPLE_ALIAS")
        .ok_or_else(|| Error::Usage("SAMPLE_ALIAS is required".to_owned()))?;
    let expected_gender = inv.get("EXPECTED_GENDER");
    let pipeline_version = inv.get("PIPELINE_VERSION");
    let analysis_version_number: Option<i32> = inv.parse_opt("ANALYSIS_VERSION_NUMBER")?;
    let gender_gtc_path = inv.get("GENDER_GTC").map(Path::new);
    let fp_vcf_path = inv.get("FINGERPRINT_GENOTYPES_VCF_FILE").map(Path::new);
    let disallow_zeroed = inv.flag("DO_NOT_ALLOW_CALLS_ON_ZEROED_OUT_ASSAYS", false)?;
    let create_md5 = inv.flag("CREATE_MD5_FILE", false)?;
    let compression_level: i64 = inv.parse("COMPRESSION_LEVEL", 5)?;
    let compression_level = u8::try_from(compression_level)
        .ok()
        .filter(|&l| l <= 9)
        .ok_or_else(|| {
            Error::Usage(format!(
                "COMPRESSION_LEVEL={compression_level}: expected 0 to 9"
            ))
        })?;

    // Check output and index writability.
    let idx_path = index_path(output);
    let mut targets = vec![output, idx_path.as_path()];
    let md5_path = PathBuf::from(format!("{}.md5", output.display()));
    if create_md5 {
        targets.push(md5_path.as_path());
    }
    check_writable(targets, &inv.inputs)?;

    // Open reference and validate dictionary has AS=GRCh37 on sequence 0.
    let dict_header = match indexed_fasta::open(reference_path)? {
        Opened::Indexed(f) => f.dictionary().cloned(),
        Opened::Unindexed { dictionary } => dictionary,
    }
    .ok_or_else(|| Error::Reference {
        path: reference_path.to_path_buf(),
        message: "Sequence dictionary (.dict) is required for GtcToVcf".to_owned(),
    })?;
    let first_seq = dict_header
        .sequences
        .first()
        .ok_or_else(|| Error::Reference {
            path: reference_path.to_path_buf(),
            message: "Sequence dictionary has no sequences".to_owned(),
        })?;
    let assembly = first_seq
        .attributes
        .iter()
        .find(|(k, _)| k == "AS")
        .map(|(_, v)| v.as_str())
        .ok_or_else(|| {
            Error::Usage("Assembly tag ('AS') is required in the sequence dictionary).".to_owned())
        })?;
    if assembly != "GRCh37" {
        return Err(Error::Usage(format!(
            "The selected reference sequence ('{assembly}') is not supported.  This tool is \
             currently only implemented to support NCBI Build 37 / HG19 Reference Sequence."
        )));
    }

    let contig_order: HashMap<String, usize> = dict_header
        .sequences
        .iter()
        .enumerate()
        .map(|(i, s)| (s.name.clone(), i))
        .collect();
    let vcf_dict: Arc<crate::vcf::Dictionary> = Arc::new(
        dict_header
            .sequences
            .iter()
            .map(|s| Contig {
                name: s.name.clone(),
                length: Some(i64::from(s.length)),
            })
            .collect(),
    );

    let fp_sex = read_fingerprint_sex(fp_vcf_path)?;
    let bpm = IlluminaBpmFile::read(bpm_path)?;
    let gtc_gender = match gender_gtc_path {
        Some(p) => InfiniumGtcFile::read_with_bpm(p, &bpm)?.gender,
        None => None,
    };
    let gtc = InfiniumGtcFile::read_with_bpm(input, &bpm)?;
    let egt = InfiniumEgtFile::read(cluster_path)?;
    let manifest = ExtendedIlluminaManifest::read(manifest_path)?;

    // Validate GTC manifest name matches Extended Manifest descriptor file name.
    let gtc_manifest_raw = gtc.snp_manifest.as_deref().unwrap_or("");
    let illumina_manifest_raw = manifest.descriptor_file_name.as_deref().unwrap_or("");
    let gtc_manifest_name = remove_extension(gtc_manifest_raw);
    let illumina_manifest_name = remove_extension(illumina_manifest_raw);
    if !gtc_manifest_name.eq_ignore_ascii_case(illumina_manifest_name) {
        return Err(Error::Metric(format!(
            "The GTC's manifest name {gtc_manifest_name} does not match the Illumina manifest \
             name {illumina_manifest_name}"
        )));
    }

    let input_name = input
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    let chip_well_barcode = remove_extension(&input_name).to_owned();

    // Build all VCF variant records and count zeroed-out assays.
    let mut num_zeroed_out_assays: i32 = 0;
    let mut records: Vec<(usize, i32, String)> = Vec::with_capacity(manifest.records.len());

    for (gtc_index, rec) in manifest.records.iter().enumerate() {
        let &egt_index = egt.rs_name_to_index.get(&rec.base.name).ok_or_else(|| {
            Error::Metric(format!(
                "Found no record in cluster file for manifest entry '{}'",
                rec.base.name
            ))
        })?;
        if egt.total_score[egt_index] == 0.0 {
            num_zeroed_out_assays += 1;
        }
        if !rec.is_fail() {
            let gtc_rec = gtc.record(gtc_index).ok_or_else(|| {
                Error::Metric(format!(
                    "GTC file missing record at index {gtc_index} for '{}'",
                    rec.base.name
                ))
            })?;
            let &c_idx = contig_order.get(&rec.b37_chr).ok_or_else(|| {
                Error::Metric(format!(
                    "Contig '{}' not found in reference sequence dictionary",
                    rec.b37_chr
                ))
            })?;
            let pos = rec.b37_pos.ok_or_else(|| {
                Error::Metric(format!(
                    "Passing manifest record '{}' missing build37Pos",
                    rec.base.name
                ))
            })?;
            let line = build_vcf_record(rec, &gtc_rec, &egt, egt_index, disallow_zeroed)?;
            records.push((c_idx, pos, line));
        }
    }

    // Sort stably by (contig_index, position), matching VariantContextComparator + SortingCollection.
    records.sort_by_key(|&(c_idx, pos, _)| (c_idx, pos));

    let num_calls = gtc.num_calls;
    let num_snps = gtc.number_of_snps;
    let call_rate = f64::from(num_calls) / f64::from(num_snps - num_zeroed_out_assays);

    let header = build_vcf_header(
        &manifest,
        &gtc,
        gtc_gender.as_deref(),
        &fp_sex,
        manifest_path,
        cluster_path,
        reference_path,
        &dict_header,
        &chip_well_barcode,
        sample_alias,
        expected_gender,
        pipeline_version,
        analysis_version_number,
        call_rate,
    )?;

    let mut writer = VcfWriter::create_indexed_by(
        output,
        Arc::new(header),
        VcfOptions {
            compression_level,
            threads: inv.threads,
            index: true,
            md5: create_md5,
        },
        Some(vcf_dict),
    )?;
    for (_, _, line) in &records {
        writer.write_encoded(line)?;
    }
    writer.finish()?;

    Ok(ToolOutput::NONE)
}

fn build_vcf_record(
    rec: &ExtendedManifestRecord,
    gtc_rec: &GtcRecord,
    egt: &InfiniumEgtFile,
    egt_index: usize,
    disallow_zeroed: bool,
) -> Result<String> {
    let ref_allele = &rec.snp_ref_allele;
    let a = &rec.snp_allele_a;
    let b = &rec.snp_allele_b;

    if a.eq_ignore_ascii_case(b) {
        return Err(Error::Metric(format!(
            "Found same allele ({a}) for A and B "
        )));
    }

    let mut assay_alleles: Vec<&str> = Vec::with_capacity(3);
    assay_alleles.push(ref_allele.as_str());
    let a_is_ref = a.eq_ignore_ascii_case(ref_allele);
    let b_is_ref = b.eq_ignore_ascii_case(ref_allele);
    if !a_is_ref {
        assay_alleles.push(a.as_str());
    }
    if !b_is_ref {
        assay_alleles.push(b.as_str());
    }

    let idx_a = assay_alleles
        .iter()
        .position(|x| x.eq_ignore_ascii_case(a))
        .expect("allele A present");
    let idx_b = assay_alleles
        .iter()
        .position(|x| x.eq_ignore_ascii_case(b))
        .expect("allele B present");

    let (gt_str, called_indices): (String, Option<(usize, usize)>) = match gtc_rec.genotype {
        NO_CALL => ("./.".to_owned(), None),
        AA_CALL => (format!("{idx_a}/{idx_a}"), Some((idx_a, idx_a))),
        AB_CALL => (format!("{idx_a}/{idx_b}"), Some((idx_a, idx_b))),
        BB_CALL => (format!("{idx_b}/{idx_b}"), Some((idx_b, idx_b))),
        other => {
            return Err(Error::Metric(format!(
                "Unexpected genotype call [{other}] for SNP: {}",
                rec.base.name
            )));
        }
    };

    // Filters (alphabetical TreeSet order).
    let mut filters: BTreeSet<&str> = BTreeSet::new();
    if egt.total_score[egt_index] == 0.0 {
        filters.insert("ZEROED_OUT_ASSAY");
        if called_indices.is_some() && disallow_zeroed {
            return Err(Error::Metric(format!(
                "Found a call (genotype: {gt_str}) on a zeroed out Assay!!"
            )));
        }
    }
    if rec.is_dupe() {
        filters.insert("DUPE");
    }
    if assay_alleles.len() > 2 {
        filters.insert("TRIALLELIC");
    }
    let filter_col = if filters.is_empty() {
        ".".to_owned()
    } else {
        filters.into_iter().collect::<Vec<_>>().join(";")
    };

    // INFO map (BTreeMap ensures exact alphabetical VCFEncoder key order).
    let mut info: BTreeMap<String, String> = BTreeMap::new();

    // VariantContextUtils.calculateChromosomeCounts(builder, false)
    let an = if called_indices.is_some() { 2 } else { 0 };
    info.insert("AN".to_owned(), an.to_string());
    if assay_alleles.len() > 1 {
        let mut acs = Vec::with_capacity(assay_alleles.len() - 1);
        let mut afs = Vec::with_capacity(assay_alleles.len() - 1);
        for alt_idx in 1..assay_alleles.len() {
            let count = match called_indices {
                Some((i1, i2)) => usize::from(i1 == alt_idx) + usize::from(i2 == alt_idx),
                None => 0,
            };
            acs.push(count.to_string());
            let af = if an > 0 {
                count as f64 / an as f64
            } else {
                0.0
            };
            afs.push(format_vcf_double(af));
        }
        info.insert("AC".to_owned(), acs.join(","));
        info.insert("AF".to_owned(), afs.join(","));
    }

    // Allele A / B with trailing '*' when matching reference (htsjdk Allele.toString).
    info.insert(
        "ALLELE_A".to_owned(),
        if a_is_ref { format!("{a}*") } else { a.clone() },
    );
    info.insert(
        "ALLELE_B".to_owned(),
        if b_is_ref { format!("{b}*") } else { b.clone() },
    );
    info.insert(
        "ILLUMINA_STRAND".to_owned(),
        rec.base.ilmn_strand.as_str().to_owned(),
    );
    info.insert("PROBE_A".to_owned(), rec.base.allele_a_probe_seq.clone());
    info.insert(
        "PROBE_B".to_owned(),
        rec.base
            .allele_b_probe_seq
            .as_deref()
            .unwrap_or(".")
            .to_owned(),
    );
    if let Some(bs) = rec.base.bead_set_id {
        info.insert("BEADSET_ID".to_owned(), bs.to_string());
    }
    info.insert("ILLUMINA_CHR".to_owned(), rec.base.chr().to_owned());
    info.insert("ILLUMINA_POS".to_owned(), rec.base.position.to_string());
    info.insert("ILLUMINA_BUILD".to_owned(), rec.base.genome_build.clone());
    info.insert(
        "SOURCE".to_owned(),
        rec.base.source.replace(';', ",").replace(' ', "_"),
    );
    info.insert(
        "GC_SCORE".to_owned(),
        format_float_for_vcf(egt.total_score[egt_index]),
    );

    for (ord, gt_name) in GT_NAMES.iter().enumerate() {
        let n = egt.n[egt_index][ord];
        let dev_r = egt.dev_r[egt_index][ord];
        let mean_r = egt.mean_r[egt_index][ord];
        let dev_t = egt.dev_theta[egt_index][ord];
        let mean_t = egt.mean_theta[egt_index][ord];
        let (mean_x, mean_y, dev_x, dev_y) = polar_to_euclidean(mean_r, dev_r, mean_t, dev_t);

        info.insert(format!("N_{gt_name}"), n.to_string());
        info.insert(format!("devR_{gt_name}"), format_float_for_vcf(dev_r));
        info.insert(format!("meanR_{gt_name}"), format_float_for_vcf(mean_r));
        info.insert(format!("devTHETA_{gt_name}"), format_float_for_vcf(dev_t));
        info.insert(format!("meanTHETA_{gt_name}"), format_float_for_vcf(mean_t));
        info.insert(format!("devX_{gt_name}"), format_float_for_vcf(dev_x));
        info.insert(format!("meanX_{gt_name}"), format_float_for_vcf(mean_x));
        info.insert(format!("devY_{gt_name}"), format_float_for_vcf(dev_y));
        info.insert(format!("meanY_{gt_name}"), format_float_for_vcf(mean_y));
    }

    if let Some(ref rsid) = rec.rs_id
        && !rsid.is_empty()
    {
        info.insert("refSNP".to_owned(), rsid.clone());
    }

    let info_col: String = info
        .iter()
        .map(|(k, v)| format!("{k}={v}"))
        .collect::<Vec<_>>()
        .join(";");

    let alt_col = if assay_alleles.len() <= 1 {
        ".".to_owned()
    } else {
        assay_alleles[1..].join(",")
    };

    // FORMAT: GT first, then alphabetical BAF:IGC:LRR:NORMX:NORMY:R:THETA:X:Y.
    let sample_col = format!(
        "{gt_str}:{}:{}:{}:{}:{}:{}:{}:{}:{}",
        format_float_for_vcf(gtc_rec.b_allele_freq),
        format_float_for_vcf(gtc_rec.genotype_score),
        format_float_for_vcf(gtc_rec.log_r_ratio),
        format_float_for_vcf(gtc_rec.normalized_x_intensity),
        format_float_for_vcf(gtc_rec.normalized_y_intensity),
        format_float_for_vcf(gtc_rec.r_ilmn),
        format_float_for_vcf(gtc_rec.theta_ilmn),
        gtc_rec.raw_x_intensity,
        gtc_rec.raw_y_intensity,
    );

    let pos = rec.b37_pos.expect("position validated");
    Ok(format!(
        "{}\t{pos}\t{}\t{ref_allele}\t{alt_col}\t.\t{filter_col}\t{info_col}\t\
         GT:BAF:IGC:LRR:NORMX:NORMY:R:THETA:X:Y\t{sample_col}",
        rec.b37_chr, rec.base.name
    ))
}

/// Exact port of `GtcToVcf.polarToEuclidean` (Manhattan distance conversion).
pub(crate) fn polar_to_euclidean(
    r: f32,
    r_deviation: f32,
    theta: f32,
    theta_deviation: f32,
) -> (f32, f32, f32, f32) {
    let theta_var = f64::from(theta_deviation).powf(2.0);
    let r_var = f64::from(r_deviation).powf(2.0);
    let half_pi = std::f64::consts::PI / 2.0;
    let normalized_theta = half_pi * f64::from(theta);
    let r_over_x = 1.0 + normalized_theta.tan();

    let theta_var_factor_x =
        -(half_pi * f64::from(r)) * (r_over_x * normalized_theta.cos()).powf(-2.0);
    let r_var_factor_x = 1.0 / r_over_x;
    let var_x = (theta_var_factor_x.powf(2.0) * theta_var) + (r_var_factor_x.powf(2.0) * r_var);

    let theta_var_factor_y = -theta_var_factor_x;
    let r_var_factor_y = 1.0 - r_var_factor_x;
    let var_y = (theta_var_factor_y.powf(2.0) * theta_var) + (r_var_factor_y.powf(2.0) * r_var);

    let mean_x = f64::from(r) / r_over_x;
    let mean_y = f64::from(r) - mean_x;
    let dev_x = var_x.powf(0.5);
    let dev_y = var_y.powf(0.5);
    (mean_x as f32, mean_y as f32, dev_x as f32, dev_y as f32)
}

#[allow(clippy::too_many_arguments)]
fn build_vcf_header(
    manifest: &ExtendedIlluminaManifest,
    gtc: &InfiniumGtcFile,
    gtc_gender: Option<&str>,
    fp_sex: &str,
    manifest_path: &Path,
    cluster_path: &Path,
    reference_path: &Path,
    dict_header: &crate::interval_ops::Header,
    chip_well_barcode: &str,
    sample_alias: &str,
    expected_gender: Option<&str>,
    pipeline_version: Option<&str>,
    analysis_version_number: Option<i32>,
    call_rate: f64,
) -> Result<VcfHeader> {
    let mut lines: Vec<String> = Vec::new();
    lines.push("##fileformat=VCFv4.2".to_owned());

    let mut meta: Vec<String> = Vec::new();
    meta.push(format!("##fileDate={}", format_utc_date()));
    meta.push("##source=GtcToVcf".to_owned());

    let descriptor = manifest.descriptor_file_name.as_deref().unwrap_or("");
    let array_type = remove_extension(descriptor);
    meta.push(format!("##arrayType={array_type}"));
    let manifest_name = manifest_path
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    meta.push(format!("##extendedManifestFile={manifest_name}"));
    meta.push(format!(
        "##extendedIlluminaManifestVersion={}",
        manifest.extended_manifest_version()
    ));
    meta.push(format!("##chipWellBarcode={chip_well_barcode}"));
    if let Some(av) = analysis_version_number {
        meta.push(format!("##analysisVersionNumber={av}"));
    }
    meta.push(format!("##sampleAlias={sample_alias}"));
    if let Some(eg) = expected_gender {
        meta.push(format!("##expectedGender={eg}"));
    }
    if let Some(pv) = pipeline_version {
        meta.push(format!("##pipelineVersion={pv}"));
    }

    // Control codes (23 entries).
    if let (Some(ctrl_x), Some(ctrl_y)) = (
        gtc.raw_control_x_intensities.as_deref(),
        gtc.raw_control_y_intensities.as_deref(),
    ) && ctrl_x.len() >= CONTROL_INFO.len()
        && ctrl_y.len() >= CONTROL_INFO.len()
    {
        let meas_count = ctrl_x.len() / CONTROL_INFO.len();
        for (i, (ctrl, cat)) in CONTROL_INFO.iter().enumerate() {
            let offset = i * meas_count;
            let red = ctrl_x[offset];
            let green = ctrl_y[offset];
            meta.push(format!("##{ctrl}={ctrl}|{cat}|{red}|{green}"));
        }
    }

    meta.push(format!("##fingerprintGender={fp_sex}"));
    let autocall_gender = gtc_gender.or(gtc.gender.as_deref()).unwrap_or("");
    meta.push(format!("##autocallGender={autocall_gender}"));
    if let Some(ref d) = gtc.auto_call_date {
        meta.push(format!("##autocallDate={d}"));
    }
    if let Some(ref d) = gtc.imaging_date {
        meta.push(format!("##imagingDate={d}"));
    }
    let cluster_name = cluster_path
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    meta.push(format!("##clusterFile={cluster_name}"));
    meta.push(format!("##manifestFile={descriptor}"));
    meta.push(format!("##content={manifest_name}"));
    if let Some(ref v) = gtc.auto_call_version {
        meta.push(format!("##autocallVersion={v}"));
    }
    meta.push(format!("##reference={}", absolute_path(reference_path)));
    meta.push(format!("##picardVersion={}", env!("CARGO_PKG_VERSION")));
    if let Some(r) = gtc.red_intensity_percentiles {
        meta.push(format!("##p95Red={}", r.p95));
    }
    if let Some(g) = gtc.green_intensity_percentiles {
        meta.push(format!("##p95Green={}", g.p95));
    }
    if let Some(ref s) = gtc.scanner_name {
        meta.push(format!("##scannerName={s}"));
    }
    meta.push(format!("##gtcCallRate={}", format_java_double(call_rate)));
    meta.push(
        "##gtcCallRateDetail=The gtcCallRate is the Call Rate reported in the Illumina GTC file, \
         corrected for the presence of Zeroed-Out SNPs"
            .to_owned(),
    );

    // FILTER lines.
    meta.push("##FILTER=<ID=DUPE,Description=\"Duplicate assays position.\">".to_owned());
    meta.push(
        "##FILTER=<ID=FAIL_REF,Description=\"Assay failed to map to reference.\">".to_owned(),
    );
    meta.push("##FILTER=<ID=TRIALLELIC,Description=\"Tri-allelic assay.\">".to_owned());
    meta.push(
        "##FILTER=<ID=ZEROED_OUT_ASSAY,Description=\"Assay Zeroed out (marked as uncallable) in \
         the Illumina Cluster File\">"
            .to_owned(),
    );

    // FORMAT lines.
    meta.push(
        "##FORMAT=<ID=BAF,Number=1,Type=Float,Description=\"B Allele Frequency\">".to_owned(),
    );
    meta.push("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">".to_owned());
    meta.push(
        "##FORMAT=<ID=IGC,Number=1,Type=Float,Description=\"Illumina GenCall Confidence Score\">"
            .to_owned(),
    );
    meta.push("##FORMAT=<ID=LRR,Number=1,Type=Float,Description=\"Log R Ratio\">".to_owned());
    meta.push(
        "##FORMAT=<ID=NORMX,Number=1,Type=Float,Description=\"Normalized X intensity\">".to_owned(),
    );
    meta.push(
        "##FORMAT=<ID=NORMY,Number=1,Type=Float,Description=\"Normalized Y intensity\">".to_owned(),
    );
    meta.push("##FORMAT=<ID=R,Number=1,Type=Float,Description=\"Normalized R value\">".to_owned());
    meta.push(
        "##FORMAT=<ID=THETA,Number=1,Type=Float,Description=\"Normalized Theta value\">".to_owned(),
    );
    meta.push("##FORMAT=<ID=X,Number=1,Type=Integer,Description=\"Raw X intensity\">".to_owned());
    meta.push("##FORMAT=<ID=Y,Number=1,Type=Integer,Description=\"Raw Y intensity\">".to_owned());

    // INFO lines.
    meta.push(
        "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes, for each \
         ALT allele, in the same order as listed\">"
            .to_owned(),
    );
    meta.push(
        "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele Frequency, for each ALT allele, \
         in the same order as listed\">"
            .to_owned(),
    );
    meta.push("##INFO=<ID=ALLELE_A,Number=1,Type=String,Description=\"A allele\">".to_owned());
    meta.push("##INFO=<ID=ALLELE_B,Number=1,Type=String,Description=\"B allele\">".to_owned());
    meta.push(
        "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called \
         genotypes\">"
            .to_owned(),
    );
    meta.push(
        "##INFO=<ID=BEADSET_ID,Number=1,Type=Integer,Description=\"Bead set ID for normalization\">"
            .to_owned(),
    );
    meta.push("##INFO=<ID=GC_SCORE,Number=1,Type=Float,Description=\"Gentrain Score\">".to_owned());
    meta.push(
        "##INFO=<ID=ILLUMINA_BUILD,Number=1,Type=String,Description=\"Genome Build in Illumina \
         manifest\">"
            .to_owned(),
    );
    meta.push(
        "##INFO=<ID=ILLUMINA_CHR,Number=1,Type=String,Description=\"Chromosome in Illumina \
         manifest\">"
            .to_owned(),
    );
    meta.push(
        "##INFO=<ID=ILLUMINA_POS,Number=1,Type=Integer,Description=\"Position in Illumina \
         manifest\">"
            .to_owned(),
    );
    meta.push(
        "##INFO=<ID=ILLUMINA_STRAND,Number=1,Type=String,Description=\"Probe strand\">".to_owned(),
    );
    meta.push(
        "##INFO=<ID=PROBE_A,Number=1,Type=String,Description=\"Probe base pair sequence\">"
            .to_owned(),
    );
    meta.push(
        "##INFO=<ID=PROBE_B,Number=1,Type=String,Description=\"Probe base pair sequence; not \
         missing for strand-ambiguous SNPs\">"
            .to_owned(),
    );
    meta.push("##INFO=<ID=SOURCE,Number=1,Type=String,Description=\"Probe source\">".to_owned());
    for gt_name in GT_NAMES {
        meta.push(format!(
            "##INFO=<ID=N_{gt_name},Number=1,Type=Integer,Description=\"Number of {gt_name} calls \
             in training set\">"
        ));
        meta.push(format!(
            "##INFO=<ID=devR_{gt_name},Number=1,Type=Float,Description=\"Standard deviation of \
             normalized R for {gt_name} cluster\">"
        ));
        meta.push(format!(
            "##INFO=<ID=devTHETA_{gt_name},Number=1,Type=Float,Description=\"Standard deviation of \
             normalized THETA for {gt_name} cluster\">"
        ));
        meta.push(format!(
            "##INFO=<ID=devX_{gt_name},Number=1,Type=Float,Description=\"Standard deviation of \
             normalized X for {gt_name} cluster\">"
        ));
        meta.push(format!(
            "##INFO=<ID=devY_{gt_name},Number=1,Type=Float,Description=\"Standard deviation of \
             normalized Y for {gt_name} cluster\">"
        ));
        meta.push(format!(
            "##INFO=<ID=meanR_{gt_name},Number=1,Type=Float,Description=\"Mean of normalized R for \
             {gt_name} cluster\">"
        ));
        meta.push(format!(
            "##INFO=<ID=meanTHETA_{gt_name},Number=1,Type=Float,Description=\"Mean of normalized \
             THETA for {gt_name} cluster\">"
        ));
        meta.push(format!(
            "##INFO=<ID=meanX_{gt_name},Number=1,Type=Float,Description=\"Mean of normalized X for \
             {gt_name} cluster\">"
        ));
        meta.push(format!(
            "##INFO=<ID=meanY_{gt_name},Number=1,Type=Float,Description=\"Mean of normalized Y for \
             {gt_name} cluster\">"
        ));
    }
    meta.push("##INFO=<ID=refSNP,Number=1,Type=String,Description=\"dbSNP rsID\">".to_owned());

    // Contig lines (keep dictionary order).
    let mut contigs: Vec<String> = Vec::with_capacity(dict_header.sequences.len());
    for seq in &dict_header.sequences {
        let mut s = format!("##contig=<ID={},length={}", seq.name, seq.length);
        if let Some((_, asmb)) = seq.attributes.iter().find(|(k, _)| k == "AS") {
            s.push_str(&format!(",assembly={asmb}"));
        }
        s.push('>');
        contigs.push(s);
    }

    // Sort non-contig metadata lines alphabetically by key (matching VCFHeader TreeSet ordering),
    // with ##contig lines inserted where "contig" sorts alphabetically.
    meta.sort();
    let mut inserted_contigs = false;
    for line in meta {
        if !inserted_contigs && line.as_str() > "##contig=" {
            lines.extend(contigs.iter().cloned());
            inserted_contigs = true;
        }
        lines.push(line);
    }
    if !inserted_contigs {
        lines.extend(contigs);
    }

    lines.push(format!(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{chip_well_barcode}"
    ));

    let raw = format!("{}\n", lines.join("\n"));
    VcfHeader::read(&mut raw.as_bytes()).map_err(Error::Metric)
}

fn format_java_double(v: f64) -> String {
    if v.is_nan() {
        return "NaN".to_owned();
    }
    if v.is_infinite() {
        return if v.is_sign_positive() {
            "Infinity".to_owned()
        } else {
            "-Infinity".to_owned()
        };
    }
    let s = format!("{v}");
    if !s.contains('.') && !s.contains('e') && !s.contains('E') {
        format!("{s}.0")
    } else {
        s
    }
}

fn format_utc_date() -> String {
    let secs = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_secs()) as i64;
    let days = secs.div_euclid(86_400);
    let rem = secs.rem_euclid(86_400);
    let hh = rem / 3600;
    let mm = (rem % 3600) / 60;
    let ss = rem % 60;
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146_096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = if m <= 2 { y + 1 } else { y };
    let wday = ["Thu", "Fri", "Sat", "Sun", "Mon", "Tue", "Wed"][days.rem_euclid(7) as usize];
    let mon = [
        "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
    ][(m - 1) as usize];
    format!("{wday} {mon} {d:02} {hh:02}:{mm:02}:{ss:02} UTC {year}")
}
