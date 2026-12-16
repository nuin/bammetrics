//! `CreateExtendedIlluminaManifest`, mirroring Picard 3.5.0
//! (`picard.arrays.illumina.CreateExtendedIlluminaManifest`).
//!
//! Takes a standard Illumina text manifest (`.csv`), a target Build 37
//! reference FASTA (with `.fai` and `.dict`), and optional cluster (`.egt`),
//! dbSNP (`.vcf`/`.vcf.gz`), and liftover chain + supported reference files.
//! Writes the extended manifest (`OUTPUT`), summary report (`REPORT_FILE`),
//! and optional bad-assays subset (`BAD_ASSAYS_FILE`) atomically.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use crate::arrays::bpm::RefStrand;
use crate::arrays::egt::InfiniumEgtFile;
use crate::arrays::manifest::{
    BUILD_37, EXTENDED_MANIFEST_CLUSTER_FILE_HEADER, EXTENDED_MANIFEST_DBSNP_FILE_HEADER,
    EXTENDED_MANIFEST_HEADERS, EXTENDED_MANIFEST_SUPPORTED_BUILD_HEADER,
    EXTENDED_MANIFEST_SUPPORTED_CHAIN_FILE_HEADER, EXTENDED_MANIFEST_SUPPORTED_REFERENCE_HEADER,
    EXTENDED_MANIFEST_TARGET_BUILD_HEADER, EXTENDED_MANIFEST_TARGET_REFERENCE_HEADER,
    EXTENDED_MANIFEST_VERSION_HEADER, ExtendedFlag, ExtendedManifestRecord, IlluminaManifest,
    RecordCreator,
};
use crate::cleanup::AtomicFile;
use crate::error::{Error, Result};
use crate::indexed_fasta::{self, IndexedFasta, Opened};
use crate::metric::ToolOutput;
use crate::registry::{Invocation, Opt, Tool, check_writable};
use crate::vcf::VcfLines;

const VERSION: &str = "2.0";

pub const TOOL: Tool = Tool {
    name: "CreateExtendedIlluminaManifest",
    summary: "creates an Extended Illumina Manifest (.extended.csv), summary report, and \
              optional bad-assays file from a standard Illumina text manifest (.csv) for use \
              by GtcToVcf, as Picard's CreateExtendedIlluminaManifest does. Best effort (tier D).",
    options: &[
        Opt::path(
            &["INPUT", "I"],
            "The text version of the Illumina .bpm file.",
        )
        .required(),
        Opt::path(&["OUTPUT", "O"], "The extended manifest (.csv) to write.")
            .written()
            .required(),
        Opt::path(&["REPORT_FILE", "RF"], "The report file to write.")
            .written()
            .required(),
        Opt::path(
            &["BAD_ASSAYS_FILE", "BAF"],
            "Optional subset file containing only unmappable assays.",
        )
        .written(),
        Opt::bool(
            &["FLAG_DUPLICATES", "FD"],
            "Flag duplicate passing assays at the same locus and alleles as DUPE using GenTrain \
             scores from CLUSTER_FILE (default true).",
        ),
        Opt::path(
            &["CLUSTER_FILE", "CF"],
            "Illumina cluster file (.egt) used to choose the best assay among duplicates.",
        ),
        Opt::path(
            &["DBSNP_FILE", "DBSNP"],
            "Reference dbSNP file in VCF format.",
        ),
        Opt::path(
            &["REFERENCE_SEQUENCE", "R"],
            "The reference sequence (FASTA) for the target genome build.",
        )
        .required(),
        Opt::text(
            &["TARGET_BUILD", "TB"],
            "The target genome build (default 37; only Build 37 is supported).",
        ),
        Opt::text(
            &["SUPPORTED_BUILD", "SB"],
            "A supported source build to lift over to TARGET_BUILD (repeat with -SR and -SC).",
        )
        .repeated(),
        Opt::path(
            &["SUPPORTED_REFERENCE_FILE", "SR"],
            "Reference FASTA for the corresponding SUPPORTED_BUILD.",
        )
        .repeated(),
        Opt::path(
            &["SUPPORTED_CHAIN_FILE", "SC"],
            "Liftover chain file mapping SUPPORTED_BUILD -> TARGET_BUILD.",
        )
        .repeated(),
        crate::registry::STRINGENCY_NO_RECORDS,
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
    ],
    run,
    collector: None,
    status: None,
};

fn absolute_path(path: &Path) -> String {
    if path.is_absolute() {
        path.to_string_lossy().into_owned()
    } else if let Ok(cwd) = std::env::current_dir() {
        cwd.join(path).to_string_lossy().into_owned()
    } else {
        path.to_string_lossy().into_owned()
    }
}

fn open_indexed_reference(path: &Path) -> Result<IndexedFasta> {
    match indexed_fasta::open(path)? {
        Opened::Indexed(fasta) => Ok(fasta),
        Opened::Unindexed { .. } => Err(Error::Reference {
            path: path.to_path_buf(),
            message: "reference FASTA requires a .fai index".to_owned(),
        }),
    }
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
    let report_file = Path::new(
        inv.get("REPORT_FILE")
            .ok_or_else(|| Error::Usage("REPORT_FILE is required".to_owned()))?,
    );
    let bad_assays_file = inv.get("BAD_ASSAYS_FILE").map(Path::new);
    let flag_duplicates = inv.flag("FLAG_DUPLICATES", true)?;
    let cluster_file = inv.get("CLUSTER_FILE").map(Path::new);
    let dbsnp_file = inv.get("DBSNP_FILE").map(Path::new);
    let reference_seq = inv
        .reference()
        .ok_or_else(|| Error::Usage("REFERENCE_SEQUENCE is required".to_owned()))?;
    let target_build = inv.get("TARGET_BUILD").unwrap_or(BUILD_37);
    let supported_builds: Vec<String> = inv.all("SUPPORTED_BUILD").to_vec();
    let supported_refs: Vec<PathBuf> = inv
        .all("SUPPORTED_REFERENCE_FILE")
        .iter()
        .map(PathBuf::from)
        .collect();
    let supported_chains: Vec<PathBuf> = inv
        .all("SUPPORTED_CHAIN_FILE")
        .iter()
        .map(PathBuf::from)
        .collect();

    // Validation matching customCommandLineValidation.
    if target_build != BUILD_37 {
        return Err(Error::Usage(
            "Currently this tool only supports Build 37".to_owned(),
        ));
    }
    if flag_duplicates && cluster_file.is_none() {
        return Err(Error::Usage(
            "In order to flag duplicates, a CLUSTER_FILE must be supplied".to_owned(),
        ));
    }
    if !supported_builds.is_empty() || !supported_refs.is_empty() || !supported_chains.is_empty() {
        if supported_builds.is_empty() || supported_refs.is_empty() || supported_chains.is_empty() {
            return Err(Error::Usage(
                "Parameters for 'SUPPORTED_BUILD', 'SUPPORTED_REFERENCE_FILE', and \
                 'SUPPORTED_CHAIN_FILE' must ALL be specified or not at all."
                    .to_owned(),
            ));
        }
        if supported_builds.len() != supported_refs.len() {
            return Err(Error::Usage(
                "The number of inputs for 'SUPPORTED_BUILD' does not match the number of inputs \
                 for 'SUPPORTED_REFERENCE_FILE'"
                    .to_owned(),
            ));
        }
        if supported_builds.len() != supported_chains.len() {
            return Err(Error::Usage(
                "The number of inputs for 'SUPPORTED_BUILD' does not match the number of inputs \
                 for 'SUPPORTED_CHAIN_FILE'"
                    .to_owned(),
            ));
        }
    }

    let mut targets = vec![output, report_file];
    if let Some(baf) = bad_assays_file {
        targets.push(baf);
    }
    check_writable(targets, &inv.inputs)?;

    // Open target and supported references + chains.
    let mut ref_map: HashMap<String, IndexedFasta> = HashMap::new();
    let mut chain_map: HashMap<String, PathBuf> = HashMap::new();
    ref_map.insert(
        target_build.to_owned(),
        open_indexed_reference(reference_seq)?,
    );
    for i in 0..supported_builds.len() {
        let b = supported_builds[i].clone();
        ref_map.insert(b.clone(), open_indexed_reference(&supported_refs[i])?);
        chain_map.insert(b, supported_chains[i].clone());
    }

    let manifest = IlluminaManifest::read(input)?;
    let mut creator = RecordCreator::new(target_build.to_owned(), ref_map, &chain_map)?;

    // Phase 1: create records and collect SNP / indel intervals for dbSNP lookup.
    let mut records: Vec<ExtendedManifestRecord> = Vec::with_capacity(manifest.records.len());
    let mut snp_intervals: HashMap<String, Vec<(i32, i32)>> = HashMap::new();
    let mut indel_intervals: HashMap<String, Vec<(i32, i32)>> = HashMap::new();

    for rec in manifest.records.iter().cloned() {
        let ext = creator.create_record(rec)?;
        if !ext.is_fail()
            && let Some(pos) = ext.b37_pos
        {
            let length = ext.snp_allele_a.len().max(ext.snp_allele_b.len()) as i32;
            let interval = (pos, pos + length);
            if ext.base.is_snp() {
                snp_intervals
                    .entry(ext.b37_chr.clone())
                    .or_default()
                    .push(interval);
            } else {
                indel_intervals
                    .entry(ext.b37_chr.clone())
                    .or_default()
                    .push(interval);
            }
        }
        records.push(ext);
    }

    // Phase 2: build SNP and indel locus -> rsId maps from dbSNP VCF if supplied.
    let (snp_rsids, indel_rsids) = if let Some(dbsnp_path) = dbsnp_file {
        generate_locus_to_rsid_maps(dbsnp_path, &mut snp_intervals, &mut indel_intervals)?
    } else {
        (HashMap::new(), HashMap::new())
    };

    // Flag duplicates using EGT GenTrain scores.
    let dupe_indices = if flag_duplicates {
        let cf = cluster_file.expect("validated above");
        let egt = InfiniumEgtFile::read(cf)?;
        Some(flag_duplicates_by_egt(&records, &egt, cf)?)
    } else {
        None
    };

    // Phase 3: update records, accumulate statistics, and stage all outputs atomically.
    let mut stats = ManifestStatistics::new(target_build);
    let mut bad_records: Vec<usize> = Vec::new();

    for (idx, rec) in records.iter_mut().enumerate() {
        let locus = format!("{}.{}", rec.base.chr(), rec.base.position);
        let rs_id = if rec.base.is_snp() {
            snp_rsids.get(&locus).cloned()
        } else {
            indel_rsids.get(&locus).cloned()
        };
        rec.rs_id = rs_id;
        if rec.is_fail() {
            bad_records.push(idx);
        } else if let Some(ref dupes) = dupe_indices
            && dupes.contains(&rec.base.index)
        {
            rec.flag = ExtendedFlag::Dupe;
        }
        stats.update(rec);
    }

    let staged_out = AtomicFile::new(output);
    let staged_report = AtomicFile::new(report_file);
    let staged_baf = bad_assays_file.map(AtomicFile::new);

    // Write extended manifest CSV.
    {
        let out_err = |source| Error::Output {
            path: output.to_path_buf(),
            source,
        };
        let mut writer = BufWriter::new(staged_out.create().map_err(out_err)?);
        write_extended_headers(
            &manifest,
            target_build,
            reference_seq,
            cluster_file,
            dbsnp_file,
            &supported_builds,
            &supported_refs,
            &supported_chains,
            &mut writer,
        )
        .map_err(out_err)?;
        for rec in &records {
            writeln!(writer, "{}", rec.line()).map_err(out_err)?;
        }
        writer.flush().map_err(out_err)?;
    }

    // Write optional BAD_ASSAYS_FILE.
    if let (Some(baf_path), Some(staged)) = (bad_assays_file, &staged_baf) {
        let out_err = |source| Error::Output {
            path: baf_path.to_path_buf(),
            source,
        };
        let mut writer = BufWriter::new(staged.create().map_err(out_err)?);
        writeln!(
            writer,
            "## The following assays were marked by CreateExtendedIlluminaManifest as Unparseable \
             (input file: {})",
            absolute_path(input)
        )
        .map_err(out_err)?;
        writeln!(writer, "#IlmnId,Name,GenomeBuild,Chr,MapInfo,FailureFlag").map_err(out_err)?;
        for &idx in &bad_records {
            let rec = &records[idx];
            writeln!(
                writer,
                "{},{},{},{},{},{}",
                rec.base.ilmn_id,
                rec.base.name,
                rec.base.genome_build,
                rec.base.chr(),
                rec.base.position,
                rec.flag.as_str()
            )
            .map_err(out_err)?;
        }
        writer.flush().map_err(out_err)?;
    }

    // Write REPORT_FILE.
    {
        let out_err = |source| Error::Output {
            path: report_file.to_path_buf(),
            source,
        };
        let mut writer = BufWriter::new(staged_report.create().map_err(out_err)?);
        let out_name = output
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_default();
        let header = build_report_header(
            &out_name,
            input,
            flag_duplicates,
            cluster_file,
            creator.ref_strand_defined_in_manifest,
            &creator.unsupported_builds,
        );
        stats.write(&mut writer, &header).map_err(out_err)?;
        writer.flush().map_err(out_err)?;
    }

    // Commit all staged files together.
    staged_out.commit().map_err(|source| Error::Output {
        path: output.to_path_buf(),
        source,
    })?;
    if let (Some(baf_path), Some(staged)) = (bad_assays_file, staged_baf) {
        staged.commit().map_err(|source| Error::Output {
            path: baf_path.to_path_buf(),
            source,
        })?;
    }
    staged_report.commit().map_err(|source| Error::Output {
        path: report_file.to_path_buf(),
        source,
    })?;

    Ok(ToolOutput::NONE)
}

fn merge_intervals(map: &mut HashMap<String, Vec<(i32, i32)>>) {
    for list in map.values_mut() {
        list.sort_unstable();
        let mut merged: Vec<(i32, i32)> = Vec::with_capacity(list.len());
        for (s, e) in list.drain(..) {
            if let Some(last) = merged.last_mut()
                && s <= last.1
            {
                if e > last.1 {
                    last.1 = e;
                }
                continue;
            }
            merged.push((s, e));
        }
        *list = merged;
    }
}

fn overlaps_any(intervals: &[(i32, i32)], start: i32, end: i32) -> bool {
    // `intervals` is sorted and disjoint. Find first interval with `interval.end >= start`.
    let idx = intervals.partition_point(|&(_, e)| e < start);
    intervals.get(idx).is_some_and(|&(s, _)| s <= end)
}

fn generate_locus_to_rsid_maps(
    dbsnp_path: &Path,
    snp_intervals: &mut HashMap<String, Vec<(i32, i32)>>,
    indel_intervals: &mut HashMap<String, Vec<(i32, i32)>>,
) -> Result<(HashMap<String, String>, HashMap<String, String>)> {
    merge_intervals(snp_intervals);
    merge_intervals(indel_intervals);

    let mut snp_map = HashMap::new();
    let mut indel_map = HashMap::new();
    let mut reader = VcfLines::open(dbsnp_path)?;
    let mut line = String::new();

    while reader.next_line(&mut line)? {
        let mut fields = line.split('\t');
        let Some(chrom) = fields.next() else { continue };
        let Some(pos_str) = fields.next() else {
            continue;
        };
        let Some(id_str) = fields.next() else {
            continue;
        };
        let Some(ref_allele) = fields.next() else {
            continue;
        };
        let _alt = fields.next();
        let _qual = fields.next();
        let _filter = fields.next();
        let info = fields.next().unwrap_or("");
        let Ok(start) = pos_str.parse::<i32>() else {
            continue;
        };
        let end = parse_info_end(info).unwrap_or_else(|| start + (ref_allele.len() as i32) - 1);
        let hit_snp = snp_intervals
            .get(chrom)
            .is_some_and(|iv| overlaps_any(iv, start, end));
        let hit_indel = indel_intervals
            .get(chrom)
            .is_some_and(|iv| overlaps_any(iv, start, end));
        if !hit_snp && !hit_indel {
            continue;
        }
        let id = id_str.to_owned();
        if hit_snp {
            for pos in start..=end {
                snp_map.insert(format!("{chrom}.{pos}"), id.clone());
            }
        }
        if hit_indel {
            for pos in start..=end {
                indel_map.insert(format!("{chrom}.{pos}"), id.clone());
            }
        }
    }

    Ok((snp_map, indel_map))
}

fn parse_info_end(info: &str) -> Option<i32> {
    for part in info.split(';') {
        if let Some(val) = part.strip_prefix("END=") {
            return val.parse::<i32>().ok();
        }
    }
    None
}

fn flag_duplicates_by_egt(
    records: &[ExtendedManifestRecord],
    egt: &InfiniumEgtFile,
    egt_path: &Path,
) -> Result<HashSet<usize>> {
    let mut coord_map: HashMap<String, Vec<usize>> = HashMap::new();
    for (idx, rec) in records.iter().enumerate() {
        if rec.is_fail() {
            continue;
        }
        let pos_str = rec
            .b37_pos
            .map_or_else(|| "null".to_owned(), |p| p.to_string());
        let mut key = format!("{}:{}.{}", rec.b37_chr, pos_str, rec.snp_ref_allele);
        if rec.snp_allele_a != rec.snp_ref_allele {
            key.push('.');
            key.push_str(&rec.snp_allele_a);
        }
        if rec.snp_allele_b != rec.snp_allele_a && rec.snp_allele_b != rec.snp_ref_allele {
            key.push('.');
            key.push_str(&rec.snp_allele_b);
        }
        coord_map.entry(key).or_default().push(idx);
    }

    let mut dupes = HashSet::new();
    for indices in coord_map.values() {
        if indices.len() <= 1 {
            continue;
        }
        // Choose the assay with the highest GenTrain score (first wins on tie,
        // matching Java Stream.max).
        let mut best_pos = 0usize;
        let mut best_score = f64::NEG_INFINITY;
        for (pos, &rec_idx) in indices.iter().enumerate() {
            let name = &records[rec_idx].base.name;
            let &egt_idx = egt.rs_name_to_index.get(name).ok_or_else(|| {
                Error::Metric(format!(
                    "{}: Assay '{name}' not found in cluster file",
                    egt_path.display()
                ))
            })?;
            let score = f64::from(egt.total_score[egt_idx]);
            if pos == 0 || score > best_score {
                best_score = score;
                best_pos = pos;
            }
        }
        for (pos, &rec_idx) in indices.iter().enumerate() {
            if pos != best_pos {
                dupes.insert(records[rec_idx].base.index);
            }
        }
    }
    Ok(dupes)
}

#[allow(clippy::too_many_arguments)]
fn write_extended_headers<W: Write>(
    manifest: &IlluminaManifest,
    target_build: &str,
    reference_seq: &Path,
    cluster_file: Option<&Path>,
    dbsnp_file: Option<&Path>,
    supported_builds: &[String],
    supported_refs: &[PathBuf],
    supported_chains: &[PathBuf],
    out: &mut W,
) -> std::io::Result<()> {
    let header = &manifest.header_contents;
    let num_columns = header.first().map_or(2, Vec::len);
    let last_row = header.last();

    if header.len() > 1 {
        for row in &header[..header.len() - 1] {
            let refs: Vec<&str> = row.iter().map(String::as_str).collect();
            add_header_line(out, num_columns, &refs)?;
        }
    }
    add_header_line(
        out,
        num_columns,
        &[EXTENDED_MANIFEST_VERSION_HEADER, VERSION],
    )?;
    add_header_line(
        out,
        num_columns,
        &[EXTENDED_MANIFEST_TARGET_BUILD_HEADER, target_build],
    )?;
    let ref_abs = absolute_path(reference_seq);
    add_header_line(
        out,
        num_columns,
        &[EXTENDED_MANIFEST_TARGET_REFERENCE_HEADER, &ref_abs],
    )?;
    if let Some(cf) = cluster_file {
        let cf_abs = absolute_path(cf);
        add_header_line(
            out,
            num_columns,
            &[EXTENDED_MANIFEST_CLUSTER_FILE_HEADER, &cf_abs],
        )?;
    }
    if let Some(dbsnp) = dbsnp_file {
        let dbsnp_abs = absolute_path(dbsnp);
        add_header_line(
            out,
            num_columns,
            &[EXTENDED_MANIFEST_DBSNP_FILE_HEADER, &dbsnp_abs],
        )?;
    }
    if !supported_builds.is_empty() {
        let mut b_fields = vec![EXTENDED_MANIFEST_SUPPORTED_BUILD_HEADER.to_owned()];
        let mut r_fields = vec![EXTENDED_MANIFEST_SUPPORTED_REFERENCE_HEADER.to_owned()];
        let mut c_fields = vec![EXTENDED_MANIFEST_SUPPORTED_CHAIN_FILE_HEADER.to_owned()];
        for i in 0..supported_builds.len() {
            b_fields.push(supported_builds[i].clone());
            r_fields.push(absolute_path(&supported_refs[i]));
            c_fields.push(absolute_path(&supported_chains[i]));
        }
        let b_refs: Vec<&str> = b_fields.iter().map(String::as_str).collect();
        let r_refs: Vec<&str> = r_fields.iter().map(String::as_str).collect();
        let c_refs: Vec<&str> = c_fields.iter().map(String::as_str).collect();
        add_header_line(out, num_columns, &b_refs)?;
        add_header_line(out, num_columns, &r_refs)?;
        add_header_line(out, num_columns, &c_refs)?;
    }
    if let Some(last) = last_row {
        let refs: Vec<&str> = last.iter().map(String::as_str).collect();
        add_header_line(out, num_columns, &refs)?;
    }
    add_header_line(out, num_columns, &["[Assay]"])?;

    let mut cols: Vec<&str> = manifest
        .assay_header_names
        .iter()
        .map(String::as_str)
        .collect();
    cols.extend_from_slice(EXTENDED_MANIFEST_HEADERS);
    writeln!(out, "{}", cols.join(","))
}

fn add_header_line<W: Write>(
    out: &mut W,
    num_columns: usize,
    fields: &[&str],
) -> std::io::Result<()> {
    let width = num_columns.max(fields.len());
    let mut padded = vec![""; width];
    padded[..fields.len()].copy_from_slice(fields);
    writeln!(out, "{}", padded.join(","))
}

fn build_report_header(
    out_name: &str,
    input: &Path,
    flag_duplicates: bool,
    cluster_file: Option<&Path>,
    ref_strand_defined: bool,
    unsupported_builds: &std::collections::BTreeSet<String>,
) -> String {
    let mut s = String::new();
    s.push_str(&format!(
        "CreateExtendedIlluminaManifest (version: {VERSION}) Report For: {out_name}\n"
    ));
    s.push_str(&format!("Generated on: {}\n", format_utc_date()));
    s.push_str(&format!(
        "Using Illumina Manifest: {}\n",
        absolute_path(input)
    ));
    if flag_duplicates {
        s.push_str("Duplicates were flagged\n");
    }
    if let Some(cf) = cluster_file {
        s.push_str(&format!("Using Illumina EGT: {}\n", absolute_path(cf)));
    }
    s.push('\n');
    if !ref_strand_defined || !unsupported_builds.is_empty() {
        s.push_str("NOTES / Warnings:\n");
        if !ref_strand_defined {
            s.push_str(
                "REF_STRAND was NOT defined in the manifest.  We have inferred it from sequence / \
                 strand information in the manifest.\n",
            );
        }
        if !unsupported_builds.is_empty() {
            let joined: Vec<&str> = unsupported_builds.iter().map(String::as_str).collect();
            s.push_str(
                "Records were found within the manifest on Genome Builds for which you have not \
                 provided liftover information.\n",
            );
            s.push_str(" They have been failed with the flag: UNSUPPORTED_GENOME_BUILD\n");
            s.push_str(&format!(
                " The following unexpected Genome Builds were found: {}\n",
                joined.join(", ")
            ));
        }
        s.push('\n');
    }
    s
}

/// Format current UTC time in Java `Date.toString()` shape (`Thu Jan 01 00:00:00 UTC 1970`).
fn format_utc_date() -> String {
    let secs = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_secs()) as i64;
    let days = secs.div_euclid(86_400);
    let rem = secs.rem_euclid(86_400);
    let hh = rem / 3600;
    let mm = (rem % 3600) / 60;
    let ss = rem % 60;
    // Civil date from Unix day (Howard Hinnant's algorithm).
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

struct ManifestStatistics {
    target_build: String,
    num_assays: usize,
    num_assays_flagged: usize,
    num_assays_duplicated: usize,

    num_snps: usize,
    num_snps_duplicated: usize,
    num_snps_flagged: usize,
    num_snps_illumina_flagged: usize,
    num_snp_probe_sequence_mismatch: usize,
    num_snp_missing_allele_b_probe_seq: usize,

    num_ambiguous_snps_on_pos_strand: usize,
    num_ambiguous_snps_on_neg_strand: usize,

    num_indels: usize,
    num_indels_duplicated: usize,
    num_indels_flagged: usize,
    num_indels_illumina_flagged: usize,
    num_indel_probe_sequence_mismatch: usize,
    num_indel_source_sequence_invalid: usize,
    num_indels_not_found: usize,
    num_indel_conflict: usize,

    num_on_target_build: usize,
    num_on_other_build: BTreeMap<String, usize>,
    num_on_unsupported_genome_build: usize,
    num_liftover_failed: usize,
    num_ref_strand_mismatch: usize,
}

impl ManifestStatistics {
    fn new(target_build: &str) -> Self {
        Self {
            target_build: target_build.to_owned(),
            num_assays: 0,
            num_assays_flagged: 0,
            num_assays_duplicated: 0,
            num_snps: 0,
            num_snps_duplicated: 0,
            num_snps_flagged: 0,
            num_snps_illumina_flagged: 0,
            num_snp_probe_sequence_mismatch: 0,
            num_snp_missing_allele_b_probe_seq: 0,
            num_ambiguous_snps_on_pos_strand: 0,
            num_ambiguous_snps_on_neg_strand: 0,
            num_indels: 0,
            num_indels_duplicated: 0,
            num_indels_flagged: 0,
            num_indels_illumina_flagged: 0,
            num_indel_probe_sequence_mismatch: 0,
            num_indel_source_sequence_invalid: 0,
            num_indels_not_found: 0,
            num_indel_conflict: 0,
            num_on_target_build: 0,
            num_on_other_build: BTreeMap::new(),
            num_on_unsupported_genome_build: 0,
            num_liftover_failed: 0,
            num_ref_strand_mismatch: 0,
        }
    }

    fn update(&mut self, rec: &ExtendedManifestRecord) {
        self.num_assays += 1;
        if rec.base.is_snp() {
            self.num_snps += 1;
        } else {
            self.num_indels += 1;
        }
        if rec.base.major_genome_build == self.target_build {
            self.num_on_target_build += 1;
        } else {
            *self
                .num_on_other_build
                .entry(rec.base.major_genome_build.clone())
                .or_insert(0) += 1;
        }
        if rec.flag == ExtendedFlag::UnsupportedGenomeBuild {
            self.num_on_unsupported_genome_build += 1;
        }
        if rec.flag == ExtendedFlag::LiftoverFailed {
            self.num_liftover_failed += 1;
        }
        if !rec.is_fail() {
            if rec.is_dupe() {
                self.num_assays_duplicated += 1;
                if rec.base.is_snp() {
                    self.num_snps_duplicated += 1;
                } else {
                    self.num_indels_duplicated += 1;
                }
            }
            if rec.base.is_ambiguous {
                if rec.base.ref_strand == RefStrand::Negative {
                    self.num_ambiguous_snps_on_neg_strand += 1;
                }
                if rec.base.ref_strand == RefStrand::Positive {
                    self.num_ambiguous_snps_on_pos_strand += 1;
                }
            }
        } else {
            self.num_assays_flagged += 1;
            if rec.base.is_snp() {
                self.num_snps_flagged += 1;
                match rec.flag {
                    ExtendedFlag::IlluminaFlagged => self.num_snps_illumina_flagged += 1,
                    ExtendedFlag::ProbeSequenceMismatch => {
                        self.num_snp_probe_sequence_mismatch += 1
                    }
                    ExtendedFlag::MissingAlleleBProbeseq => {
                        self.num_snp_missing_allele_b_probe_seq += 1
                    }
                    ExtendedFlag::UnsupportedGenomeBuild | ExtendedFlag::LiftoverFailed => {}
                    _ => {}
                }
            } else {
                self.num_indels_flagged += 1;
                match rec.flag {
                    ExtendedFlag::IlluminaFlagged => self.num_indels_illumina_flagged += 1,
                    ExtendedFlag::ProbeSequenceMismatch => {
                        self.num_indel_probe_sequence_mismatch += 1
                    }
                    ExtendedFlag::SourceSequenceInvalid => {
                        self.num_indel_source_sequence_invalid += 1
                    }
                    ExtendedFlag::IndelNotFound => self.num_indels_not_found += 1,
                    ExtendedFlag::IndelConflict => self.num_indel_conflict += 1,
                    ExtendedFlag::UnsupportedGenomeBuild | ExtendedFlag::LiftoverFailed => {}
                    _ => {}
                }
            }
        }
    }

    fn write<W: Write>(&self, out: &mut W, header: &str) -> std::io::Result<()> {
        write!(out, "{header}")?;
        writeln!(out, "Total Number of Assays: {}", self.num_assays)?;
        writeln!(
            out,
            "Number of Assays on Build {}: {}",
            self.target_build, self.num_on_target_build
        )?;
        let mut num_on_other_builds = 0usize;
        for (build, &count) in &self.num_on_other_build {
            writeln!(out, "Number of Assays on Build {build}: {count}")?;
            num_on_other_builds += count;
        }
        writeln!(
            out,
            "Number of Assays on unsupported genome build: {}",
            self.num_on_unsupported_genome_build
        )?;
        writeln!(
            out,
            "Number of Assays failing liftover: {}",
            self.num_liftover_failed
        )?;
        writeln!(out)?;

        let on_target_or_lifted = self.num_on_target_build
            + num_on_other_builds
                .saturating_sub(self.num_on_unsupported_genome_build + self.num_liftover_failed);
        writeln!(
            out,
            "Number of Assays on Build {} or successfully lifted over: {}",
            self.target_build, on_target_or_lifted
        )?;
        writeln!(
            out,
            "Number of Passing Assays: {}",
            self.num_assays - self.num_assays_flagged
        )?;
        writeln!(
            out,
            "Number of Duplicated Assays: {}",
            self.num_assays_duplicated
        )?;
        writeln!(out, "Number of Failing Assays: {}", self.num_assays_flagged)?;
        writeln!(out)?;

        writeln!(out, "Number of SNPs: {}", self.num_snps)?;
        writeln!(
            out,
            "Number of Passing SNPs: {}",
            self.num_snps - self.num_snps_flagged
        )?;
        writeln!(
            out,
            "Number of Duplicated SNPs: {}",
            self.num_snps_duplicated
        )?;
        writeln!(out)?;
        writeln!(out, "Number of Failing SNPs: {}", self.num_snps_flagged)?;
        writeln!(
            out,
            "Number of SNPs failed by Illumina: {}",
            self.num_snps_illumina_flagged
        )?;
        writeln!(
            out,
            "Number of SNPs failed for refStrand mismatch: {}",
            self.num_ref_strand_mismatch
        )?;
        writeln!(
            out,
            "Number of SNPs failed for missing AlleleB ProbeSeq: {}",
            self.num_snp_missing_allele_b_probe_seq
        )?;
        writeln!(
            out,
            "Number of SNPs failed for alleleA probe sequence mismatch: {}",
            self.num_snp_probe_sequence_mismatch
        )?;
        writeln!(
            out,
            "Number of ambiguous SNPs on Positive Strand: {}",
            self.num_ambiguous_snps_on_pos_strand
        )?;
        writeln!(
            out,
            "Number of ambiguous SNPs on Negative Strand: {}",
            self.num_ambiguous_snps_on_neg_strand
        )?;
        writeln!(out)?;

        writeln!(out, "Number of Indels: {}", self.num_indels)?;
        writeln!(
            out,
            "Number of Passing Indels: {}",
            self.num_indels - self.num_indels_flagged
        )?;
        writeln!(
            out,
            "Number of Duplicated Indels: {}",
            self.num_indels_duplicated
        )?;
        writeln!(out)?;
        writeln!(out, "Number of Failing Indels: {}", self.num_indels_flagged)?;
        writeln!(
            out,
            "Number of Indels failed by Illumina: {}",
            self.num_indels_illumina_flagged
        )?;
        writeln!(
            out,
            "Number of Indels failed for probe sequence mismatch: {}",
            self.num_indel_probe_sequence_mismatch
        )?;
        writeln!(
            out,
            "Number of Indels failed for source sequence invalid: {}",
            self.num_indel_source_sequence_invalid
        )?;
        writeln!(
            out,
            "Number of Indels not found: {}",
            self.num_indels_not_found
        )?;
        writeln!(
            out,
            "Number of Indels failed for conflict: {}",
            self.num_indel_conflict
        )
    }
}
