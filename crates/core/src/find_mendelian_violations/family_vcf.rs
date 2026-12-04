//! `VCF_DIR` of `FindMendelianViolations` (`writeAllViolations`): one VCF
//! per family, `IOUtil.makeFileNameSafe(FAMILY + ".vcf")` in the
//! directory, plain text, no index and no MD5.
//!
//! - The header is the input's lines (a line of equal text once) plus the
//!   `MV`, `AC_Orig`, `AF_Orig` and `AN_Orig` `##INFO` lines, written as
//!   htsjdk's `VCFWriter` writes them; its samples are mother, father and
//!   offspring of the trio the file was written for last.
//! - The records are the family's violations in `TreeSet` order of
//!   `VariantContextComparator` (contig by its place among the `##contig`
//!   lines, then start), the first found kept of two at one place; each
//!   with the genotypes of its own trio, a no-call for a header sample of
//!   another sibling.
//! - A file is planned for each trio whose three samples are in the VCF
//!   and differ, in PED order; a later trio of one file name replaces an
//!   earlier one, as Picard writes the file again. Picard 3.5.0 also writes
//!   one for every other PED row and fails on a founder row (docs/07).
//! - The files are staged under temporary names and renamed into place as
//!   one set ([`crate::split_sam::commit_all`]): a failure leaves none.

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use super::detector::{Trio, Violation, Violations, distinct};
use crate::error::{Error, Result};
use crate::vcf::{Count, SampleSubset, StructuredLine, VcfHeader};
use crate::vcf_writer::{VcfOptions, VcfWriter};

/// The four `##INFO` lines Picard adds, in its order.
fn added_lines() -> [StructuredLine; 4] {
    let info = |id: &str, number: Count, ty: &str, description: &str| StructuredLine::Info {
        id: id.to_owned(),
        number,
        ty: ty.to_owned(),
        description: description.to_owned(),
    };
    [
        info(
            "MV",
            Count::Fixed(1),
            "String",
            "Type of mendelian violation.",
        ),
        info("AC_Orig", Count::A, "Integer", "Original AC"),
        info("AF_Orig", Count::A, "Float", "Original AF"),
        info("AN_Orig", Count::Fixed(1), "Integer", "Original AN"),
    ]
}

/// One family file: its path and the trio whose samples head it.
struct File {
    path: PathBuf,
    trio: usize,
}

/// The family files of one run, planned before the first record.
pub struct Plan {
    /// The input's header with the four lines added.
    header: VcfHeader,
    trios: Vec<Trio>,
    files: Vec<File>,
    allow_missing: bool,
}

/// The files of `trios` in `dir`, over a VCF with `input` as its header.
pub fn plan(dir: &Path, trios: &[Trio], input: &VcfHeader, allow_missing: bool) -> Result<Plan> {
    let mut files: Vec<File> = Vec::new();
    let mut at: HashMap<String, usize> = HashMap::new();
    for (t, trio) in trios.iter().enumerate() {
        if distinct(trio).len() < 3 {
            continue;
        }
        let name = crate::split_sam::file_name_safe_text(&format!("{}.vcf", trio.family));
        match at.get(&name) {
            Some(&i) => files[i].trio = t,
            None => {
                at.insert(name.clone(), files.len());
                files.push(File {
                    path: dir.join(name),
                    trio: t,
                });
            }
        }
    }
    Ok(Plan {
        header: input.with_added(&added_lines()),
        trios: trios.to_vec(),
        files,
        allow_missing,
    })
}

impl Plan {
    /// The paths of the planned files.
    pub fn paths(&self) -> impl Iterator<Item = &Path> {
        self.files.iter().map(|f| f.path.as_path())
    }

    /// Write every file and rename them into place as one set.
    pub fn write(self, violations: &Violations) -> Result<Vec<PathBuf>> {
        let mut staged = Vec::new();
        let mut written = Vec::new();
        // The header each violation's cut line is read under, per trio.
        let mut read_under: HashMap<usize, VcfHeader> = HashMap::new();
        for file in &self.files {
            let trio = &self.trios[file.trio];
            let names: Vec<String> = [&trio.mother, &trio.father, &trio.offspring]
                .into_iter()
                .cloned()
                .collect();
            let header = Arc::new(self.header.with_samples(names.clone()));
            let options = VcfOptions {
                index: false,
                md5: false,
                ..VcfOptions::default()
            };
            let mut writer = VcfWriter::create_shared(&file.path, Arc::clone(&header), options)?;
            writer.allow_missing_fields(self.allow_missing);
            let empty = Vec::new();
            let records = ordered(violations.get(&trio.family).unwrap_or(&empty));
            let mut edited = String::new();
            for violation in records {
                let own = &self.trios[violation.trio];
                let own_names: Vec<&String> = distinct(own)
                    .into_iter()
                    .map(|i| [&own.mother, &own.father, &own.offspring][i])
                    .collect();
                let input = read_under.entry(violation.trio).or_insert_with(|| {
                    self.header
                        .with_samples(own_names.iter().map(|n| (*n).clone()).collect())
                });
                let picks = names
                    .iter()
                    .map(|name| own_names.iter().position(|n| *n == name))
                    .collect();
                let mut subset = SampleSubset::with_picks(input, Arc::clone(&header), picks);
                subset.allow_missing_fields(self.allow_missing);
                subset
                    .edit(&violation.line, &mut edited)
                    .map_err(|message| {
                        Error::Metric(format!("{}: {message}", file.path.display()))
                    })?;
                writer.write_line(&edited)?;
            }
            let files = writer.stage()?;
            written.extend(files.written);
            staged.extend(files.files);
        }
        crate::split_sam::commit_all(staged)?;
        Ok(written)
    }
}

/// `TreeSet<VariantContext>` with `VariantContextComparator`: by contig
/// place then start, the first added of two equal kept.
fn ordered(violations: &[Violation]) -> Vec<&Violation> {
    let mut sorted: Vec<&Violation> = violations.iter().collect();
    sorted.sort_by_key(|v| (v.rank, v.start));
    sorted.dedup_by_key(|v| (v.rank, v.start));
    sorted
}
