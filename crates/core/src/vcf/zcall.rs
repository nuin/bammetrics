//! The record edit of Picard 3.5.0 `MergePedIntoVcf`: the one genotype of
//! a record replaced by the zCall alleles of its marker, the record then
//! encoded as `VCFEncoder` writes it.
//!
//! Per record, in Picard's order:
//!
//! 1. `zthresh_X` and `zthresh_Y` set from the threshold row of the ID
//!    (`.` for a missing ID), as the text read.
//! 2. The zCall alleles of the ID: none is `No zCall alleles found for
//!    snp`. Each PED character is `A` (`ALLELE_A`), `B` (`ALLELE_B`) or
//!    `0` (no-call), anything else `Illegal allele`. `ALLELE_A` and
//!    `ALLELE_B` are read as text from the record's `INFO`; a `*` marks a
//!    reference allele.
//! 3. `GTA`, the original genotype's first two alleles as indexes joined by
//!    `/`; `GTZ`, the zCall alleles the same way.
//! 4. `VariantContext` validation: each called zCall allele must be an
//!    allele of the record, the reference flag included.
//! 5. `AN`, and with an alternate allele `AC` and `AF`
//!    (`VariantContextUtils.calculateChromosomeCounts`); with none, `AC`
//!    and `AF` are removed.
//! 6. The encoder's header checks (`FILTER`, `INFO` in `HashMap` order,
//!    `FORMAT`), then the columns.
//!
//! The genotype keeps its extended attributes only (`GQ`, `DP`, `AD`,
//! `PL`, `FT`, phase and a third allele are lost); with none the record
//! fails as Picard's immutable empty map does.

use std::collections::HashMap;

use super::encode::{self, alternates};
use super::encode_genotypes;
use super::full_header::{VcfHeader, java_compare};
use super::site::{self, Rules, split_condensed};
use super::{InfoValue, Site, format_vcf_double, write_filters, write_info, write_site_columns};

const PICARD: &str = "picard.PicardException";
const ILLEGAL_ARGUMENT: &str = "java.lang.IllegalArgumentException";

/// An allele as htsjdk holds it: its bases and its reference flag. The
/// no-call is `.`, the spanning deletion `*`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Allele {
    bases: String,
    reference: bool,
}

impl Allele {
    fn no_call() -> Self {
        Self {
            bases: ".".to_owned(),
            reference: false,
        }
    }

    fn is_called(&self) -> bool {
        self.bases != "."
    }

    /// `Allele.toString` as the validation message prints it.
    fn shown(&self) -> String {
        if self.reference {
            format!("{}*", self.bases)
        } else {
            self.bases.clone()
        }
    }
}

fn error(class: &str, message: impl std::fmt::Display) -> String {
    format!("{class}: {message}")
}

/// `Allele.create(bases, isRef)`.
pub fn create_allele(text: &str, reference: bool) -> Result<Allele, String> {
    let bytes = text.as_bytes();
    if bytes.len() == 1 {
        return match bytes[0] {
            b'.' if reference => Err(error(
                ILLEGAL_ARGUMENT,
                "Cannot tag a NoCall allele as the reference allele",
            )),
            b'.' => Ok(Allele::no_call()),
            b'*' if reference => Err(error(
                ILLEGAL_ARGUMENT,
                "Cannot tag a spanning deletions allele as the reference allele",
            )),
            b'*' => Ok(Allele {
                bases: "*".to_owned(),
                reference: false,
            }),
            b'A' | b'C' | b'G' | b'T' | b'N' | b'a' | b'c' | b'g' | b't' | b'n' => Ok(Allele {
                bases: text.to_ascii_uppercase(),
                reference,
            }),
            other => Err(error(
                ILLEGAL_ARGUMENT,
                format!("Illegal base [{}] seen in the allele", char::from(other)),
            )),
        };
    }
    if bytes.is_empty() {
        return Err(error(ILLEGAL_ARGUMENT, "Null alleles are not supported"));
    }
    if site::is_symbolic(bytes) {
        if reference {
            return Err(error(
                ILLEGAL_ARGUMENT,
                "Cannot tag a symbolic allele as the reference allele",
            ));
        }
        return Ok(Allele {
            bases: text.to_owned(),
            reference: false,
        });
    }
    let upper = text.to_ascii_uppercase();
    if !upper
        .bytes()
        .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T' | b'N'))
    {
        return Err(error(
            ILLEGAL_ARGUMENT,
            format!("Unexpected base in allele bases '{upper}'"),
        ));
    }
    Ok(Allele {
        bases: upper,
        reference,
    })
}

/// `MergePedIntoVcf.formatAllele`.
fn format_allele(text: &str) -> Result<Allele, String> {
    if text == "*" {
        return create_allele("*", false);
    }
    if text.contains('*') {
        let replaced = text.replace('*', " ");
        return create_allele(crate::java::trim(&replaced), true);
    }
    create_allele(text, false)
}

/// `MergePedIntoVcf.translateAllele`.
fn translate(c: char, allele_a: &str, allele_b: &str) -> Result<Allele, String> {
    match c {
        'A' => format_allele(allele_a),
        'B' => format_allele(allele_b),
        '0' => Ok(Allele::no_call()),
        other => Err(error(PICARD, format!("Illegal allele: {other}"))),
    }
}

/// The value of an `INFO` key as `String.valueOf` prints it: `null` for an
/// absent key, `true` for a flag, a list as `[a, b]`.
fn info_text(info: &super::InfoMap, key: &str) -> String {
    match info.get(key) {
        None => "null".to_owned(),
        Some(InfoValue::Flag) => "true".to_owned(),
        Some(InfoValue::Text(text)) if text.contains(',') => {
            format!("[{}]", text.split(',').collect::<Vec<_>>().join(", "))
        }
        Some(InfoValue::Text(text)) => text.clone(),
    }
}

fn index_error(index: usize, length: usize) -> String {
    error(
        "java.lang.IndexOutOfBoundsException",
        format!("Index {index} out of bounds for length {length}"),
    )
}

/// The edit of every record of one input header and one output header.
#[derive(Debug)]
pub struct ZCallEdit {
    rules: Rules,
    input: VcfHeader,
    output: VcfHeader,
}

/// The side files a record is edited by.
pub struct Sides<'a> {
    pub ped: &'a crate::pedigree::ZCallPed,
    pub thresholds: &'a HashMap<String, (String, String)>,
}

impl ZCallEdit {
    pub fn new(input: &VcfHeader, output: &VcfHeader) -> Self {
        Self {
            rules: Rules::of(input.site()),
            input: input.clone(),
            output: output.clone(),
        }
    }

    /// Append the encoded record of `line` to `out`; false for a line that
    /// starts with `#`.
    pub fn edit(&self, line: &str, sides: &Sides<'_>, out: &mut String) -> Result<bool, String> {
        let Some((site, allele_count, genotype_text)) = site::parse_fixed(line, &self.rules)?
        else {
            return Ok(false);
        };
        let original = encode_genotypes::original(&self.input, genotype_text, allele_count, &site)?;
        let max = if self.rules.samples > 0 { 9 } else { 8 };
        let parts = split_condensed(line, max);
        let mut info = encode::parse_info(parts[7], &self.input, self.rules.percent_decoded);
        let id = parts[2];
        if let Some((x, y)) = sides.thresholds.get(id) {
            info.insert("zthresh_X", InfoValue::Text(x.clone()));
            info.insert("zthresh_Y", InfoValue::Text(y.clone()));
        }
        let Some(original) = original else {
            return Err(error(
                "java.lang.NullPointerException",
                "Cannot invoke \"htsjdk.variant.variantcontext.Genotype.getExtendedAttributes()\" \
                 because \"originalGenotype\" is null",
            ));
        };
        let reference = Allele {
            bases: parts[3].to_ascii_uppercase(),
            reference: true,
        };
        let context: Vec<Allele> = std::iter::once(reference)
            .chain(alternates(parts[4]).into_iter().map(|bases| Allele {
                bases,
                reference: false,
            }))
            .collect();
        let Some(chars) = sides.ped.alleles(id) else {
            return Err(error(
                PICARD,
                format!("No zCall alleles found for snp {id}"),
            ));
        };
        let (a, b) = (info_text(&info, "ALLELE_A"), info_text(&info, "ALLELE_B"));
        let z = [translate(chars[0], &a, &b)?, translate(chars[1], &a, &b)?];
        let index_of = |allele: &Allele| -> Option<String> {
            if !allele.is_called() {
                return Some(".".to_owned());
            }
            context
                .iter()
                .rposition(|c| c == allele)
                .map(|i| i.to_string())
        };
        for position in [0, 1] {
            if original.alleles.len() <= position {
                return Err(index_error(position, original.alleles.len()));
            }
        }
        if original.extended.is_empty() {
            return Err("java.lang.UnsupportedOperationException".to_owned());
        }
        let original_text = |slot: Option<usize>| match slot {
            None => ".".to_owned(),
            Some(i) => context
                .get(i)
                .and_then(&index_of)
                .unwrap_or_else(|| "null".to_owned()),
        };
        let gta = format!(
            "{}/{}",
            original_text(original.alleles[0]),
            original_text(original.alleles[1])
        );
        for allele in &z {
            if allele.is_called() && !context.contains(allele) {
                return Err(error(
                    "java.lang.IllegalStateException",
                    format!(
                        "Allele in genotype {} not in the variant context [{}]",
                        allele.shown(),
                        context
                            .iter()
                            .map(Allele::shown)
                            .collect::<Vec<_>>()
                            .join(", ")
                    ),
                ));
            }
        }
        let gtz = format!(
            "{}/{}",
            index_of(&z[0]).unwrap_or_default(),
            index_of(&z[1]).unwrap_or_default()
        );
        let called = z.iter().filter(|a| a.is_called()).count();
        info.insert("AN", InfoValue::Text(called.to_string()));
        if context.len() > 1 {
            let counts: Vec<usize> = context[1..]
                .iter()
                .map(|alt| z.iter().filter(|a| *a == alt).count())
                .collect();
            info.insert(
                "AC",
                InfoValue::Text(
                    counts
                        .iter()
                        .map(usize::to_string)
                        .collect::<Vec<_>>()
                        .join(","),
                ),
            );
            let frequency = |count: usize| {
                if called == 0 {
                    0.0
                } else {
                    count as f64 / called as f64
                }
            };
            info.insert(
                "AF",
                InfoValue::Text(
                    counts
                        .iter()
                        .map(|c| format_vcf_double(frequency(*c)))
                        .collect::<Vec<_>>()
                        .join(","),
                ),
            );
        } else {
            info.remove("AC");
            info.remove("AF");
        }
        self.write(
            &site,
            &parts,
            info,
            &original,
            [gta, gtz],
            &index_of,
            &z,
            out,
        )?;
        Ok(true)
    }

    #[allow(clippy::too_many_arguments)]
    fn write(
        &self,
        site: &Site,
        parts: &[&str],
        info: super::InfoMap,
        original: &encode_genotypes::Original,
        [gta, gtz]: [String; 2],
        index_of: &dyn Fn(&Allele) -> Option<String>,
        z: &[Allele; 2],
        out: &mut String,
    ) -> Result<(), String> {
        write_site_columns(parts, site, out)?;
        if matches!(parts[6], "." | "PASS") {
            out.push_str(parts[6]);
        } else {
            let names = site::java_split(parts[6], ';');
            write_filters(&names, &self.output, site, false, out)?;
        }
        out.push('\t');
        let keys: Vec<&str> = info.iter().map(|(k, _)| k).collect();
        for at in crate::java::hash_map_order(&keys) {
            if self.output.info(keys[at]).is_none() {
                return Err(error(
                    "java.lang.IllegalStateException",
                    format!(
                        "Key {} found in VariantContext field INFO at {}:{} but this key isn't \
                         defined in the VCFHeader.  We require all VCFs to have complete VCF \
                         headers by default.",
                        keys[at], site.contig, site.start
                    ),
                ));
            }
        }
        write_info(&info, &self.output, site, true, out)?;
        let mut values: Vec<(&str, &str)> = original
            .extended
            .iter()
            .map(|(k, v)| (k.as_str(), v.as_str()))
            .filter(|(k, _)| *k != "GTA" && *k != "GTZ")
            .collect();
        values.push(("GTA", &gta));
        values.push(("GTZ", &gtz));
        values.sort_by(|a, b| java_compare(a.0, b.0));
        if let Some((key, _)) = values.iter().find(|(k, _)| self.output.format(k).is_none()) {
            return Err(error(
                "java.lang.IllegalStateException",
                format!(
                    "Key {key} found in VariantContext field FORMAT at {}:{} but this key isn't \
                     defined in the VCFHeader.  We require all VCFs to have complete VCF headers \
                     by default.",
                    site.contig, site.start
                ),
            ));
        }
        out.push('\t');
        out.push_str("GT");
        for (key, _) in &values {
            out.push(':');
            out.push_str(key);
        }
        out.push('\t');
        let call = |allele: &Allele| index_of(allele).unwrap_or_default();
        out.push_str(&call(&z[0]));
        out.push('/');
        out.push_str(&call(&z[1]));
        for (_, value) in &values {
            out.push(':');
            out.push_str(value);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests;
