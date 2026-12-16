//! One record of `LiftoverVcf` as Picard 3.5.0's `LiftoverUtils` lifts it
//! (`liftVariant`, `tryToAddVariant`, `swapRefAlt`), written as htsjdk
//! 5.0.0's `VCFEncoder` writes the `VariantContext` it builds.
//!
//! - A positive-strand lift moves the record and keeps its alleles and
//!   its genotype text. A negative-strand lift reverse-complements every
//!   allele that is not symbolic or `*` (only `A`, `C`, `G` and `T` are
//!   complemented), and an indel is checked against the target and
//!   left-aligned there (`leftAlignVariant`); its genotypes are decoded
//!   and written anew when the allele list changed (`fixGenotypes`), and
//!   so is the record in the reject file once the lift decoded them.
//! - `FILTER` `.` becomes `PASS`; `END` is the new stop unless an allele
//!   is symbolic; `SwappedAlleles` is dropped and
//!   `ReverseComplementedAlleles` set on a negative-strand lift;
//!   `OriginalContig`, `OriginalStart` and `OriginalAlleles` when asked.
//! - The target's bases decide: equal `REF` (any case) is lifted; a
//!   biallelic SNP whose `ALT` is the target's base is a swap, lifted with
//!   `REF` and `ALT` swapped under `RECOVER_SWAPPED_REF_ALT`
//!   (`SwappedAlleles`, `GT` 0 and 1 exchanged, `AD` and `PL` reversed,
//!   `TAGS_TO_REVERSE` as `1 - x`, `TAGS_TO_DROP` removed); anything else
//!   is rejected `MismatchedRefAllele` with `AttemptedLocus` and
//!   `AttemptedAlleles`.
//!
//! The lifted line is written with every key the header lacks kept; the
//! writer checks it under the output header ([`super::Encoder`]).

use std::sync::Arc;

use super::encode::{
    InfoMap, InfoValue, alternates, format_vcf_double, parse_info, write_filters, write_info,
    write_site_columns,
};
use super::site::{self, Rules, is_symbolic, java_split, parse_fixed, split_condensed};
use super::{Site, VariantType, VcfHeader, encode_genotypes};

/// `LiftoverVcf`'s filter of a record that no chain lifts, or two do.
pub const NO_TARGET: &str = "NoTarget";
/// The filter of a negative-strand indel whose reverse complement is not
/// the target's bases.
pub const CANNOT_LIFT_OVER: &str = "CannotLiftOver";
/// The filter of a lifted record whose `REF` is not the target's bases.
pub const MISMATCHED_REF_ALLELE: &str = "MismatchedRefAllele";
/// The filter of a record whose lifted span is not its `REF` length.
pub const INDEL_STRADDLES: &str = "IndelStraddlesMultipleIntervals";

/// One record line as the codec read it.
pub struct Source<'l> {
    parts: Vec<&'l str>,
    pub site: Site,
    /// `REF` upper case, then each `ALT` as `getDisplayString` gives it.
    alleles: Vec<String>,
    genotypes: &'l str,
    info: InfoMap,
}

impl Source<'_> {
    /// `REF` as the codec holds it.
    pub fn reference(&self) -> &str {
        &self.alleles[0]
    }
}

/// What a lift asks of the caller.
pub struct LiftOptions {
    pub write_original_position: bool,
    pub write_original_alleles: bool,
    pub recover_swapped: bool,
    pub reverse: Vec<String>,
    pub drop: Vec<String>,
    /// `ALLOW_MISSING_FIELDS_IN_HEADER`: the reject writer writes a key its
    /// header lacks.
    pub allow_missing: bool,
}

/// The outcome of [`Lifting::lift`].
pub enum Lift {
    /// The record lifted: its line under the output header, with every key
    /// the header lacks kept.
    Lifted {
        line: String,
        contig: String,
        /// `REF` and `ALT` were swapped (`RECOVER_SWAPPED_REF_ALT`).
        swapped: bool,
        /// `LiftoverUtils` warnings, without their level and class.
        warnings: Vec<String>,
    },
    /// Rejected: its line for the reject file.
    Rejected {
        line: String,
        /// `CannotLiftOver` (a failed liftover) rather than a mismatch.
        cannot: bool,
        /// The record was a swapped SNP that was not recovered.
        swap_seen: bool,
    },
}

/// The headers and options of one run.
pub struct Lifting {
    input: Arc<VcfHeader>,
    output: Arc<VcfHeader>,
    reject: Arc<VcfHeader>,
    rules: Rules,
    options: LiftOptions,
    /// The input column of each output sample when the output names the
    /// input's samples in another order (sorted).
    picks: Option<Vec<usize>>,
    /// The side record of the line being lifted, for a line read from a
    /// BCF ([`Lifting::set_side`]).
    side: Option<Arc<crate::bcf::SideRecord>>,
}

/// How the genotype columns of a line are written.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Genotypes {
    /// As read, unless the header decodes every record.
    Lazy,
    /// Decoded and written anew.
    Decoded,
    /// Decoded, swapped and written anew.
    Swapped,
}

/// The parts of a line to write.
struct Built<'a> {
    contig: &'a str,
    start: i32,
    alleles: &'a [String],
    filters: Vec<&'a str>,
    info: &'a InfoMap,
    genotypes: Genotypes,
}

/// `SequenceUtil.reverseComplement`: only `A`, `C`, `G` and `T` (either
/// case) are complemented.
fn reverse_complement(bases: &str) -> String {
    bases
        .bytes()
        .rev()
        .map(|b| {
            char::from(match b {
                b'A' => b'T',
                b'T' => b'A',
                b'C' => b'G',
                b'G' => b'C',
                b'a' => b't',
                b't' => b'a',
                b'c' => b'g',
                b'g' => b'c',
                other => other,
            })
        })
        .collect()
}

/// A symbolic allele or the `*` of a spanning deletion: never
/// complemented, never left-aligned.
fn unbased(allele: &str) -> bool {
    allele == "*" || is_symbolic(allele.as_bytes())
}

/// `LiftoverUtils.isIndelForLiftover`.
fn is_indel_for_liftover(alleles: &[String]) -> bool {
    if alleles[0].len() != 1 {
        return alleles[1..].iter().any(|a| !unbased(a));
    }
    alleles.iter().any(|a| !unbased(a) && a.len() != 1)
}

/// `Arrays.copyOfRange(bases, start - 1, end)` as text: zeros past the
/// end, an error for a start past it.
fn copy_of_range(bases: &[u8], start: i32, end: i32) -> Result<Vec<u8>, String> {
    let from = i64::from(start) - 1;
    let to = i64::from(end);
    if from < 0 || from > bases.len() as i64 {
        return Err(format!(
            "java.lang.ArrayIndexOutOfBoundsException: Index {from} out of bounds for length {}",
            bases.len()
        ));
    }
    if to < from {
        return Err(format!("java.lang.IllegalArgumentException: {from} > {to}"));
    }
    let mut copy: Vec<u8> = bases[from as usize..(to as usize).min(bases.len())].to_vec();
    copy.resize((to - from) as usize, 0);
    Ok(copy)
}

/// `Allele.acceptableAlleleBases` for bases a left shift made, then the
/// bases as the allele holds them (upper case).
fn allele_of(bases: &[u8]) -> Result<String, String> {
    if bases.is_empty()
        || !bases
            .iter()
            .all(|b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T' | b'N'))
    {
        return Err(format!(
            "java.lang.IllegalArgumentException: Unexpected base in allele bases '{}'",
            String::from_utf8_lossy(bases)
        ));
    }
    Ok(String::from_utf8_lossy(bases).to_ascii_uppercase())
}

/// `LiftoverUtils.leftAlignVariant` (Tan, Abecasis and Kang 2015): the
/// new start, stop and alleles, in their order.
pub fn left_align(
    start: i32,
    end: i32,
    alleles: &[String],
    reference: &[u8],
) -> Result<(i32, i32, Vec<String>), String> {
    let mut bases: Vec<Option<Vec<u8>>> = alleles
        .iter()
        .map(|a| (!unbased(a)).then(|| a.as_bytes().to_vec()))
        .collect();
    let (mut start, mut end) = (start, end);
    let base_at = |index: i64| -> Result<u8, String> {
        usize::try_from(index)
            .ok()
            .and_then(|i| reference.get(i).copied())
            .ok_or_else(|| {
                format!(
                    "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for \
                     length {}",
                    reference.len()
                )
            })
    };
    loop {
        let (old_start, old_end) = (start, end);
        let lasts: Vec<Option<u8>> = bases.iter().flatten().map(|b| b.last().copied()).collect();
        if !lasts.is_empty() && lasts.iter().all(|last| *last == lasts[0]) && end > 1 {
            for b in bases.iter_mut().flatten() {
                b.pop();
            }
            end -= 1;
        }
        if bases.iter().flatten().any(Vec::is_empty) {
            if start > 1 {
                let extra = base_at(i64::from(start) - 2)?;
                for b in bases.iter_mut().flatten() {
                    b.insert(0, extra);
                }
                start -= 1;
            } else {
                let extra = base_at(i64::from(end))?;
                for b in bases.iter_mut().flatten() {
                    b.push(extra);
                }
                end += 1;
            }
        }
        if start == old_start && end == old_end {
            break;
        }
    }
    loop {
        let mut firsts = bases
            .iter()
            .flatten()
            .map(|b| (b.len(), b.first().copied()));
        let Some((len, first)) = firsts.next() else {
            break;
        };
        if len < 2 || !firsts.all(|(l, f)| l >= 2 && f == first) {
            break;
        }
        for b in bases.iter_mut().flatten() {
            b.remove(0);
        }
        start += 1;
    }
    let mut out = Vec::with_capacity(alleles.len());
    for (allele, bases) in alleles.iter().zip(&bases) {
        out.push(match bases {
            Some(bases) => allele_of(bases)?,
            None => allele.clone(),
        });
    }
    Ok((start, end, out))
}

/// `VariantContext.getType` is `SNP`.
fn is_snp(alleles: &[String]) -> bool {
    alleles.len() > 1 && site::kind_of(&alleles[0], &alleles[1..].join(",")) == VariantType::Snp
}

/// The filter names of a `FILTER` column.
fn filter_names(text: &str) -> Vec<&str> {
    if matches!(text, "." | "PASS") {
        Vec::new()
    } else {
        java_split(text, ';')
    }
}

impl Lifting {
    /// The lifts of records read under `input`, written under `output`,
    /// rejected under `reject`.
    pub fn new(
        input: Arc<VcfHeader>,
        output: Arc<VcfHeader>,
        reject: Arc<VcfHeader>,
        options: LiftOptions,
    ) -> Self {
        let picks = (input.samples() != output.samples()
            && input.samples().len() == output.samples().len())
        .then(|| {
            output
                .samples()
                .iter()
                .map(|name| input.samples().iter().position(|n| n == name))
                .collect::<Option<Vec<usize>>>()
        })
        .flatten();
        Self {
            rules: Rules::of(input.site()),
            picks,
            side: None,
            input,
            output,
            reject,
            options,
        }
    }

    /// The side record of the next line lifted: `TAGS_TO_REVERSE` then
    /// reverses the float a BCF stores, which its line prints rounded.
    pub fn set_side(&mut self, side: Option<Arc<crate::bcf::SideRecord>>) {
        self.side = side;
    }

    /// Read `line` as the codec reads it; `None` for a line that starts
    /// with `#`.
    pub fn read<'l>(&self, line: &'l str) -> Result<Option<Source<'l>>, String> {
        let Some((site, count, genotypes)) = parse_fixed(line, &self.rules)? else {
            return Ok(None);
        };
        if self.rules.eager_genotypes {
            encode_genotypes::check(
                genotypes,
                self.rules.samples,
                count,
                self.rules.percent_decoded,
            )?;
        }
        let max = if self.rules.samples > 0 { 9 } else { 8 };
        let parts = split_condensed(line, max);
        let mut alleles = vec![parts[3].to_uppercase()];
        alleles.extend(alternates(parts[4]));
        let info = parse_info(parts[7], &self.input, self.rules.percent_decoded);
        Ok(Some(Source {
            parts,
            site,
            alleles,
            genotypes,
            info,
        }))
    }

    /// The line of `built` under `header`; a key `header` lacks fails
    /// unless `allow_missing`.
    fn write(
        &self,
        source: &Source<'_>,
        built: &Built<'_>,
        header: &VcfHeader,
        allow_missing: bool,
        picks: Option<&[usize]>,
    ) -> Result<String, String> {
        let site = Site {
            contig: built.contig.to_owned(),
            start: built.start,
            end: built.start,
            id: None,
            filtered: false,
        };
        let alternates = if built.alleles.len() > 1 {
            built.alleles[1..].join(",")
        } else {
            ".".to_owned()
        };
        let columns = [
            built.contig,
            "",
            source.parts[2],
            built.alleles[0].as_str(),
            alternates.as_str(),
            source.parts[5],
        ];
        let mut out = String::with_capacity(source.parts.iter().map(|p| p.len() + 1).sum());
        write_site_columns(&columns, &site, &mut out)?;
        write_filters(&built.filters, header, &site, allow_missing, &mut out)?;
        out.push('\t');
        write_info(built.info, header, &site, allow_missing, &mut out)?;
        if source.parts.len() == 9 {
            out.push('\t');
            if built.genotypes == Genotypes::Lazy && !self.rules.eager_genotypes && picks.is_none()
            {
                out.push_str(source.genotypes);
            } else {
                let mut decoded = encode_genotypes::decode(
                    &self.input,
                    source.genotypes,
                    source.alleles.len(),
                    &source.site,
                )?;
                if built.genotypes == Genotypes::Swapped {
                    decoded.swap_biallelic();
                }
                match picks {
                    Some(picks) => encode_genotypes::write_decoded_picked(
                        header,
                        decoded,
                        picks,
                        &site,
                        allow_missing,
                        &mut out,
                    )?,
                    None => encode_genotypes::write_decoded(
                        header,
                        &decoded,
                        &site,
                        allow_missing,
                        &mut out,
                    )?,
                }
            }
        }
        Ok(out)
    }

    /// `rejectVariant(source, reason)`: the source line with `reason` among
    /// its filters, under the reject header.
    pub fn reject(&self, source: &Source<'_>, reason: &str) -> Result<String, String> {
        self.reject_with(source, reason, None, Genotypes::Lazy)
    }

    fn reject_with(
        &self,
        source: &Source<'_>,
        reason: &str,
        attempted: Option<(String, String)>,
        genotypes: Genotypes,
    ) -> Result<String, String> {
        let mut filters = filter_names(source.parts[6]);
        filters.push(reason);
        let mut info = source.info.clone();
        if let Some((locus, alleles)) = attempted {
            info.insert("AttemptedLocus", InfoValue::Text(locus));
            info.insert("AttemptedAlleles", InfoValue::Text(alleles));
        }
        let built = Built {
            contig: source.parts[0],
            start: source.site.start,
            alleles: &source.alleles,
            filters,
            info: &info,
            genotypes,
        };
        self.write(
            source,
            &built,
            &self.reject,
            self.options.allow_missing,
            None,
        )
    }

    /// `liftVariant` then `tryToAddVariant` of `source` onto `target`
    /// (1-based, closed), whose contig's bases are `bases`.
    pub fn lift(
        &self,
        source: &Source<'_>,
        target: &crate::liftover::Lifted,
        bases: &[u8],
    ) -> Result<Lift, String> {
        let original = &source.alleles;
        let (mut start, mut stop) = (target.start, target.end);
        let mut alleles = original.clone();
        let mut genotypes = Genotypes::Lazy;
        if target.negative {
            alleles = original
                .iter()
                .map(|a| {
                    if unbased(a) {
                        a.clone()
                    } else {
                        reverse_complement(a)
                    }
                })
                .collect();
            if is_indel_for_liftover(original) {
                let reference = copy_of_range(bases, start, stop)?;
                if !String::from_utf8_lossy(&reference).eq_ignore_ascii_case(&alleles[0]) {
                    return Ok(Lift::Rejected {
                        line: self.reject(source, CANNOT_LIFT_OVER)?,
                        cannot: true,
                        swap_seen: false,
                    });
                }
                (start, stop, alleles) = left_align(start, stop, &alleles, bases)?;
            }
            if alleles != *original {
                genotypes = Genotypes::Decoded;
            }
        }
        let mut info = source.info.clone();
        let symbolic = alleles.iter().any(|a| is_symbolic(a.as_bytes()));
        if source.info.get("END").is_some() && !symbolic {
            info.insert("END", InfoValue::Text(stop.to_string()));
        } else {
            info.remove("END");
        }
        info.remove("SwappedAlleles");
        if target.negative {
            info.insert("ReverseComplementedAlleles", InfoValue::Flag);
        } else {
            info.remove("ReverseComplementedAlleles");
        }
        if self.options.write_original_position {
            info.insert(
                "OriginalContig",
                InfoValue::Text(source.parts[0].to_owned()),
            );
            info.insert(
                "OriginalStart",
                InfoValue::Text(source.site.start.to_string()),
            );
        }
        if self.options.write_original_alleles && alleles != *original {
            info.insert("OriginalAlleles", InfoValue::Text(original.join(",")));
        }
        // tryToAddVariant.
        let length = i64::from(stop) - i64::from(start) + 1;
        let offset = i64::from(start) - 1;
        if offset < 0 || length < 0 || offset + length > bases.len() as i64 {
            return Err(format!(
                "java.lang.StringIndexOutOfBoundsException: offset {offset}, count {length}, \
                 length {}",
                bases.len()
            ));
        }
        let reference = &bases[offset as usize..(offset + length) as usize];
        let matches =
            |allele: &str| String::from_utf8_lossy(reference).eq_ignore_ascii_case(allele);
        let filters = filter_names(source.parts[6]);
        if matches(&alleles[0]) {
            let line = self.write(
                source,
                &Built {
                    contig: &target.contig,
                    start,
                    alleles: &alleles,
                    filters,
                    info: &info,
                    genotypes,
                },
                &self.output,
                true,
                self.picks.as_deref(),
            )?;
            return Ok(Lift::Lifted {
                line,
                contig: target.contig.clone(),
                swapped: false,
                warnings: Vec::new(),
            });
        }
        let swap = alleles.len() == 2 && is_snp(&alleles) && matches(&alleles[1]);
        if swap && self.options.recover_swapped {
            let swapped = vec![alleles[1].clone(), alleles[0].clone()];
            info.insert("SwappedAlleles", InfoValue::Flag);
            let warnings = self.swap_attributes(&mut info, &target.contig, start)?;
            let line = self.write(
                source,
                &Built {
                    contig: &target.contig,
                    start,
                    alleles: &swapped,
                    filters,
                    info: &info,
                    genotypes: Genotypes::Swapped,
                },
                &self.output,
                true,
                self.picks.as_deref(),
            )?;
            return Ok(Lift::Lifted {
                line,
                contig: target.contig.clone(),
                swapped: true,
                warnings,
            });
        }
        let locus = format!("{}:{start}-{stop}", target.contig);
        let shown = format!("{}*->{}", alleles[0], alleles[1..].join(","));
        Ok(Lift::Rejected {
            line: self.reject_with(
                source,
                MISMATCHED_REF_ALLELE,
                Some((locus, shown)),
                genotypes,
            )?,
            cannot: false,
            swap_seen: swap,
        })
    }

    /// The `INFO` part of `swapRefAlt`: each key of `TAGS_TO_DROP` removed,
    /// each of `TAGS_TO_REVERSE` whose value is not `.` set to `1 - x`.
    fn swap_attributes(
        &self,
        info: &mut InfoMap,
        contig: &str,
        start: i32,
    ) -> Result<Vec<String>, String> {
        let mut warnings = Vec::new();
        let keys: Vec<String> = info.iter().map(|(key, _)| key.to_owned()).collect();
        for key in keys {
            if self.options.drop.contains(&key) {
                info.remove(&key);
                continue;
            }
            if !self.options.reverse.contains(&key) {
                continue;
            }
            let Some(InfoValue::Text(text)) = info.get(&key) else {
                continue;
            };
            // A BCF's missing value is `null` to htsjdk, which
            // `getAttributeAsDouble(key, -1)` reads as -1; the text `.` is
            // left as it is.
            let null = self.side.as_deref().is_some_and(|s| s.info_is_null(&key));
            if text == "." && !null {
                continue;
            }
            if text.contains(',') {
                return Err(
                    "java.lang.ClassCastException: class java.util.ArrayList cannot be cast to \
                     class java.lang.String"
                        .to_owned(),
                );
            }
            let stored = self.side.as_deref().and_then(|side| {
                match side.info_floats.iter().find(|(k, _)| *k == key) {
                    Some((_, values)) if values.len() == 1 => Some(f64::from(values[0])),
                    _ => None,
                }
            });
            let value = match stored {
                _ if null => -1.0,
                Some(value) => value,
                None => crate::java::parse_double(text).map_err(|_| {
                    format!("java.lang.NumberFormatException: For input string: \"{text}\"")
                })?,
            };
            if !(0.0..=1.0).contains(&value) {
                warnings.push(format!(
                    "Trying to reverse attribute {key} but found value that isn't between 0 and \
                     1: ({}) in variant at {contig}:{start}. Results might be wrong.",
                    crate::java::double_to_string(value)
                ));
            }
            info.insert(&key, InfoValue::Text(format_vcf_double(1.0 - value)));
        }
        Ok(warnings)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn strings(alleles: &[&str]) -> Vec<String> {
        alleles.iter().map(|a| (*a).to_owned()).collect()
    }

    #[test]
    fn reverse_complement_leaves_other_bases() {
        assert_eq!(reverse_complement("ACGTN"), "NACGT");
        assert_eq!(reverse_complement("aRc"), "gRt");
    }

    #[test]
    fn indels_for_liftover_follow_picard() {
        assert!(is_indel_for_liftover(&strings(&["AC", "A"])));
        assert!(!is_indel_for_liftover(&strings(&["AC", "<DEL>"])));
        assert!(!is_indel_for_liftover(&strings(&["AC", "*"])));
        assert!(is_indel_for_liftover(&strings(&["A", "AT"])));
        assert!(!is_indel_for_liftover(&strings(&["A", "T", "*"])));
        assert!(!is_indel_for_liftover(&strings(&["A", "<NON_REF>"])));
    }

    /// A deletion of one G at the right end of a run of five shifts to the
    /// base before the run (the probe on tgt.fa: t2 697 AG>A).
    #[test]
    fn left_align_shifts_to_the_start_of_a_run() {
        // 1-based: T at 1, G at 2..6, C at 7.
        let reference = b"TGGGGGCA";
        let (start, stop, alleles) =
            left_align(6, 7, &strings(&["GC", "C"]), reference).expect("aligns");
        assert_eq!((start, stop), (1, 2));
        assert_eq!(alleles, strings(&["TG", "T"]));
        // At position 1 the extension goes right.
        let (start, stop, alleles) =
            left_align(1, 2, &strings(&["TA", "A"]), b"TACG").expect("aligns");
        assert_eq!((start, stop), (1, 2));
        assert_eq!(alleles, strings(&["TA", "A"]));
    }

    #[test]
    fn left_align_fails_on_an_iupac_base() {
        let error = left_align(6, 7, &strings(&["GC", "C"]), b"RGGGGGCA").expect_err("R");
        assert_eq!(
            error,
            "java.lang.IllegalArgumentException: Unexpected base in allele bases 'RG'"
        );
    }

    #[test]
    fn copy_of_range_pads_with_zeros() {
        assert_eq!(copy_of_range(b"ACGT", 3, 6).expect("copies"), b"GT\0\0");
        assert!(copy_of_range(b"ACGT", 6, 7).is_err());
    }
}
