//! `FingerprintChecker.fingerprintSamFile`: one fingerprint per read group
//! from the bases of reads at the map's SNPs, as a sink of the locus engine
//! (`SamLocusIterator` over the map's SNP loci, [`Setup::Fingerprint`]).
//!
//! Each base of base quality 20 or more (or of a read with no qualities)
//! at a SNP locus is taken in the order the records came; a read name gives
//! one base in the whole file (`usedReadNames`, never cleared), so a pair,
//! or a read over two SNPs, counts once, at its first SNP. A read whose
//! `RG` is missing or unknown reaching a SNP fails the run, as Picard's
//! checker at its default `STRICT` stringency fails it.

use std::collections::HashSet;
use std::sync::Arc;

use noodles::sam;

use crate::error::{Error, Result};
use crate::haplotype_map::{HaplotypeMap, upper};
use crate::intervals::{Interval, uniqued};
use crate::levels::read_groups;
use crate::locus::{BaseEntry, Classic, Engine, Settings, Setup, Sink, check_sort_order};

use super::vcf_load::{check_dictionary, header_sequences};
use super::{BlockOrder, Fingerprint, IdDetails, Probs};

/// htsjdk's refusal of a header sorted other than by coordinate.
pub const NOT_COORDINATE: &str =
    "SamLocusIterator cannot operate on a SAM file that is not coordinate sorted.";
/// CheckFingerprint's fixed `minimumMappingQuality`.
pub const MINIMUM_MAPPING_QUALITY: i32 = 10;
/// CheckFingerprint's fixed `minimumBaseQuality`.
pub const MINIMUM_BASE_QUALITY: i8 = 20;

/// The fingerprints of one file's read groups, filled locus by locus.
pub struct ReadSink {
    map: Arc<HaplotypeMap>,
    order: BlockOrder,
    contig_names: Vec<String>,
    /// One key per distinct `FingerprintIdDetails`, in the order first put.
    keys: Vec<IdDetails>,
    /// Each header `@RG`'s key.
    key_of_group: Vec<usize>,
    /// One fingerprint per key.
    fingerprints: Vec<Fingerprint>,
    used: HashSet<Box<[u8]>>,
    /// `INPUT` as given, for Picard's messages.
    input: String,
    coordinate: bool,
    found_locus: bool,
}

impl ReadSink {
    /// The sink for a file with `header`: one fingerprint per `@RG` line
    /// (two lines equal in `PU`, `LB` and `SM` share one, the later line's,
    /// as `HashMap.put` with an equal key leaves it), each with fresh
    /// sequence evidence for every block. `file_uri` is `Path.toUri` of
    /// `INPUT`.
    pub fn new(header: &sam::Header, map: Arc<HaplotypeMap>, input: &str, file_uri: &str) -> Self {
        let order = BlockOrder::new(&map);
        let fresh = |sample: Option<String>| {
            let mut fingerprint = Fingerprint::new(sample);
            for block in 0..map.blocks.len() {
                fingerprint
                    .blocks
                    .insert(order.key(block), Probs::from_sequence());
            }
            fingerprint
        };
        let mut keys: Vec<IdDetails> = Vec::new();
        let mut key_of_group = Vec::new();
        let mut fingerprints = Vec::new();
        for group in read_groups(header) {
            let details = IdDetails::from_read_group(&group, file_uri);
            let at = match keys.iter().position(|k| *k == details) {
                Some(at) => {
                    fingerprints[at] = fresh(details.sample.clone());
                    at
                }
                None => {
                    fingerprints.push(fresh(details.sample.clone()));
                    keys.push(details);
                    keys.len() - 1
                }
            };
            key_of_group.push(at);
        }
        let coordinate = crate::pass::sort_order(header) == "coordinate";
        Self {
            contig_names: header
                .reference_sequences()
                .keys()
                .map(|n| String::from_utf8_lossy(n).into_owned())
                .collect(),
            map,
            order,
            keys,
            key_of_group,
            fingerprints,
            used: HashSet::new(),
            input: input.to_owned(),
            coordinate,
            found_locus: false,
        }
    }

    /// The fingerprints in the order Picard's `HashMap` of
    /// `FingerprintIdDetails` iterates them. Fails as Picard does when no
    /// read of a known read group reached a SNP and the header is not
    /// sorted by coordinate.
    pub fn finish(self) -> Result<Vec<(IdDetails, Fingerprint)>> {
        if !self.found_locus && !self.coordinate {
            return Err(Error::Metric(format!(
                "Couldn't even find one locus with reads to fingerprint in file {}, which in \
                 addition isn't coordinate-sorted. Please sort the file and try again.",
                self.input
            )));
        }
        let hashes: Vec<i32> = self.keys.iter().map(IdDetails::java_hash).collect();
        let order = crate::java::hash_map_order_checked(&hashes).ok_or_else(|| {
            Error::Metric(format!(
                "{} read groups of {}: Picard's order of them depends on a HashMap tree bin, \
                 which bammetrics does not reproduce",
                self.keys.len(),
                self.input
            ))
        })?;
        let mut pairs: Vec<Option<(IdDetails, Fingerprint)>> = self
            .keys
            .into_iter()
            .zip(self.fingerprints)
            .map(Some)
            .collect();
        Ok(order
            .into_iter()
            .map(|i| pairs[i].take().expect("each key once"))
            .collect())
    }
}

impl Sink<BaseEntry> for ReadSink {
    fn locus(
        &mut self,
        contig: usize,
        position: i64,
        entries: &[BaseEntry],
        _reference: &[u8],
        _reference_n: bool,
        _counter: i64,
    ) -> Result<()> {
        if entries.is_empty() {
            return Ok(());
        }
        let chrom = &self.contig_names[contig];
        let Some((block, slot)) = i32::try_from(position)
            .ok()
            .and_then(|pos| self.map.snp_at(chrom, pos))
        else {
            return Ok(());
        };
        let key = self.order.key(block);
        for entry in entries {
            let read = &entry.read;
            // SamLocusIterator's quality cutoff, a Java byte.
            if !read.qualities.is_empty() && read.quality(entry.offset)? < MINIMUM_BASE_QUALITY {
                continue;
            }
            let name = String::from_utf8_lossy(&read.name);
            let Some(group) = read.read_group else {
                return Err(Error::Metric(format!(
                    "Found read with no readgroup: {name} in file: {}",
                    self.input
                )));
            };
            self.found_locus = true;
            if self.used.contains(&read.name) {
                continue;
            }
            let base = upper(read.base(entry.offset)?);
            if read.qualities.is_empty() {
                return Err(Error::Metric(format!(
                    "Read {name} has no base qualities at {chrom}:{position}; Picard fails with \
                     an ArrayIndexOutOfBoundsException"
                )));
            }
            let qual = read.qualities[entry.offset];
            let snp = self.map.blocks[block].snp(slot);
            let fingerprint = &mut self.fingerprints[self.key_of_group[group]];
            let probs = fingerprint
                .blocks
                .get_mut(&key)
                .expect("every block is in every read-group fingerprint");
            probs.add_base(snp, base, qual).map_err(|past| {
                Error::Metric(format!(
                    "Read {name} has base quality {} at {chrom}:{position}; Picard's error \
                     table stops at 100",
                    past.0
                ))
            })?;
            self.used.insert(read.name.clone());
        }
        Ok(())
    }
}

/// The locus engine that fingerprints a file with `header` against `map`:
/// the dictionary check (`checkDictionaryGoodForFingerprinting`), the
/// header's sort order (htsjdk's sentence), then a pass over the map's SNP
/// loci. `input` is `INPUT` as given; `file_uri` its `Path.toUri`.
pub fn fingerprint_reads(
    header: &sam::Header,
    map: Arc<HaplotypeMap>,
    input: &str,
    file_uri: &str,
) -> Result<Engine<Classic, ReadSink>> {
    let sequences = header_sequences(header);
    check_dictionary(Some(&sequences), &map, std::path::Path::new(input))?;
    check_sort_order(header, Some(NOT_COORDINATE))?;
    let refs = header.reference_sequences();
    let loci: Vec<Interval> = map
        .intervals()
        .into_iter()
        .filter_map(|(index, pos)| {
            let name = &map.header.sequences.get(index)?.name;
            let contig = refs.get_index_of(name.as_bytes())?;
            Some(Interval {
                contig,
                start: i64::from(pos),
                end: i64::from(pos),
            })
        })
        .collect();
    let unique = uniqued(&loci);
    let sink = ReadSink::new(header, Arc::clone(&map), input, file_uri);
    Ok(Engine::with_reference(
        Classic,
        sink,
        None,
        header,
        Some(&unique),
        Settings {
            minimum_mapping_quality: MINIMUM_MAPPING_QUALITY,
            setup: Setup::Fingerprint,
            locus_accumulation_cap: None,
            stop_after: 0,
        },
    ))
}
