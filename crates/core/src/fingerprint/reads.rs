//! `FingerprintChecker.fingerprintSamFile`: one fingerprint per read group
//! from the bases of reads at the map's SNPs, as a sink of the locus engine
//! (`SamLocusIterator` over the map's SNP loci, [`Setup::Fingerprint`]).
//!
//! Each base of base quality 20 or more (or of a read with no qualities)
//! at a SNP locus is taken in the order the records came; a read name gives
//! one base in the whole file (`usedReadNames`, never cleared), so a pair,
//! or a read over two SNPs, counts once, at its first SNP. A read whose
//! `RG` is missing or unknown reaching a SNP fails the run, as Picard's
//! checker at its default `STRICT` stringency fails it; under `LENIENT` and
//! `SILENT` (CrosscheckFingerprints) it feeds one more fingerprint, the
//! `<UNKNOWN>` read group of `createUnknownFP`.
//!
//! ExtractFingerprint and IdentifyContaminant set three more things
//! ([`ReadOptions`]): the evidence of each block (`blockToProbMapper`,
//! contaminator evidence at a contamination rate), the sample of the
//! `<UNKNOWN>` read group (`defaultSampleID`, their `SAMPLE_ALIAS`), and
//! `locusMaxReads`: a locus whose bases (after the base quality cutoff,
//! over every read group, in record order) outnumber it keeps a random
//! sublist of them ([`random_sublist`]) drawn from one `java.util.Random`
//! seeded 42 for the whole run, before the read-group lookup and the
//! read-name test.

use std::collections::HashSet;
use std::sync::Arc;

use noodles::sam;

use crate::error::{Error, Result};
use crate::haplotype_map::{HaplotypeMap, upper};
use crate::intervals::{Interval, uniqued};
use crate::java_random::JavaRandom;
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

/// How a file's reads are fingerprinted: CheckFingerprint takes the
/// default, CrosscheckFingerprints sets the first two from its options,
/// ExtractFingerprint and IdentifyContaminant every one.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ReadOptions {
    /// `ALLOW_DUPLICATE_READS`.
    pub allow_duplicates: bool,
    /// `VALIDATION_STRINGENCY` `LENIENT` or `SILENT`: a read without a known
    /// read group goes to the `<UNKNOWN>` fingerprint, where `STRICT` fails.
    pub lenient: bool,
    /// `locusMaxReads`: 0 keeps every base of a locus; more bases than
    /// this at a locus keep a random sublist of this many. Not negative
    /// (the caller refuses that).
    pub locus_max_reads: i32,
    /// `defaultSampleID`: the sample of the `<UNKNOWN>` read group, by
    /// default `<UNKNOWN>`.
    pub default_sample: Option<String>,
    /// The contamination of contaminator evidence
    /// ([`Probs::from_contaminator`]); `None` for sequence evidence.
    pub contamination: Option<f64>,
}

/// `MathUtil.randomSublist(list, n, random)`: the list itself when it holds
/// at most `n` items (no draw); else one `nextDouble` per item, the item
/// kept when the draw is below `stillNeeded / availableElements`, until
/// `n` are kept.
pub fn random_sublist<T: Copy>(list: &[T], n: usize, rng: &mut JavaRandom) -> Vec<T> {
    let mut available = list.len();
    if available <= n {
        return list.to_vec();
    }
    let mut still_needed = n;
    let mut short = Vec::with_capacity(n);
    for &item in list {
        if rng.next_double() < still_needed as f64 / available as f64 {
            short.push(item);
            still_needed -= 1;
        }
        if still_needed == 0 {
            break;
        }
        available -= 1;
    }
    short
}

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
    /// `Path.toUri` of `INPUT`, for the `<UNKNOWN>` read group.
    file_uri: String,
    lenient: bool,
    /// The key of the `<UNKNOWN>` read group once a read needed it.
    unknown: Option<usize>,
    coordinate: bool,
    found_locus: bool,
    /// `locusMaxReads`; 0 keeps every base.
    cap: usize,
    /// `FingerprintChecker.random`, seeded once per run.
    random: JavaRandom,
    /// `defaultSampleID`.
    default_sample: Option<String>,
    /// The contamination of contaminator evidence.
    contamination: Option<f64>,
}

/// A fresh fingerprint: evidence with no base for every block, sequence
/// evidence, or contaminator evidence at `contamination`.
fn fresh(
    map: &HaplotypeMap,
    order: &BlockOrder,
    sample: Option<String>,
    contamination: Option<f64>,
) -> Fingerprint {
    let mut fingerprint = Fingerprint::new(sample);
    for (block, haplotype) in map.blocks.iter().enumerate() {
        let probs = match contamination {
            Some(c) => Probs::from_contaminator(c, haplotype.freqs),
            None => Probs::from_sequence(),
        };
        fingerprint.blocks.insert(order.key(block), probs);
    }
    fingerprint
}

impl ReadSink {
    /// The sink for a file with `header`: one fingerprint per `@RG` line
    /// (two lines equal in `PU`, `LB` and `SM` share one, the later line's,
    /// as `HashMap.put` with an equal key leaves it), each with fresh
    /// sequence evidence for every block. `file_uri` is `Path.toUri` of
    /// `INPUT`.
    pub fn new(header: &sam::Header, map: Arc<HaplotypeMap>, input: &str, file_uri: &str) -> Self {
        Self::with_options(header, map, input, file_uri, ReadOptions::default())
    }

    /// [`ReadSink::new`] with `options`.
    pub fn with_options(
        header: &sam::Header,
        map: Arc<HaplotypeMap>,
        input: &str,
        file_uri: &str,
        options: ReadOptions,
    ) -> Self {
        let order = BlockOrder::new(&map);
        let contamination = options.contamination;
        let fresh = |sample: Option<String>| fresh(&map, &order, sample, contamination);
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
            file_uri: file_uri.to_owned(),
            lenient: options.lenient,
            unknown: None,
            coordinate,
            found_locus: false,
            cap: usize::try_from(options.locus_max_reads).unwrap_or(0),
            random: JavaRandom::new(42),
            default_sample: options.default_sample,
            contamination,
        }
    }

    /// The key a read without a known read group feeds under `LENIENT` and
    /// `SILENT`: `createUnknownFP`'s details, put after every `@RG` key the
    /// first time. A header key equal to them gets a fresh fingerprint, as
    /// `HashMap.put` replaces its value.
    fn unknown_key(&mut self) -> usize {
        if let Some(at) = self.unknown {
            return at;
        }
        let details = IdDetails::unknown_of(&self.file_uri, self.default_sample.as_deref());
        let fingerprint = fresh(
            &self.map,
            &self.order,
            details.sample.clone(),
            self.contamination,
        );
        let at = match self.keys.iter().position(|k| *k == details) {
            Some(at) => {
                self.fingerprints[at] = fingerprint;
                at
            }
            None => {
                self.keys.push(details);
                self.fingerprints.push(fingerprint);
                self.keys.len() - 1
            }
        };
        self.unknown = Some(at);
        at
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
        let chrom = self.contig_names[contig].clone();
        let chrom = chrom.as_str();
        let Some((block, slot)) = i32::try_from(position)
            .ok()
            .and_then(|pos| self.map.snp_at(chrom, pos))
        else {
            return Ok(());
        };
        let key = self.order.key(block);
        // SamLocusIterator's quality cutoff, a Java byte: the bases
        // `getRecordAndOffsets` holds.
        let mut kept: Vec<usize> = Vec::with_capacity(entries.len());
        for (i, entry) in entries.iter().enumerate() {
            let read = &entry.read;
            if read.qualities.is_empty() || read.quality(entry.index())? >= MINIMUM_BASE_QUALITY {
                kept.push(i);
            }
        }
        if self.cap > 0 {
            kept = random_sublist(&kept, self.cap, &mut self.random);
        }
        for entry in kept.into_iter().map(|i| &entries[i]) {
            let read = &entry.read;
            let name = String::from_utf8_lossy(&read.name);
            let owner = match read.read_group {
                Some(group) => self.key_of_group[group],
                None if self.lenient => self.unknown_key(),
                None => {
                    return Err(Error::Metric(format!(
                        "Found read with no readgroup: {name} in file: {}",
                        self.input
                    )));
                }
            };
            self.found_locus = true;
            if self.used.contains(&read.name) {
                continue;
            }
            let base = upper(read.base(entry.index())?);
            if read.qualities.is_empty() {
                return Err(Error::Metric(format!(
                    "Read {name} has no base qualities at {chrom}:{position}; Picard fails with \
                     an ArrayIndexOutOfBoundsException"
                )));
            }
            let qual = read.qualities[entry.index()];
            let snp = self.map.blocks[block].snp(slot);
            let fingerprint = &mut self.fingerprints[owner];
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
    fingerprint_reads_with(header, map, input, file_uri, ReadOptions::default())
}

/// [`fingerprint_reads`] with `options`.
pub fn fingerprint_reads_with(
    header: &sam::Header,
    map: Arc<HaplotypeMap>,
    input: &str,
    file_uri: &str,
    options: ReadOptions,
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
    let allow_duplicates = options.allow_duplicates;
    let sink = ReadSink::with_options(header, Arc::clone(&map), input, file_uri, options);
    Ok(Engine::with_reference(
        Classic,
        sink,
        None,
        header,
        Some(&unique),
        Settings {
            minimum_mapping_quality: MINIMUM_MAPPING_QUALITY,
            setup: Setup::Fingerprint { allow_duplicates },
            locus_accumulation_cap: None,
            stop_after: 0,
        },
    ))
}

/// The `@RG` lines of `header` without `SM`, checked before any record is
/// read. At `STRICT` htsjdk's header parse fails on the first one (`Line
/// number` counts the header lines as written: `@HD`, the `@SQ` lines, then
/// the `@RG` lines); under `LENIENT` and `SILENT` Picard reads on and fails
/// with a `NullPointerException` when it compares the null sample, so
/// bammetrics refuses it with its own sentence.
pub fn check_read_group_samples(header: &sam::Header, input: &str, strict: bool) -> Result<()> {
    let before = usize::from(header.header().is_some()) + header.reference_sequences().len();
    for (i, ((id, group), info)) in header
        .read_groups()
        .iter()
        .zip(read_groups(header))
        .enumerate()
    {
        if info.sample.is_some() {
            continue;
        }
        let id = String::from_utf8_lossy(id);
        if !strict {
            return Err(Error::Metric(format!(
                "Read group {id} in {input} has no SM tag; Picard 3.5.0 fails with a \
                 NullPointerException when it compares it"
            )));
        }
        let mut line = format!("@RG\tID:{id}");
        for (tag, value) in group.other_fields() {
            let tag: &[u8] = tag.as_ref();
            line.push_str(&format!("\t{}:{value}", String::from_utf8_lossy(tag)));
        }
        return Err(Error::Metric(format!(
            "Error parsing SAM header. @RG line missing SM tag. Line:\n{line}; File {input}; \
             Line number {}",
            before + i + 1
        )));
    }
    Ok(())
}
