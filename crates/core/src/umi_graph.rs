//! Picard 3.5.0 `UmiAwareDuplicateSetIterator` and `UmiGraph`: each
//! duplicate set of `SimpleMarkDuplicatesWithMateCigar` cut into UMI
//! families, as `UmiAwareMarkDuplicatesWithMateCigar` does.
//!
//! `process(set)`, in Picard's order, on a set already sorted and flagged
//! ([`flag_set`](crate::simple_mark_duplicates_with_mate_cigar::flag_set)):
//! 1. every record's UMI tag through `getStringAttribute` (a missing tag
//!    fails unless `ALLOW_MISSING_UMIS`, which reads it as `""`);
//! 2. each UMI normalized (`getTopStrandNormalizedUmi`: `^[ATCGNatcgn-]*$`,
//!    and under `DUPLEX_UMI` `X-Y` turned to `Y-X` on the bottom strand) and
//!    counted in a `HashMap` filled by `groupingBy`;
//! 3. the library of the set's first record (`getReadGroup().getLibrary()`);
//! 4. the distinct UMIs, in that map's order, joined by `GraphUtils`
//!    union-find wherever two are within `MAX_EDIT_DISTANCE_TO_JOIN`
//!    (Hamming; every pair of one set must have one length); the families
//!    come out in the order of a `HashMap<Integer root, List>`;
//! 5. each family's assigned UMI (the most counted `N`-free UMI, a tie to
//!    the first record, else the one with fewest `N`), then the
//!    `MOLECULAR_IDENTIFIER_TAG` of each record (or, under
//!    `ALLOW_MISSING_UMIS`, the empty UMI tag removed);
//! 6. the `UmiMetrics` of the library, reading each UMI tag back.
//!
//! Each family is then flagged as a set of its own and walked
//! (`Split::reflag`). Two hash orders decide only the order of the
//! families, which reaches no byte of the output but the writer's ties;
//! both are ported (`java::compute_if_absent_order`, `java::hash_map_order_checked`).

#[cfg(test)]
mod tests;

use std::collections::HashMap;

use noodles::sam;

use crate::bam_raw::{HtsjdkTags, RawRecord, TagIter, TagValue};
use crate::error::{Error, Result};
use crate::mark_duplicates::build::latin1;
use crate::metric::MetricsOutput;
use crate::sam_order::DuplicateKey;
use crate::simple_mark_duplicates_with_mate_cigar::{Member, Split};
use crate::umi_metrics::UmiMetrics;

const PAIRED: u16 = 0x1;
const UNMAPPED: u16 = 0x4;
const MATE_UNMAPPED: u16 = 0x8;
const REVERSE: u16 = 0x10;
const FIRST: u16 = 0x40;

/// The UMI options of `UmiAwareMarkDuplicatesWithMateCigar`.
#[derive(Clone, Debug)]
pub struct UmiOptions {
    /// `UMI_TAG_NAME` (default `RX`); `None` for `null`. Its length is
    /// checked at the first record, as htsjdk checks it.
    pub tag: Option<String>,
    /// `MAX_EDIT_DISTANCE_TO_JOIN` (default 1); below 0 joins nothing.
    pub max_edit_distance: i32,
    /// `ALLOW_MISSING_UMIS`.
    pub allow_missing: bool,
    /// `DUPLEX_UMI`.
    pub duplex: bool,
    /// `MOLECULAR_IDENTIFIER_TAG`; checked when the first one is written.
    pub molecular_identifier: Option<String>,
}

impl Default for UmiOptions {
    fn default() -> Self {
        Self {
            tag: Some("RX".to_owned()),
            max_edit_distance: 1,
            allow_missing: false,
            duplex: false,
            molecular_identifier: None,
        }
    }
}

/// `UmiUtil.ReadStrand`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Strand {
    Top,
    Bottom,
    Unknown,
}

/// `UmiUtil.getStrand`: unknown for an unmapped read or mate; else by the
/// reference indices of the two ends, or on one reference by their
/// unclipped 5' ends (the mate's from `MC`, which `key` holds).
pub fn strand(record: &RawRecord, key: &DuplicateKey<'_>) -> Result<Strand> {
    let flags = record.flags();
    if flags & UNMAPPED != 0 {
        return Ok(Strand::Unknown);
    }
    if flags & PAIRED == 0 {
        return Err(Error::Metric(
            "Inappropriate call if not paired read".to_owned(),
        ));
    }
    if flags & MATE_UNMAPPED != 0 {
        return Ok(Strand::Unknown);
    }
    let first = flags & FIRST != 0;
    let top = if record.reference_id() != record.mate_reference_id() {
        first == (record.reference_id() < record.mate_reference_id())
    } else {
        first == (key.read_coordinate <= key.mate_coordinate)
    };
    Ok(if top { Strand::Top } else { Strand::Bottom })
}

/// `SAMTag.makeBinaryTag`: a tag name of two characters.
pub(crate) fn binary_tag(name: &str) -> Result<[u8; 2]> {
    let chars: Vec<char> = name.chars().collect();
    match chars[..] {
        [a, b] => Ok([a as u8, b as u8]),
        _ => Err(Error::Metric(format!(
            "String tag does not have length() == 2: {name}"
        ))),
    }
}

/// The class `val.getClass()` names for a tag value htsjdk decoded.
fn java_class(value: &TagValue) -> &'static str {
    match value {
        TagValue::Char(_) => "class java.lang.Character",
        TagValue::Int(v) if i32::try_from(*v).is_ok() => "class java.lang.Integer",
        TagValue::Int(_) => "class java.lang.Long",
        TagValue::Float(_) => "class java.lang.Float",
        TagValue::String(_) => "class java.lang.String",
        TagValue::Hex(_) => "class [B",
        TagValue::Array(subtype, ..) => match subtype {
            b's' | b'S' => "class [S",
            b'i' | b'I' => "class [I",
            b'f' => "class [F",
            _ => "class [B",
        },
    }
}

/// `getStringAttribute(name)`: the text one character per byte, `None`
/// without the tag, htsjdk's error for another type.
pub(crate) fn string_attribute(
    record: &RawRecord,
    tag: [u8; 2],
    name: &str,
) -> Result<Option<String>> {
    let mut tags = HtsjdkTags::default();
    tags.try_load(TagIter::new(record.tag_bytes()).map(|field| field.map(|(name, _)| name)))
        .map_err(Error::Record)?;
    let Some(index) = tags.position(tag) else {
        return Ok(None);
    };
    let field = TagIter::new(record.tag_bytes()).nth(index).transpose();
    match field.map_err(Error::Record)?.map(|(_, value)| value) {
        None => Ok(None),
        Some(TagValue::String(text)) => Ok(Some(latin1(&text))),
        Some(other) => Err(Error::Metric(format!(
            "Value for tag {name} is not a String: {}",
            java_class(&other)
        ))),
    }
}

/// Java's `text.split("-")`: trailing empty parts dropped, the text itself
/// when it holds no dash.
fn java_split_dash(text: &str) -> Vec<&str> {
    if !text.contains('-') {
        return vec![text];
    }
    let mut parts: Vec<&str> = text.split('-').collect();
    while parts.last() == Some(&"") {
        parts.pop();
    }
    parts
}

/// `getTopStrandNormalizedUmi` of a UMI text already read.
fn normalize(
    record: &RawRecord,
    key: &DuplicateKey<'_>,
    umi: &str,
    duplex: bool,
) -> Result<String> {
    if !umi.bytes().all(|b| b"ATCGNatcgn-".contains(&b)) {
        return Err(Error::Metric(
            "UMI found with illegal characters.  UMIs must match the regular expression \
             ^[ATCGNatcgn-]*$."
                .to_owned(),
        ));
    }
    if !duplex {
        return Ok(umi.to_owned());
    }
    let parts = java_split_dash(umi);
    if parts.len() != 2 {
        return Err(Error::Metric(format!(
            "Duplex UMIs must be of the form X-Y where X and Y are equal length UMIs, for \
             example AT-GA.  Found UMI, {umi}"
        )));
    }
    Ok(match strand(record, key)? {
        Strand::Bottom => format!("{}-{}", parts[1], parts[0]),
        _ => umi.to_owned(),
    })
}

/// The UMI tag of `opts`: a usage of `null` names the record it fails on.
fn umi_tag<'o>(opts: &'o UmiOptions, record: &RawRecord) -> Result<([u8; 2], &'o str)> {
    let name = opts.tag.as_deref().ok_or_else(|| {
        Error::Metric(format!(
            "UMI_TAG_NAME is null, so read {} has no UMI to read",
            latin1(record.name())
        ))
    })?;
    Ok((binary_tag(name)?, name))
}

/// `getTopStrandNormalizedUmi(record, UMI_TAG_NAME, DUPLEX_UMI)`: `None`
/// without the tag.
pub fn normalized_umi(
    record: &RawRecord,
    key: &DuplicateKey<'_>,
    opts: &UmiOptions,
) -> Result<Option<String>> {
    let (tag, name) = umi_tag(opts, record)?;
    string_attribute(record, tag, name)?
        .map(|umi| normalize(record, key, &umi, opts.duplex))
        .transpose()
}

/// htsjdk `StringUtil.isWithinHammingDistance`.
pub fn within_distance(a: &str, b: &str, max: i32) -> Result<bool> {
    if a.len() != b.len() {
        return Err(Error::Metric(
            "Attempted to determine if two strings of different length were within a \
             specified edit distance."
                .to_owned(),
        ));
    }
    let mut distance = 0;
    for (x, y) in a.bytes().zip(b.bytes()) {
        if x != y {
            distance += 1;
            if distance > max {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// `GraphUtils.Graph<Integer>.cluster()` of the graph `UmiGraph` builds on
/// `nodes`: node `i` added, then an edge to each later node within
/// `max` (which appends that node to the list when it is new). The
/// result is, for each node, the list position of its cluster's root.
fn clusters(nodes: &[&str], max: i32) -> Result<Vec<usize>> {
    let count = nodes.len();
    let mut position: Vec<Option<usize>> = vec![None; count];
    let mut neighbors: Vec<Vec<usize>> = Vec::with_capacity(count);
    let mut add_node = |node: usize, neighbors: &mut Vec<Vec<usize>>| match position[node] {
        Some(at) => at,
        None => {
            position[node] = Some(neighbors.len());
            neighbors.push(Vec::new());
            neighbors.len() - 1
        }
    };
    for i in 0..count {
        add_node(i, &mut neighbors);
        for j in i + 1..count {
            if within_distance(nodes[i], nodes[j], max)? {
                let left = add_node(i, &mut neighbors);
                let right = add_node(j, &mut neighbors);
                if !neighbors[left].contains(&right) {
                    neighbors[left].push(right);
                }
                if !neighbors[right].contains(&left) {
                    neighbors[right].push(left);
                }
            }
        }
    }
    let mut grouping: Vec<usize> = (0..neighbors.len()).collect();
    for (i, list) in neighbors.iter().enumerate() {
        for &j in list {
            let (a, b) = (root(&mut grouping, j), root(&mut grouping, i));
            if a != b {
                grouping[a] = b;
            }
        }
    }
    let mut roots = vec![0; count];
    for (node, at) in position.iter().enumerate() {
        roots[node] = root(&mut grouping, at.unwrap_or(node));
    }
    Ok(roots)
}

/// `findRepNode`: the root of `node`, with path compression.
fn root(grouping: &mut [usize], mut node: usize) -> usize {
    let mut root = node;
    while root != grouping[root] {
        root = grouping[root];
    }
    while node != root {
        let next = grouping[node];
        grouping[node] = root;
        node = next;
    }
    root
}

/// The distinct UMIs of `umis` in the order of the `HashMap` that
/// `Collectors.groupingBy` fills, and how often each occurs.
fn umi_counts(umis: &[String]) -> (Vec<&str>, HashMap<&str, u64>) {
    let mut counts: HashMap<&str, u64> = HashMap::new();
    let mut first_seen: Vec<&str> = Vec::new();
    for umi in umis {
        let count = counts.entry(umi.as_str()).or_insert_with(|| {
            first_seen.push(umi.as_str());
            0
        });
        *count += 1;
    }
    let hashes: Vec<i32> = first_seen
        .iter()
        .map(|umi| crate::java::string_hash_code(umi))
        .collect();
    // A tree bin (8 UMIs in one bin of 64 slots or more) is not modelled;
    // first-seen order stands in for it. The order reaches only the order
    // of the families.
    let order = crate::java::compute_if_absent_order(&hashes)
        .unwrap_or_else(|| (0..hashes.len()).collect());
    (order.into_iter().map(|i| first_seen[i]).collect(), counts)
}

/// `joinUmisIntoDuplicateSets`: the families of a set whose records carry
/// the normalized UMIs `umis` (in set order), each a list of record
/// indices in set order, the families in `HashMap<Integer>` order of their
/// root.
pub fn families(umis: &[String], max_edit_distance: i32) -> Result<Vec<Vec<usize>>> {
    let (nodes, _) = umi_counts(umis);
    let roots = clusters(&nodes, max_edit_distance)?;
    let node_of: HashMap<&str, usize> = nodes.iter().enumerate().map(|(i, &u)| (u, i)).collect();
    let mut keys: Vec<i32> = Vec::new();
    let mut groups: Vec<Vec<usize>> = Vec::new();
    let mut group_of: HashMap<usize, usize> = HashMap::new();
    for (record, umi) in umis.iter().enumerate() {
        let root = roots[node_of[umi.as_str()]];
        let group = *group_of.entry(root).or_insert_with(|| {
            keys.push(root as i32);
            groups.push(Vec::new());
            groups.len() - 1
        });
        groups[group].push(record);
    }
    let order = crate::java::hash_map_order_checked(&keys)
        .unwrap_or_else(|| crate::java::hash_map_order_by_hash(&keys));
    Ok(order
        .into_iter()
        .map(|i| std::mem::take(&mut groups[i]))
        .collect())
}

/// The assigned UMI of a family: the `N`-free UMI with the strictly
/// highest count, first record first; else the first UMI with the fewest
/// upper-case `N`.
pub fn assigned_umi(family: &[usize], umis: &[String], counts: &HashMap<String, u64>) -> String {
    let mut max_count = 0;
    let mut assigned: Option<&str> = None;
    let mut fewest_n: Option<&str> = None;
    let mut n_count = 0;
    for &record in family {
        let umi = umis[record].as_str();
        if umi.contains('N') {
            let count = umi.bytes().filter(|&b| b == b'N').count();
            if n_count == 0 || count < n_count {
                n_count = count;
                fewest_n = Some(umi);
            }
        } else if counts[umi] > max_count {
            max_count = counts[umi];
            assigned = Some(umi);
        }
    }
    assigned.or(fewest_n).unwrap_or_default().to_owned()
}

/// `UmiUtil.setMolecularIdentifier`'s text: the contig (`null` for an
/// unmapped record), the record's start when reverse else its mate's,
/// the assigned UMI, and under `DUPLEX_UMI` `/A` or `/B` by the record's
/// own strand.
pub fn molecular_identifier(
    record: &RawRecord,
    assigned: &str,
    strand: Strand,
    duplex: bool,
    header: &sam::Header,
) -> Vec<u8> {
    let flags = record.flags();
    let mut text = if flags & UNMAPPED != 0 {
        b"null".to_vec()
    } else {
        usize::try_from(record.reference_id())
            .ok()
            .and_then(|id| header.reference_sequences().get_index(id))
            .map_or_else(|| b"null".to_vec(), |(name, _)| name.to_vec())
    };
    let position = if flags & REVERSE != 0 {
        record.alignment_start()
    } else {
        record.mate_alignment_start()
    };
    text.extend_from_slice(format!(":{position}/{assigned}").as_bytes());
    if duplex {
        match strand {
            Strand::Top => text.extend_from_slice(b"/A"),
            Strand::Bottom => text.extend_from_slice(b"/B"),
            Strand::Unknown => {}
        }
    }
    text
}

/// The set hook of `UmiAwareMarkDuplicatesWithMateCigar`: each duplicate
/// set cut into UMI families, the `MI` tags written, the UMI metrics kept.
pub struct UmiSplit {
    opts: UmiOptions,
    header: sam::Header,
    /// `@RG` ID to `LB` (`None` without one).
    libraries: HashMap<Vec<u8>, Option<String>>,
    /// The metrics of each library in the order it was first named.
    metrics: Vec<(Option<String>, UmiMetrics)>,
    metrics_at: HashMap<Option<String>, usize>,
    /// `haveWeSeenFirstRead`: one for the whole run.
    seen_first: bool,
}

impl UmiSplit {
    /// The hook for `opts`; [`Split::start`] gives it the input header.
    pub fn new(opts: UmiOptions) -> Self {
        Self {
            opts,
            header: sam::Header::default(),
            libraries: HashMap::new(),
            metrics: Vec::new(),
            metrics_at: HashMap::new(),
            seen_first: false,
        }
    }

    /// The `UMI_METRICS_FILE` rows.
    pub fn metrics(self) -> MetricsOutput {
        crate::umi_metrics::rows(self.metrics)
    }

    /// `set.getRepresentative().getReadGroup().getLibrary()`, as the index
    /// of its metrics (`computeIfAbsent`).
    fn library(&mut self, representative: &RawRecord) -> Result<usize> {
        let group = match representative.tag(*b"RG").map_err(Error::Record)? {
            Some(TagValue::String(id)) => self.libraries.get(&id),
            _ => None,
        };
        let library = group.cloned().ok_or_else(|| {
            Error::Metric(format!(
                "Read {} has no read group in the header, so its library is unknown",
                latin1(representative.name())
            ))
        })?;
        let at = *self.metrics_at.entry(library.clone()).or_insert_with(|| {
            self.metrics.push((library, UmiMetrics::default()));
            self.metrics.len() - 1
        });
        Ok(at)
    }
}

impl Split for UmiSplit {
    fn start(&mut self, header: &sam::Header) -> Result<()> {
        self.libraries.clear();
        for (id, map) in header.read_groups() {
            let library = map
                .other_fields()
                .get(&sam::header::record::value::map::read_group::tag::LIBRARY)
                .map(|lb| latin1(lb));
            self.libraries.entry(id.to_vec()).or_insert(library);
        }
        self.header = header.clone();
        Ok(())
    }

    fn split(&mut self, set: Vec<Member>) -> Result<Vec<Vec<Member>>> {
        let Some(first) = set.first() else {
            return Ok(Vec::new());
        };
        let (tag, tag_name) = umi_tag(&self.opts, &first.record)?;
        let tag_name = tag_name.to_owned();
        // The `UmiGraph` constructor: every UMI read, then normalized.
        let mut texts = Vec::with_capacity(set.len());
        for member in &set {
            match string_attribute(&member.record, tag, &tag_name)? {
                Some(text) => texts.push(text),
                None if self.opts.allow_missing => texts.push(String::new()),
                None => {
                    return Err(Error::Metric(format!(
                        "Read {} does not contain a UMI with the {tag_name} attribute.",
                        latin1(member.record.name())
                    )));
                }
            }
        }
        let mut umis = Vec::with_capacity(set.len());
        for (member, text) in set.iter().zip(&texts) {
            umis.push(normalize(
                &member.record,
                &member.key,
                text,
                self.opts.duplex,
            )?);
        }
        let library = self.library(&first.record)?;
        let families = families(&umis, self.opts.max_edit_distance)?;
        let mut counts: HashMap<String, u64> = HashMap::new();
        for umi in &umis {
            *counts.entry(umi.clone()).or_default() += 1;
        }
        let mut slots: Vec<Option<Member>> = set.into_iter().map(Some).collect();
        let mut inferred = vec![String::new(); slots.len()];
        let mut subsets: Vec<Vec<Member>> = Vec::with_capacity(families.len());
        for family in &families {
            let assigned = assigned_umi(family, &umis, &counts);
            let mut subset = Vec::with_capacity(family.len());
            for &index in family {
                let mut member = slots[index].take().ok_or_else(|| {
                    Error::Metric("a record in two UMI families: an internal error".to_owned())
                })?;
                if self.opts.allow_missing && texts[index].is_empty() {
                    let mut tags = member.record.tags().map_err(Error::Record)?;
                    tags.remove(tag);
                    member.record.set_tags(&tags).map_err(Error::Record)?;
                } else if let Some(mi) = &self.opts.molecular_identifier {
                    let mi = binary_tag(mi)?;
                    let strand = if self.opts.duplex {
                        strand(&member.record, &member.key)?
                    } else {
                        Strand::Unknown
                    };
                    let text = molecular_identifier(
                        &member.record,
                        &assigned,
                        strand,
                        self.opts.duplex,
                        &self.header,
                    );
                    let mut tags = member.record.tags().map_err(Error::Record)?;
                    tags.set(mi, TagValue::String(text));
                    member.record.set_tags(&tags).map_err(Error::Record)?;
                }
                inferred[index].clone_from(&assigned);
                subset.push(member);
            }
            subsets.push(subset);
        }
        // The metrics, each UMI read back from its record.
        for (family, subset) in families.iter().zip(&subsets) {
            for (&index, member) in family.iter().zip(subset) {
                let Some(text) = string_attribute(&member.record, tag, &tag_name)? else {
                    continue;
                };
                let current = normalize(&member.record, &member.key, &text, self.opts.duplex)?;
                let metrics = &mut self.metrics[library].1;
                if current.contains('N') {
                    metrics.observe_n();
                    continue;
                }
                let length = current.chars().filter(|&c| c != '-').count() as f64;
                if !self.seen_first {
                    metrics.mean_umi_length = length;
                    self.seen_first = true;
                } else if metrics.mean_umi_length != length {
                    return Err(Error::Metric(
                        "UMIs of differing lengths were found.".to_owned(),
                    ));
                }
                metrics.observe(&current, &inferred[index])?;
            }
        }
        let metrics = &mut self.metrics[library].1;
        metrics.duplicate_sets_with_umi += subsets.len() as u64;
        metrics.duplicate_sets_ignoring_umi += 1;
        Ok(subsets)
    }
}
