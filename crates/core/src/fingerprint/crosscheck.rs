//! The pieces of Picard 3.5.0's `CrosscheckFingerprints` that sit between
//! the fingerprints of the inputs and the rows: the chain of three Java
//! maps whose iteration orders give the row order, the merge of a group,
//! the result of a LOD (`getMatchResults`) and the matrix text
//! (`writeMatrix`).
//!
//! The three maps, each filled in the previous one's iteration order:
//!
//! 1. `fingerprintFiles`' `ConcurrentHashMap(files)`, each file's own map
//!    put in file order ([`first_map`], [`crate::java::concurrent_hash_map_order`]);
//! 2. `capFingerprints`' `toMap` into a `HashMap<FingerprintIdDetails, _>`
//!    ([`cap_all`]);
//! 3. `mergeFingerprintsBy`: `groupingBy` the group key into a
//!    `HashMap<String, List>` (`computeIfAbsent` order), then `toMap` keyed
//!    by each group's details ([`merge_by`]).
//!
//! A tree bin in any of them is refused: its order is not modelled.

use crate::error::{Error, Result};
use crate::java::{
    compute_if_absent_order, concurrent_hash_map_order, hash_map_order_checked,
    number_format_en_us, string_hash_code,
};

use super::{CrosscheckBy, Fingerprint, IdDetails};

/// One entry of a map of fingerprints by their details.
#[derive(Clone, Debug)]
pub struct Keyed {
    pub details: IdDetails,
    pub fp: Fingerprint,
}

/// The refusal of a map whose order passes through a Java tree bin.
fn tree_bin(map: &str, what: &str, hashes: &[i32]) -> Error {
    let capacity = hashes.len().max(64).next_power_of_two();
    let mask = (capacity - 1) as i32;
    let mut counts = std::collections::HashMap::new();
    for &h in hashes {
        *counts
            .entry((h ^ ((h as u32) >> 16) as i32) & mask)
            .or_insert(0usize) += 1;
    }
    let most = counts.values().copied().max().unwrap_or(0);
    Error::Metric(format!(
        "{most} {what} fall in one {map} bin, which Java turns into a tree; bammetrics does not \
         model that order"
    ))
}

/// Entries in the order `order` gives.
fn reordered<T>(items: Vec<T>, order: &[usize]) -> Vec<T> {
    let mut slots: Vec<Option<T>> = items.into_iter().map(Some).collect();
    order
        .iter()
        .map(|&i| slots[i].take().expect("each entry once"))
        .collect()
}

/// `fingerprintFiles`' map at one thread: `new ConcurrentHashMap<>(files)`
/// filled by `putAll` of each file's map (each already in its own
/// `HashMap` order) in file order. A key equal to an earlier one (a file
/// given twice) keeps the earlier place and takes the later fingerprint, as
/// `putVal` replaces a value.
pub fn first_map(per_file: Vec<Vec<(IdDetails, Fingerprint)>>, files: usize) -> Result<Vec<Keyed>> {
    let mut entries: Vec<Keyed> = Vec::new();
    let mut place: std::collections::HashMap<IdDetails, usize> = std::collections::HashMap::new();
    let mut hashes: Vec<Vec<i32>> = Vec::with_capacity(per_file.len());
    for file in per_file {
        let mut file_hashes = Vec::with_capacity(file.len());
        for (details, fp) in file {
            match place.get(&details) {
                Some(&at) => entries[at].fp = fp,
                None => {
                    file_hashes.push(details.java_hash());
                    place.insert(details.clone(), entries.len());
                    entries.push(Keyed { details, fp });
                }
            }
        }
        hashes.push(file_hashes);
    }
    let order = concurrent_hash_map_order(files, &hashes).ok_or_else(|| {
        let flat: Vec<i32> = hashes.iter().flatten().copied().collect();
        tree_bin("ConcurrentHashMap", "fingerprints", &flat)
    })?;
    Ok(reordered(entries, &order))
}

/// `capFingerprints`: every block of every fingerprint capped at
/// `-max_effect` ([`super::Probs::cap`]), the entries put by `toMap` into a
/// `HashMap` in `map`'s order.
pub fn cap_all(map: Vec<Keyed>, max_effect: f64) -> Result<Vec<Keyed>> {
    let capped: Vec<Keyed> = map
        .into_iter()
        .map(|entry| Keyed {
            fp: Fingerprint {
                sample: entry.fp.sample.clone(),
                blocks: entry
                    .fp
                    .blocks
                    .iter()
                    .map(|(key, probs)| (*key, probs.cap(-max_effect)))
                    .collect(),
            },
            details: entry.details,
        })
        .collect();
    let hashes: Vec<i32> = capped.iter().map(|e| e.details.java_hash()).collect();
    let order = hash_map_order_checked(&hashes)
        .ok_or_else(|| tree_bin("HashMap", "fingerprints", &hashes))?;
    Ok(reordered(capped, &order))
}

/// `mergeFingerprintsBy(map, by)`: the entries grouped by
/// [`IdDetails::group_key`] (`groupingBy`, each group's entries in `map`'s
/// order), then each group put by `toMap` into a `HashMap` keyed by its
/// details: a single entry's own, or `new FingerprintIdDetails()` merged
/// with every entry's; `group` set to the key. A group's fingerprint is
/// the single distinct one (empty fingerprints are equal, so they count
/// once), else a new fingerprint of the first entry's sample merged with
/// every non-empty one in `map`'s order: the first deep-copied (capped
/// again), the rest summed. Picard merges in the order of a `HashSet`
/// hashed by identity, which changes from one JVM run to the next.
pub fn merge_by(map: Vec<Keyed>, by: CrosscheckBy) -> Result<Vec<Keyed>> {
    Ok(merge_by_origins(map, by)?
        .into_iter()
        .map(|(entry, _)| entry)
        .collect())
}

/// What `Fingerprint.getSource` and `getInfo` give for a merged entry: a
/// group of one distinct fingerprint keeps that fingerprint's file URI and
/// its read group's `PU` (none for a VCF sample); a merged fingerprint has
/// no source and the group key as its info (`by.apply(firstDetail)`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Origin {
    pub source: Option<String>,
    pub info: Option<String>,
}

/// [`merge_by`], each entry with its [`Origin`]. Two blocks of different
/// kinds fail with Picard's sentence ([`Fingerprint::try_merge`]).
pub fn merge_by_origins(map: Vec<Keyed>, by: CrosscheckBy) -> Result<Vec<(Keyed, Origin)>> {
    let mut keys: Vec<String> = Vec::new();
    let mut members: Vec<Vec<usize>> = Vec::new();
    let mut index: std::collections::HashMap<String, usize> = std::collections::HashMap::new();
    for (i, entry) in map.iter().enumerate() {
        let key = entry.details.group_key(by);
        match index.get(&key) {
            Some(&g) => members[g].push(i),
            None => {
                index.insert(key.clone(), keys.len());
                keys.push(key);
                members.push(vec![i]);
            }
        }
    }
    let key_hashes: Vec<i32> = keys.iter().map(|k| string_hash_code(k)).collect();
    let group_order = compute_if_absent_order(&key_hashes)
        .ok_or_else(|| tree_bin("HashMap", "group keys", &key_hashes))?;
    let mut merged: Vec<(Keyed, Origin)> = Vec::with_capacity(keys.len());
    for g in group_order {
        let list = &members[g];
        let mut details = if list.len() == 1 {
            map[list[0]].details.clone()
        } else {
            list.iter()
                .fold(IdDetails::default(), |acc, &i| acc.merge(&map[i].details))
        };
        details.group = Some(keys[g].clone());
        let non_empty: Vec<usize> = list
            .iter()
            .copied()
            .filter(|&i| !map[i].fp.blocks.is_empty())
            .collect();
        let distinct = non_empty.len() + usize::from(non_empty.len() < list.len());
        let (fp, origin) = if distinct == 1 {
            let single = non_empty.first().copied().unwrap_or(list[0]);
            let origin = Origin {
                source: Some(map[single].details.file.clone()).filter(|f| !f.is_empty()),
                info: map[single].details.platform_unit.clone(),
            };
            (map[single].fp.clone(), origin)
        } else {
            let mut fp = Fingerprint::new(map[list[0]].details.sample.clone());
            for &i in &non_empty {
                fp.try_merge(&map[i].fp).map_err(Error::Metric)?;
            }
            let origin = Origin {
                source: None,
                info: Some(keys[g].clone()),
            };
            (fp, origin)
        };
        merged.push((Keyed { details, fp }, origin));
    }
    let mut seen = std::collections::HashSet::new();
    for (entry, _) in &merged {
        if !seen.insert(&entry.details) {
            return Err(Error::Metric(format!(
                "Two {} groups merge to the same details (group {}): Picard 3.5.0 fails with an \
                 IllegalStateException (Duplicate key)",
                by.name(),
                entry.details.group.as_deref().unwrap_or("")
            )));
        }
    }
    let hashes: Vec<i32> = merged.iter().map(|(e, _)| e.details.java_hash()).collect();
    let order = hash_map_order_checked(&hashes)
        .ok_or_else(|| tree_bin("HashMap", "group details", &hashes))?;
    Ok(reordered(merged, &order))
}

/// `CrosscheckMetric.FingerprintResult`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FingerprintResult {
    ExpectedMatch,
    ExpectedMismatch,
    UnexpectedMatch,
    UnexpectedMismatch,
    Inconclusive,
}

impl FingerprintResult {
    /// `name()`.
    pub fn name(self) -> &'static str {
        match self {
            FingerprintResult::ExpectedMatch => "EXPECTED_MATCH",
            FingerprintResult::ExpectedMismatch => "EXPECTED_MISMATCH",
            FingerprintResult::UnexpectedMatch => "UNEXPECTED_MATCH",
            FingerprintResult::UnexpectedMismatch => "UNEXPECTED_MISMATCH",
            FingerprintResult::Inconclusive => "INCONCLUSIVE",
        }
    }

    /// `isExpected()`: the two expected results.
    pub fn is_expected(self) -> bool {
        matches!(
            self,
            FingerprintResult::ExpectedMatch | FingerprintResult::ExpectedMismatch
        )
    }
}

/// `getMatchResults(expected, lod)` at `LOD_THRESHOLD` `threshold`: an
/// expected pair is an unexpected mismatch below `threshold`, else an
/// expected match above `-threshold`, else inconclusive; another pair an
/// unexpected match above `-threshold`, else an expected mismatch below
/// `threshold`, else inconclusive. So a LOD of exactly 0 at threshold 0 is
/// inconclusive, and a threshold above 0 leaves no inconclusive band.
pub fn result(lod: f64, threshold: f64, expected: bool) -> FingerprintResult {
    if expected {
        if lod < threshold {
            FingerprintResult::UnexpectedMismatch
        } else if lod > -threshold {
            FingerprintResult::ExpectedMatch
        } else {
            FingerprintResult::Inconclusive
        }
    } else if lod > -threshold {
        FingerprintResult::UnexpectedMatch
    } else if lod < threshold {
        FingerprintResult::ExpectedMismatch
    } else {
        FingerprintResult::Inconclusive
    }
}

/// `writeMatrix`: `CROSSCHECK_BY`'s name and a tab before each column key,
/// then per row its key and a tab before each LOD as `NumberFormat`
/// prints it in `en_US` with at most 4 fraction digits; `\n` after each
/// line.
pub fn matrix_text(
    by: CrosscheckBy,
    rows: &[String],
    cols: &[String],
    lods: &[Vec<f64>],
) -> String {
    let mut text = String::from(by.name());
    for col in cols {
        text.push('\t');
        text.push_str(col);
    }
    text.push('\n');
    for (row, values) in rows.iter().zip(lods) {
        text.push_str(row);
        for &lod in values {
            text.push('\t');
            text.push_str(&number_format_en_us(lod));
        }
        text.push('\n');
    }
    text
}
