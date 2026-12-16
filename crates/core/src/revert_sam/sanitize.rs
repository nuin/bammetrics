//! `SANITIZE`: the quality format of each read group
//! (`createReadGroupFormatMap`), the records of one read name kept or
//! discarded (`sanitize`), and the discard check.

use std::collections::HashMap;

use noodles::sam;

use super::edit::{FIRST, PAIRED, SECOND, mismatched};
use crate::bam_raw::{RawRecord, TagValue};
use crate::error::{Error, Result};
use crate::fastq::quality_format::{Context, Detector, MAX_RECORDS, QualityFormat};

/// The read group id of `record`: its `RG` text.
pub(super) fn read_group(record: &RawRecord) -> Result<Option<Vec<u8>>> {
    Ok(match record.tag(*b"RG").map_err(Error::Record)? {
        Some(TagValue::String(id)) => Some(id),
        _ => None,
    })
}

/// One read group's detector.
struct Group {
    id: Vec<u8>,
    detector: Detector,
    seen: usize,
}

/// `createReadGroupFormatMap` in the one read of the input: for each
/// header read group, `QualityEncodingDetector.detect` over its first
/// 10,000 records as read (secondary and supplementary included, before
/// the edit). Picard reads the input again once per read group through a
/// `FilteringSamIterator` that calls `getReadGroup().getId()` on each
/// record it passes; a record whose read group the header lacks is its
/// `NullPointerException` once any read group still looks past it (fewer
/// than 10,001 of its records before it).
pub struct Detection {
    groups: Vec<Group>,
    index: HashMap<Vec<u8>, usize>,
    restore: bool,
    /// The first record no read group of the header holds, while some
    /// group still read past it.
    orphan: Option<Vec<u8>>,
}

impl Detection {
    pub fn new(header: &sam::Header, restore: bool) -> Self {
        let groups: Vec<Group> = header
            .read_groups()
            .keys()
            .map(|id| Group {
                id: id.to_vec(),
                detector: Detector::default(),
                seen: 0,
            })
            .collect();
        let index = groups
            .iter()
            .enumerate()
            .map(|(at, g)| (g.id.clone(), at))
            .collect();
        Self {
            groups,
            index,
            restore,
            orphan: None,
        }
    }

    /// The quality text htsjdk's detector reads of `record`: `OQ` when
    /// restoring and present, else `getBaseQualityString` (`*` for none).
    fn text(&self, record: &RawRecord) -> Result<Vec<u8>> {
        if self.restore
            && let Some(TagValue::String(text)) = record.tag(*b"OQ").map_err(Error::Record)?
            && !text.is_empty()
        {
            return Ok(text);
        }
        let quals = record.qualities();
        if quals.is_empty() || quals[0] == 0xFF {
            return Ok(b"*".to_vec());
        }
        Ok(quals
            .iter()
            .map(|&q| u8::try_from(u16::from(q) + 33).unwrap_or(u8::MAX))
            .collect())
    }

    /// See one record as read.
    pub fn see(&mut self, record: &RawRecord) -> Result<()> {
        match read_group(record)?.and_then(|id| self.index.get(&id).copied()) {
            Some(at) => {
                if self.groups[at].seen < MAX_RECORDS {
                    let text = self.text(record)?;
                    self.groups[at].detector.add(&text);
                }
                let group = &mut self.groups[at];
                group.seen = (group.seen + 1).min(MAX_RECORDS + 1);
            }
            None => {
                if self.orphan.is_none() && self.groups.iter().any(|g| g.seen <= MAX_RECORDS) {
                    self.orphan = Some(record.name().to_vec());
                }
            }
        }
        Ok(())
    }

    /// The format of each read group with a record, by id: the first
    /// error in header order, then htsjdk's refusal of Solexa.
    pub fn formats(self) -> Result<HashMap<Vec<u8>, QualityFormat>> {
        if let Some(name) = self.orphan {
            return Err(Error::Metric(format!(
                "RevertSam: record {}: its RG names no read group of the header, so SANITIZE \
                 cannot detect its quality format (Picard: NullPointerException)",
                String::from_utf8_lossy(&name)
            )));
        }
        let mut formats = HashMap::new();
        for group in self.groups {
            if group.seen == 0 {
                continue;
            }
            let format = group.detector.best_guess(Context::Sam, None)?;
            formats.insert(group.id, format);
        }
        if formats.values().any(|f| *f == QualityFormat::Solexa) {
            return Err(Error::Metric(
                "No quality score encoding conversion implemented for Solexa".to_owned(),
            ));
        }
        Ok(formats)
    }
}

/// What the sanitize step counted.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Tally {
    pub total: u64,
    pub discarded: u64,
}

/// `sanitize` on the records of one read name in queryname order: the
/// records kept, in order.
pub fn sanitize_group(
    group: Vec<RawRecord>,
    keep_first: bool,
    tally: &mut Tally,
) -> Vec<RawRecord> {
    let n = group.len() as u64;
    tally.total += n;
    if group.iter().any(mismatched) {
        tally.discarded += n;
        return Vec::new();
    }
    let (mut firsts, mut seconds, mut unpaired) = (0u32, 0u32, 0u32);
    let (mut first, mut second, mut single) = (None, None, None);
    for (at, record) in group.iter().enumerate() {
        let flags = record.flags();
        if flags & PAIRED == 0 {
            single.get_or_insert(at);
            unpaired += 1;
            continue;
        }
        if flags & FIRST != 0 {
            first.get_or_insert(at);
            firsts += 1;
        }
        if flags & SECOND != 0 {
            second.get_or_insert(at);
            seconds += 1;
        }
    }
    if firsts > 0 || seconds > 0 {
        if firsts == 1 && seconds == 1 {
            return group;
        }
        if keep_first && let (Some(f), Some(s)) = (first, second) {
            tally.discarded += n - 2;
            let mut group = group;
            let second = std::mem::take(&mut group[s]);
            let first = std::mem::take(&mut group[f]);
            return vec![first, second];
        }
        tally.discarded += n;
        return Vec::new();
    }
    if unpaired > 1 {
        if keep_first && let Some(at) = single {
            tally.discarded += n - 1;
            let mut group = group;
            return vec![std::mem::take(&mut group[at])];
        }
        tally.discarded += n;
        return Vec::new();
    }
    group
}

/// The qualities of a kept record of an `Illumina` read group: each byte
/// less 31, in Java `byte` arithmetic.
pub fn shift_illumina(record: &mut RawRecord) {
    record
        .qualities_mut()
        .iter_mut()
        .for_each(|q| *q = q.wrapping_sub(31));
}

/// `new DecimalFormat("0.000%").format(value)`: the value times 100 with
/// three decimals, rounded half to even, then `%`; NaN prints `NaN`.
pub fn percent(value: f64) -> String {
    if value.is_nan() {
        return "NaN".to_owned();
    }
    if value.is_infinite() {
        return if value > 0.0 { "∞%" } else { "-∞%" }.to_owned();
    }
    let scaled = value * 100.0;
    let text = format!("{}", scaled.abs());
    let (whole, fraction) = match text.split_once('.') {
        Some((w, f)) => (w.to_owned(), f.to_owned()),
        None => (text.clone(), String::new()),
    };
    let mut digits: Vec<u8> = whole
        .bytes()
        .chain(fraction.bytes())
        .map(|b| b - b'0')
        .collect();
    let keep = whole.len() + 3;
    while digits.len() < keep {
        digits.push(0);
    }
    let rest = &digits[keep..];
    let round_up = match rest.first() {
        None => false,
        Some(&d) if d > 5 => true,
        Some(&d) if d < 5 => false,
        Some(_) if rest[1..].iter().any(|&d| d != 0) => true,
        Some(_) => keep > 0 && digits[keep - 1] % 2 == 1,
    };
    digits.truncate(keep);
    if round_up {
        let mut at = keep;
        loop {
            if at == 0 {
                digits.insert(0, 1);
                break;
            }
            at -= 1;
            if digits[at] == 9 {
                digits[at] = 0;
            } else {
                digits[at] += 1;
                break;
            }
        }
    }
    let split = digits.len() - 3;
    let whole: String = digits[..split]
        .iter()
        .map(|d| char::from(b'0' + d))
        .collect();
    let whole = whole.trim_start_matches('0');
    let whole = if whole.is_empty() { "0" } else { whole };
    let fraction: String = digits[split..]
        .iter()
        .map(|d| char::from(b'0' + d))
        .collect();
    let sign = if value < 0.0 && digits.iter().any(|&d| d != 0) {
        "-"
    } else {
        ""
    };
    format!("{sign}{whole}.{fraction}%")
}

/// The discard check after the output is written: more than
/// `MAX_DISCARD_FRACTION` discarded fails.
pub fn check_discards(tally: Tally, max: f64) -> Result<()> {
    let fraction = tally.discarded as f64 / tally.total as f64;
    if fraction > max {
        return Err(Error::Metric(format!(
            "Discarded {} which is above MAX_DISCARD_FRACTION of {}",
            percent(fraction),
            percent(max)
        )));
    }
    Ok(())
}
