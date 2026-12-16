//! `ReadStructure`, `ReadDescriptor` and the output cycles of
//! `OutputMapping`.

use super::{MAX_DESCRIPTORS, MAX_TOTAL_CYCLES, named, picard};
use crate::error::Result;

/// `ReadType`, in declaration order.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Kind {
    Template,
    Barcode,
    MolecularIndex,
    Skip,
}

impl Kind {
    fn of(c: u8) -> Option<Self> {
        match c {
            b'T' => Some(Kind::Template),
            b'B' => Some(Kind::Barcode),
            b'M' => Some(Kind::MolecularIndex),
            b'S' => Some(Kind::Skip),
            _ => None,
        }
    }

    pub fn letter(self) -> char {
        match self {
            Kind::Template => 'T',
            Kind::Barcode => 'B',
            Kind::MolecularIndex => 'M',
            Kind::Skip => 'S',
        }
    }
}

/// `ReadStructure.ReadStructureMsg`.
const FORMAT_MESSAGE: &str = "Read structure must be formatted as follows: <number of bases><type><number of bases><type>...<number of bases> where number of bases is a positive (NON-ZERO) integer and type is one of the following characters T,B,M,S (e.g. 76T8B68T would denote a paired-end run with a 76 base first end an 8 base barcode followed by a 68 base second end).";

/// A parsed read structure: each descriptor's length and kind.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ReadStructure {
    pub descriptors: Vec<(u32, Kind)>,
}

impl ReadStructure {
    /// `new ReadStructure(String)`: the pattern `^((\d+)([TBMS]{1}))+$`,
    /// `Integer.parseInt` of each length, then the list constructor.
    pub fn parse(text: &str) -> Result<Self> {
        let bytes = text.as_bytes();
        let mut pieces: Vec<(&str, Kind)> = Vec::new();
        let bad = || {
            picard(format!(
                "{text} cannot be parsed as a ReadStructure! {FORMAT_MESSAGE}"
            ))
        };
        let mut at = 0;
        if bytes.is_empty() {
            return Err(bad());
        }
        while at < bytes.len() {
            let start = at;
            while at < bytes.len() && bytes[at].is_ascii_digit() {
                at += 1;
            }
            let kind = bytes.get(at).copied().and_then(Kind::of);
            match kind {
                Some(kind) if at > start => {
                    pieces.push((&text[start..at], kind));
                    at += 1;
                }
                _ => return Err(bad()),
            }
        }
        if pieces.len() > MAX_DESCRIPTORS {
            return Err(named(format!(
                "the read structure holds {} descriptors, more than {MAX_DESCRIPTORS}",
                pieces.len()
            )));
        }
        let mut descriptors = Vec::with_capacity(pieces.len());
        for (digits, kind) in pieces {
            let length = crate::java::parse_integer(digits, 32).map_err(picard)?;
            descriptors.push((length, kind));
        }
        Self::from_descriptors(descriptors)
    }

    /// `new ReadStructure(List<ReadDescriptor>)`: at least one descriptor,
    /// every length above 0; the total under [`MAX_TOTAL_CYCLES`].
    pub fn from_descriptors(descriptors: Vec<(i64, Kind)>) -> Result<Self> {
        if descriptors.is_empty() {
            return Err(picard("ReadStructure does not support 0 length clusters!"));
        }
        if descriptors.len() > MAX_DESCRIPTORS {
            return Err(named(format!(
                "the read structure holds {} descriptors, more than {MAX_DESCRIPTORS}",
                descriptors.len()
            )));
        }
        let mut total: i64 = 0;
        let mut out = Vec::with_capacity(descriptors.len());
        for (length, kind) in descriptors {
            if length <= 0 {
                return Err(picard(format!(
                    "ReadStructure only supports ReadDescriptor lengths > 0, found({length})"
                )));
            }
            total += length;
            if total > MAX_TOTAL_CYCLES {
                return Err(named(format!(
                    "the read structure holds more than {MAX_TOTAL_CYCLES} cycles"
                )));
            }
            out.push((length as u32, kind));
        }
        Ok(Self { descriptors: out })
    }

    /// `totalCycles`.
    pub fn total_cycles(&self) -> u32 {
        self.descriptors.iter().map(|&(length, _)| length).sum()
    }

    /// `OutputMapping.getOutputCycles`: the 1-based cycles of every
    /// descriptor that is not a skip.
    pub fn output_cycles(&self) -> Vec<u32> {
        let mut cycles = Vec::new();
        let mut cycle = 0;
        for &(length, kind) in &self.descriptors {
            for _ in 0..length {
                cycle += 1;
                if kind != Kind::Skip {
                    cycles.push(cycle);
                }
            }
        }
        cycles
    }

    /// `OutputMapping.getOutputReadLengths`.
    pub fn output_lengths(&self) -> Vec<u32> {
        self.descriptors
            .iter()
            .filter(|&&(_, kind)| kind != Kind::Skip)
            .map(|&(length, _)| length)
            .collect()
    }

    /// `new OutputMapping(readStructure)`: the non-skip descriptors make a
    /// read structure of their own, so an all-skip structure fails.
    pub fn check_output(&self) -> Result<()> {
        if self.output_lengths().is_empty() {
            return Err(picard("ReadStructure does not support 0 length clusters!"));
        }
        Ok(())
    }

    /// Non-skip descriptors in declaration order (`getOutputReadStructure`).
    pub fn output_descriptors(&self) -> Vec<(u32, Kind)> {
        self.descriptors
            .iter()
            .copied()
            .filter(|&(_, kind)| kind != Kind::Skip)
            .collect()
    }

    /// `hasSampleBarcode`: at least one `B` descriptor.
    pub fn has_sample_barcode(&self) -> bool {
        self.descriptors
            .iter()
            .any(|&(_, kind)| kind == Kind::Barcode)
    }

    /// Count of descriptors of `kind`.
    pub fn count(&self, kind: Kind) -> usize {
        self.descriptors.iter().filter(|&&(_, k)| k == kind).count()
    }

    /// 0-based indices of `kind` among the non-skip (output) reads.
    pub fn output_indices(&self, kind: Kind) -> Vec<usize> {
        self.descriptors
            .iter()
            .filter(|&&(_, k)| k != Kind::Skip)
            .enumerate()
            .filter(|(_, (_, k))| *k == kind)
            .map(|(i, _)| i)
            .collect()
    }
}

impl std::fmt::Display for ReadStructure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        for &(length, kind) in &self.descriptors {
            write!(f, "{length}{}", kind.letter())?;
        }
        Ok(())
    }
}

/// htsjdk `StringUtil.intValuesToString`: the values joined by `, `.
pub fn int_values_to_string(values: &[u32]) -> String {
    values
        .iter()
        .map(u32::to_string)
        .collect::<Vec<_>>()
        .join(", ")
}
