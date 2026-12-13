//! `FlowBasedRead` of Picard 3.5.0, the production `tp` format: the key of
//! the stored bases and the `(maxHmer + 1) x flows` matrix of the
//! probability that each flow reads each run length, then the flow
//! qualities of `CollectQualityYieldMetricsFlow.getFlowQualities`.
//!
//! The matrix starts at `perHmerMin` (the read's minimal error over
//! `maxHmer`). Each base `j` of a run of length `r > 0` whose `tp[j]` is not
//! 0 puts `10^(-q_j / 10)` at length `clamp(r + tp[j], 0, maxHmer)` (added
//! when the cell was already set). A flow of length 0 takes the smaller
//! `t0` error of the bases on either side at length 1, unless `t0` is
//! absent or ignored. The called length then gets `max(0.1, 1 - sum)` of
//! the lengths below `maxHmer`. `clipProbs` puts every cell at or below
//! `perHmerMin` that is not the call back to `perHmerMin`. An unmapped read,
//! or a hard clip at an end, spreads the cells from the call up at the first
//! (last) flow that reads a base.

use noodles::bam;
use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::alignment::record::data::field::Value as TagValue;
use noodles::sam::alignment::record::data::field::value::Array;

use super::key::base_array_to_key;
use super::{FlowArgs, FlowGroup, MAX_MATRIX_CELLS, java_max, java_min};
use crate::bam_raw::HtsjdkTags;
use crate::error::{Error, Result};
use crate::java::java_round;
use crate::java_math::{log10, pow};
use crate::quality::base_qualities;
use crate::record::record_name;

/// `FlowBasedRead.MINIMAL_CALL_PROB`.
const MINIMAL_CALL_PROB: f64 = 0.1;
/// `CollectQualityYieldMetricsFlow.MIN_QUAL` and `MAX_QUAL`.
const MIN_QUAL: i64 = 0;
const MAX_QUAL: i64 = 100;

const TP: [u8; 2] = *b"tp";
const T0: [u8; 2] = *b"t0";

/// A read in flow space: its key and its probability matrix, stored flow
/// by flow (`maxHmer + 1` cells per flow).
#[derive(Clone, Debug)]
pub struct FlowRead {
    key: Vec<i32>,
    max_hmer: usize,
    per_hmer_min: f64,
    matrix: Vec<f64>,
}

fn aioobe(index: usize, length: usize) -> Error {
    Error::Metric(format!(
        "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {length}"
    ))
}

/// `getClass()` of the object htsjdk decodes a tag value into.
fn java_class(value: &TagValue<'_>) -> &'static str {
    match value {
        TagValue::Character(_) => "class java.lang.Character",
        TagValue::Int8(_)
        | TagValue::UInt8(_)
        | TagValue::Int16(_)
        | TagValue::UInt16(_)
        | TagValue::Int32(_) => "class java.lang.Integer",
        TagValue::UInt32(v) if i32::try_from(*v).is_ok() => "class java.lang.Integer",
        TagValue::UInt32(_) => "class java.lang.Long",
        TagValue::Float(_) => "class java.lang.Float",
        TagValue::String(_) => "class java.lang.String",
        TagValue::Hex(_) | TagValue::Array(Array::Int8(_) | Array::UInt8(_)) => "class [B",
        TagValue::Array(Array::Int16(_) | Array::UInt16(_)) => "class [S",
        TagValue::Array(Array::Int32(_) | Array::UInt32(_)) => "class [I",
        TagValue::Array(Array::Float(_)) => "class [F",
    }
}

/// The field of `name` htsjdk's `getAttribute` returns, `None` when absent.
fn field<'r>(
    tags: &HtsjdkTags,
    record: &'r bam::Record,
    name: [u8; 2],
) -> Result<Option<TagValue<'r>>> {
    let Some(index) = tags.position(name) else {
        return Ok(None);
    };
    match record.data().iter().nth(index) {
        Some(field) => Ok(Some(field?.1)),
        None => Ok(None),
    }
}

/// `getSignedByteArrayAttribute("tp")`: a `B:c` array or an `H` text; a
/// `B:C` array is not signed, any other type not a `byte[]`.
fn signed_bytes(value: TagValue<'_>) -> Result<Vec<i8>> {
    match value {
        TagValue::Array(Array::Int8(values)) => {
            Ok(values.iter().collect::<std::io::Result<Vec<i8>>>()?)
        }
        TagValue::Array(Array::UInt8(_)) => Err(Error::Metric(
            "htsjdk.samtools.SAMException: Value for tag tp is not signed".to_owned(),
        )),
        TagValue::Hex(hex) => {
            let text: &[u8] = hex.as_ref();
            Ok(text
                .chunks(2)
                .map(|pair| {
                    let digit = |c: u8| (c as char).to_digit(16).unwrap_or(0) as u8;
                    (digit(pair[0]) << 4 | pair.get(1).map_or(0, |&c| digit(c))) as i8
                })
                .collect())
        }
        other => Err(Error::Metric(format!(
            "htsjdk.samtools.SAMException: Value for tag tp is not a byte[]: {}",
            java_class(&other)
        ))),
    }
}

/// `SAMUtils.fastqToPhred(getStringAttribute("t0"))`: `None` without the
/// tag; each character (one per byte, as htsjdk decodes a BAM text) less 33.
fn t0_phred(value: Option<TagValue<'_>>) -> Result<Option<Vec<i8>>> {
    match value {
        None => Ok(None),
        Some(TagValue::String(text)) => {
            let bytes: &[u8] = text.as_ref();
            bytes
                .iter()
                .map(|&b| {
                    if (33..=126).contains(&b) {
                        Ok((b - 33) as i8)
                    } else {
                        Err(Error::Metric(format!(
                            "java.lang.IllegalArgumentException: Invalid fastq character: {}",
                            char::from(b)
                        )))
                    }
                })
                .collect::<Result<Vec<i8>>>()
                .map(Some)
        }
        Some(other) => Err(Error::Metric(format!(
            "htsjdk.samtools.SAMException: Value for tag t0 is not a String: {}",
            java_class(&other)
        ))),
    }
}

impl FlowRead {
    /// `new FlowBasedRead(rec, flowOrder, maxClass, fbargs)`. `tags` holds
    /// the record's tag names ([`HtsjdkTags::try_load`]).
    pub fn new(
        record: &bam::Record,
        tags: &HtsjdkTags,
        group: &FlowGroup,
        args: &FlowArgs,
    ) -> Result<Self> {
        let Some(tp_value) = field(tags, record, TP)? else {
            return Err(Error::Metric(
                "picard.PicardException: read missing flow matrix attribute: tp".to_owned(),
            ));
        };
        let max_hmer = usize::try_from(group.max_class)
            .map_err(|_| Error::Metric(format!("maximal class {} is below 0", group.max_class)))?;
        let mut qualities = Vec::new();
        base_qualities(record, &mut qualities);
        let total_min = if args.filling_value == 0.0 {
            estimate_filling_value(&qualities)
        } else {
            args.filling_value
        };
        let per_hmer_min = total_min / f64::from(group.max_class);
        let Some(flow_order) = group.flow_order.as_deref() else {
            return Err(Error::Metric(
                "java.lang.NullPointerException: Cannot invoke \"String.getBytes()\" because \
                 \"flowOrder\" is null"
                    .to_owned(),
            ));
        };
        let bases: Vec<u8> = record.sequence().iter().collect();
        let key = base_array_to_key(&bases, flow_order)?;
        let rows = max_hmer + 1;
        if rows.saturating_mul(key.len()) > MAX_MATRIX_CELLS {
            return Err(Error::Metric(format!(
                "record {}: a flow matrix of {rows} x {} cells is over the limit of {} \
                 (read group mc:{})",
                record_name(record),
                key.len(),
                MAX_MATRIX_CELLS,
                group.max_class
            )));
        }
        let mut read = FlowRead {
            matrix: vec![per_hmer_min; rows * key.len()],
            key,
            max_hmer,
            per_hmer_min,
        };
        let tp = signed_bytes(tp_value)?;
        let t0 = t0_phred(field(tags, record, T0)?)?;
        let t0 = t0.filter(|_| !args.ignore_t0_tag);
        if let Some(t0) = &t0 {
            if t0.len() != tp.len() {
                return Err(Error::Metric(format!(
                    "picard.PicardException: Illegal read len(t0)!=len(qual): {}",
                    record_name(record)
                )));
            }
        }
        let mut probs = Vec::with_capacity(qualities.len());
        let mut t0_probs = vec![0.0; if t0.is_some() { qualities.len() } else { 0 }];
        for (i, &q) in qualities.iter().enumerate() {
            probs.push(pow(10.0, -f64::from(q) / 10.0));
            if let Some(t0) = &t0 {
                let qq = *t0.get(i).ok_or_else(|| aioobe(i, t0.len()))?;
                t0_probs[i] = pow(10.0, -f64::from(qq) / 10.0);
            }
        }
        read.fill(
            &probs,
            &tp,
            t0.as_ref().map(|_| t0_probs.as_slice()),
            total_min,
        )?;
        read.clip_probs();
        let unmapped = record.flags().is_unmapped();
        let cigar = record.cigar();
        let hard = |op: Option<std::io::Result<noodles::sam::alignment::record::cigar::Op>>,
                    which: &str|
         -> Result<bool> {
            match op {
                Some(op) => {
                    let op = op?;
                    Ok(op.kind() == Kind::HardClip && op.len() > 0)
                }
                None => Err(Error::Metric(format!(
                    "java.lang.NullPointerException: Cannot invoke \
                     \"htsjdk.samtools.CigarElement.getOperator()\" because the return value of \
                     \"htsjdk.samtools.Cigar.get{which}CigarElement()\" is null"
                ))),
            }
        };
        if unmapped || hard(cigar.iter().next(), "First")? {
            read.spread(first_non_zero(&read.key))?;
        }
        if unmapped || hard(cigar.iter().last(), "Last")? {
            read.spread(last_non_zero(&read.key))?;
        }
        Ok(read)
    }

    pub fn key(&self) -> &[i32] {
        &self.key
    }

    pub fn max_hmer(&self) -> usize {
        self.max_hmer
    }

    /// The `maxHmer + 1` cells of one flow, run length 0 first.
    pub fn column(&self, flow: usize) -> &[f64] {
        let rows = self.max_hmer + 1;
        &self.matrix[flow * rows..(flow + 1) * rows]
    }

    fn cell(&self, hmer: usize, flow: usize) -> f64 {
        self.matrix[flow * (self.max_hmer + 1) + hmer]
    }

    fn cell_mut(&mut self, hmer: usize, flow: usize) -> &mut f64 {
        &mut self.matrix[flow * (self.max_hmer + 1) + hmer]
    }

    /// The flow loop of `readFlowMatrix`: `parseSingleHmer`,
    /// `parseZeroQuals` and the call probability of each flow.
    fn fill(&mut self, probs: &[f64], tp: &[i8], t0: Option<&[f64]>, total_min: f64) -> Result<()> {
        let max_hmer = self.max_hmer;
        let mut offset = 0usize;
        for flow in 0..self.key.len() {
            let run = self.key[flow];
            let length = run as usize;
            if run > 0 {
                for i in offset..offset + length {
                    let t = i32::from(*tp.get(i).ok_or_else(|| aioobe(i, tp.len()))?);
                    if t != 0 {
                        let loc = (run + t).min(max_hmer as i32).max(0) as usize;
                        let p = *probs.get(i).ok_or_else(|| aioobe(i, probs.len()))?;
                        let min = self.per_hmer_min;
                        let cell = self.cell_mut(loc, flow);
                        if *cell == min {
                            *cell = p;
                        } else {
                            *cell += p;
                        }
                    }
                }
            }
            if run == 0 {
                if let Some(t0) = t0 {
                    self.zero_quals(t0, flow, offset, total_min)?;
                }
            }
            let mut total_error = 0.0;
            for k in 0..max_hmer {
                total_error += self.cell(k, flow);
            }
            let call = java_max(MINIMAL_CALL_PROB, 1.0 - total_error);
            *self.cell_mut(length.min(max_hmer), flow) = call;
            offset += length;
        }
        Ok(())
    }

    /// `parseZeroQuals`: the smaller `t0` error of the two neighbouring
    /// bases at length 1, never on a read's edge.
    fn zero_quals(&mut self, t0: &[f64], flow: usize, offset: usize, total_min: f64) -> Result<()> {
        if offset == 0 || offset == t0.len() {
            return Ok(());
        }
        let before = *t0
            .get(offset - 1)
            .ok_or_else(|| aioobe(offset - 1, t0.len()))?;
        let at = *t0.get(offset).ok_or_else(|| aioobe(offset, t0.len()))?;
        let smaller = java_min(before, at);
        let value = if smaller <= total_min {
            self.per_hmer_min
        } else {
            smaller
        };
        if self.max_hmer < 1 {
            return Err(aioobe(1, 1));
        }
        let cell = self.cell_mut(1, flow);
        *cell = java_max(*cell, value);
        Ok(())
    }

    /// `clipProbs`.
    fn clip_probs(&mut self) {
        for hmer in 0..self.max_hmer {
            for flow in 0..self.key.len() {
                if self.cell(hmer, flow) <= self.per_hmer_min && self.key[flow] != hmer as i32 {
                    *self.cell_mut(hmer, flow) = self.per_hmer_min;
                }
            }
        }
    }

    /// `spreadFlowLengthProbsAcrossCountsAtFlow`.
    fn spread(&mut self, flow: Option<usize>) -> Result<()> {
        let Some(flow) = flow else {
            return Ok(());
        };
        let call = self.key[flow];
        if call == 0 {
            return Err(Error::Metric(
                "java.lang.IllegalStateException: Boundary key value should not be zero for the \
                 spreading"
                    .to_owned(),
            ));
        }
        let number = self.max_hmer as i32 - call + 1;
        let first = call as usize;
        let mut total = 0.0;
        for hmer in first..=self.max_hmer {
            total += self.cell(hmer, flow);
        }
        let fill = java_max(total / f64::from(number), self.per_hmer_min);
        for hmer in first..=self.max_hmer {
            *self.cell_mut(hmer, flow) = fill;
        }
        Ok(())
    }

    /// `getProb(flow, hmer)`: the cell, at most 1 (NaN reads as 1).
    fn prob(&self, flow: usize, hmer: usize) -> f64 {
        let p = self.cell(hmer.min(self.max_hmer), flow);
        if p <= 1.0 { p } else { 1.0 }
    }

    /// `computeErrorProb` of each flow: one less the normalized probability
    /// of the call.
    pub fn error_probs(&self) -> Vec<f64> {
        let mut column = vec![0.0; self.max_hmer + 1];
        (0..self.key.len())
            .map(|flow| {
                let mut sum = 0.0;
                for (hmer, cell) in column.iter_mut().enumerate() {
                    *cell = self.prob(flow, hmer);
                    sum += *cell;
                }
                for cell in column.iter_mut() {
                    *cell /= sum;
                }
                1.0 - column[(self.key[flow] as usize).min(self.max_hmer)]
            })
            .collect()
    }

    /// `getFlowQualities`: 100 for an error of 0, else
    /// `Math.round(-10 * log10(error))` clamped to 0 to 100.
    pub fn flow_qualities(&self) -> Vec<i32> {
        self.error_probs()
            .into_iter()
            .map(|error| quality_of(error) as i32)
            .collect()
    }
}

/// One flow quality from its error probability.
pub fn quality_of(error: f64) -> i64 {
    if error == 0.0 {
        MAX_QUAL
    } else {
        java_round(-10.0 * log10(error)).clamp(MIN_QUAL, MAX_QUAL)
    }
}

/// `estimateFillingValue`: `10^(-maxQual / 10)` of the largest quality (as
/// a Java `byte`), 40 when it is 0 or there is none.
pub fn estimate_filling_value(qualities: &[i8]) -> f64 {
    let mut max = 0.0f64;
    for &q in qualities {
        if f64::from(q) > max {
            max = f64::from(q);
        }
    }
    if max == 0.0 {
        max = 40.0;
    }
    pow(10.0, -max / 10.0)
}

fn first_non_zero(key: &[i32]) -> Option<usize> {
    key.iter().position(|&k| k != 0)
}

fn last_non_zero(key: &[i32]) -> Option<usize> {
    key.iter().rposition(|&k| k != 0)
}
