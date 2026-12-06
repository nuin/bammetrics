//! htsjdk 5.0.0 `QualityEncodingDetector`, `SolexaQualityConverter` and
//! Picard 3.5.0 FastqToSam's conversion of a quality character.
//!
//! Three schemes over ASCII values: Standard (Phred+33) 33 to 126 with at
//! least one value in 33 to 58 when the expected values are checked, Solexa
//! 59 to 126, Illumina (Phred+64) 64 to 126. FastqToSam reads the first
//! [`MAX_RECORDS`] records, one reader after the other in turn, and guesses
//! from the set of quality bytes seen ([`Detector::best_guess`]).

use super::{FastqRecord, Reader};
use crate::error::{Error, Result};

/// `QualityEncodingDetector.DEFAULT_MAX_RECORDS_TO_ITERATE`.
pub const MAX_RECORDS: usize = 10_000;

/// htsjdk `FastqQualityFormat`, in `EnumSet` order.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum QualityFormat {
    Solexa,
    Illumina,
    Standard,
}

impl QualityFormat {
    pub const ALL: [QualityFormat; 3] = [
        QualityFormat::Solexa,
        QualityFormat::Illumina,
        QualityFormat::Standard,
    ];

    /// The enum constant's name.
    pub fn name(self) -> &'static str {
        match self {
            QualityFormat::Solexa => "Solexa",
            QualityFormat::Illumina => "Illumina",
            QualityFormat::Standard => "Standard",
        }
    }

    /// The constant named `text`, case and all, as Picard's option parser
    /// takes it.
    pub fn parse(text: &str) -> Option<QualityFormat> {
        Self::ALL.into_iter().find(|f| f.name() == text)
    }

    /// The ASCII range the scheme allows, and the range one value must fall
    /// in when the expected values are checked.
    fn scheme(self) -> ((u8, u8), Option<(u8, u8)>) {
        match self {
            QualityFormat::Solexa => ((59, 126), None),
            QualityFormat::Illumina => ((64, 126), None),
            QualityFormat::Standard => ((33, 126), Some((33, 58))),
        }
    }
}

/// htsjdk `QualityEncodingDetector.FileContext`: the tie between Illumina
/// and Standard goes to Illumina in a FASTQ, to Standard in a SAM file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Context {
    Fastq,
    Sam,
}

/// The quality bytes seen, as `QualityAggregator` keeps them.
#[derive(Clone)]
pub struct Detector {
    seen: [bool; 256],
}

impl Default for Detector {
    fn default() -> Self {
        Self { seen: [false; 256] }
    }
}

impl Detector {
    /// Every byte of a quality line: the UTF-8 bytes of the text, as
    /// `getBaseQualityString().getBytes()` gives them, so a character beyond
    /// ASCII gives bytes no scheme allows.
    pub fn add(&mut self, qualities: &[u8]) {
        for &b in qualities {
            self.seen[usize::from(b)] = true;
        }
    }

    /// `generateCandidateQualities`, in `EnumSet` order. With nothing seen
    /// no format is excluded (FastqToSam and RevertSam always see a value).
    pub fn candidates(&self, check_expected: bool) -> Vec<QualityFormat> {
        let seen: Vec<u8> = (0..=255u8).filter(|&b| self.seen[usize::from(b)]).collect();
        if seen.is_empty() {
            return QualityFormat::ALL.to_vec();
        }
        QualityFormat::ALL
            .into_iter()
            .filter(|format| {
                let ((low, high), expected) = format.scheme();
                let in_range = seen.iter().all(|&b| (low..=high).contains(&b));
                let evidence = match expected {
                    Some((low, high)) if check_expected => {
                        seen.iter().any(|&b| (low..=high).contains(&b))
                    }
                    _ => true,
                };
                in_range && evidence
            })
            .collect()
    }

    /// `isDeterminationAmbiguous`: more than one format fits with the
    /// expected values checked (Picard logs a warning; bammetrics does not).
    pub fn is_ambiguous(&self) -> bool {
        self.candidates(true).len() > 1
    }

    /// `generateBestGuess`.
    pub fn best_guess(
        &self,
        context: Context,
        expected: Option<QualityFormat>,
    ) -> Result<QualityFormat> {
        let candidates = self.candidates(expected.is_none());
        if let Some(expected) = expected {
            if candidates.contains(&expected) {
                return Ok(expected);
            }
            return Err(Error::Metric(format!(
                "The quality values do not fall in the range appropriate for the expected quality of {}.",
                expected.name()
            )));
        }
        use QualityFormat::{Illumina, Solexa, Standard};
        match candidates.as_slice() {
            [only] => Ok(*only),
            [Solexa, Illumina] => Ok(Illumina),
            [Illumina, Standard] => Ok(match context {
                Context::Fastq => Illumina,
                Context::Sam => Standard,
            }),
            [Solexa, Standard] => Ok(Standard),
            [] => Err(Error::Metric(
                "The quality format cannot be determined: all formats were excluded.".to_owned(),
            )),
            _ => Err(Error::Metric(
                "The quality format cannot be determined: no formats were excluded.".to_owned(),
            )),
        }
    }
}

/// `QualityEncodingDetector.detect` over FASTQ readers: at most
/// `max_records` records, one from each reader in turn (a reader that ends
/// drops out), then [`Detector::best_guess`] in a FASTQ context.
pub fn detect(
    readers: &mut [Reader],
    max_records: usize,
    expected: Option<QualityFormat>,
) -> Result<QualityFormat> {
    let mut detector = Detector::default();
    let mut live = vec![true; readers.len()];
    let mut rec = FastqRecord::default();
    let mut count = 0;
    'records: while live.iter().any(|&l| l) {
        for (reader, live) in readers.iter_mut().zip(live.iter_mut()) {
            if !*live {
                continue;
            }
            if count == max_records {
                break 'records;
            }
            if !reader.next(&mut rec)? {
                *live = false;
                continue;
            }
            count += 1;
            detector.add(&rec.qualities);
        }
    }
    detector.best_guess(Context::Fastq, expected)
}

/// `SolexaQualityConverter`'s table at `b`: 0 below 64, else
/// `round(10 log10(1 + 10^((b - 64) / 10)))`.
pub fn solexa_to_phred(b: u8) -> u8 {
    if b < 64 {
        return 0;
    }
    let solexa = f64::from(b) - 64.0;
    let phred = 10.0 * (1.0 + 10f64.powf(solexa / 10.0)).log10();
    // Java's Math.round: the floor of the value plus one half.
    (phred + 0.5).floor() as u8
}

/// FastqToSam's `convertQuality` of one character: the Phred value, which
/// the caller holds to `MIN_Q` and `MAX_Q` as `b & 0xff`. Standard fails
/// outside 33 to 126 with `SAMUtils.fastqToPhred`'s message; Illumina wraps
/// as a Java byte (`#` gives 227); Solexa fails at a byte of 128 or more,
/// where Picard's table index is negative.
pub fn to_phred(format: QualityFormat, b: u8) -> std::result::Result<u8, String> {
    match format {
        QualityFormat::Standard if (33..=126).contains(&b) => Ok(b - 33),
        QualityFormat::Standard => Err(format!("Invalid fastq character: {}", char::from(b))),
        QualityFormat::Illumina => Ok(b.wrapping_sub(64)),
        QualityFormat::Solexa if b < 128 => Ok(solexa_to_phred(b)),
        QualityFormat::Solexa => Err(format!(
            "Solexa quality byte {b} is above 127, outside the table of SolexaQualityConverter"
        )),
    }
}
