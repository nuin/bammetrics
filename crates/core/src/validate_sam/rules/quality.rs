//! The quality steps of `validateSamRecordsAndQualityFormat`
//! (SamFileValidator lines 301 to 380).
//!
//! `qualityDetector.add(record)` is the first call on each record (line 307),
//! before `isValid`: it reads `getBaseQualityString`, whose
//! `SAMUtils.phredToFastq` throws `IllegalArgumentException` (`Cannot encode
//! phred score: <n>`) for a score above 93. That exception is no
//! `SAMFormatException`: `doWork` returns -1 with nothing written for the
//! record (ruling R22). The detector's guess at the end expects `Standard`,
//! whose range holds every score 0 to 93, so `INVALID_QUALITY_FORMAT` is
//! unreachable.
//!
//! `QUALITY_NOT_STORED` (line 344) counts every record before it tests the
//! qualities (`qualityNotStoredErrorCount++ < 100 && ...`), so only records 1
//! to 100 can warn. The test is `getBaseQualityString().equals("*")`: no
//! qualities, and also one base of phred 9 (ASCII `*`; Picard 3.5.0 warns on
//! it).

use crate::validate_sam::reader::Crash;
use crate::validate_sam::types::Type;

/// `MAX_QUALITY_NOT_STORED_ERRORS`.
pub const MAX_QUALITY_NOT_STORED: i32 = 100;

/// `SAMUtils.MAX_PHRED_SCORE`.
pub const MAX_PHRED_SCORE: u8 = 93;

/// The `QUALITY_NOT_STORED` message, its trailing space included.
pub const QUALITY_NOT_STORED_MESSAGE: &str = "QUAL field is set to * (unspecified quality \
     scores), this is allowed by the SAM specification but many tools expect reads to include \
     qualities ";

/// The quality state of one walk.
#[derive(Clone, Debug, Default)]
pub struct QualityChecks {
    /// `qualityNotStoredErrorCount`, a Java `int`.
    not_stored_seen: i32,
}

impl QualityChecks {
    pub fn new() -> Self {
        Self::default()
    }

    /// `QUALITY_NOT_STORED` for one record; `quals` is `None` for `*`.
    pub fn not_stored(&mut self, quals: Option<&[u8]>) -> Option<(Type, String)> {
        let counted = self.not_stored_seen < MAX_QUALITY_NOT_STORED;
        self.not_stored_seen = self.not_stored_seen.wrapping_add(1);
        // `phredToFastq` of one score 9 is the text `*`.
        let star = matches!(quals, None | Some([9]));
        (counted && star).then(|| {
            (
                Type::QUALITY_NOT_STORED,
                QUALITY_NOT_STORED_MESSAGE.to_owned(),
            )
        })
    }

    /// `qualityDetector.add`: the phred check of `phredToFastq`.
    pub fn detector(&mut self, quals: Option<&[u8]>) -> Result<(), Crash> {
        match quals.into_iter().flatten().find(|&&q| q > MAX_PHRED_SCORE) {
            None => Ok(()),
            Some(score) => Err(Crash {
                message: format!("Cannot encode phred score: {score}"),
                in_loop: false,
                swallowable: false,
            }),
        }
    }
}
