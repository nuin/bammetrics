//! The genotyping-array tools of Picard 3.5.0 (`picard.arrays`), wave W11:
//!
//! - [`baf_regress`] is `CreateBafRegressMetricsFile`, the text bafRegress
//!   prints as `BafRegressMetrics` rows.
//! - [`verify_id_intensity`] is `CreateVerifyIDIntensityContaminationMetricsFile`,
//!   the text VerifyIDIntensity prints as
//!   `VerifyIDIntensityContaminationMetrics` rows.
//! - [`variant_calling`] is `CollectArraysVariantCallingMetrics`, the detail,
//!   summary and control-code files of an arrays VCF as `GtcToVcf` writes it.
//!
//! The two text tools read their input as `BufferedReader.readLine` does,
//! through [`read_lines`]: the file decoded as UTF-8 (a malformed sequence
//! becomes U+FFFD, as Java's decoder replaces it), lines ended by `\n`, `\r` or
//! `\r\n`. The file is read whole under three caps: [`MAX_TEXT_BYTES`]
//! bytes, [`MAX_LINE_BYTES`] bytes per line and [`MAX_LINES`] lines. Each
//! cap is an error that names it; bafRegress and VerifyIDIntensity print
//! one short line per sample.

use std::path::Path;

use crate::error::Result;
pub(crate) use crate::text_input::{content_error, is_java_space, split_java_spaces};

pub mod adpc;
pub mod baf_regress;
pub mod bpm;
pub mod bpm_to_normalization_manifest_csv;
pub mod compare_gtc_files;
pub mod create_extended_illumina_manifest;
pub mod egt;
pub mod gtc;
pub mod gtc_to_vcf;
pub mod header_date;
pub mod infinium;
pub mod manifest;
pub mod variant_calling;
pub mod vcf_to_adpc;
pub mod verify_id_intensity;

/// The largest text input read, in bytes.
pub const MAX_TEXT_BYTES: u64 = 64 << 20;
/// The longest line of a text input, in bytes.
pub const MAX_LINE_BYTES: usize = 1 << 20;
/// The most lines of a text input.
pub const MAX_LINES: usize = 100_000;

/// The whole of `path` as text, at most [`MAX_TEXT_BYTES`] bytes, decoded
/// as `FileReader` decodes it.
pub(crate) fn read_text(path: &Path) -> Result<String> {
    crate::text_input::read_text(path, MAX_TEXT_BYTES)
}

/// The lines of `text` as `BufferedReader.readLine` returns them, at most
/// [`MAX_LINE_BYTES`] bytes each and [`MAX_LINES`] lines.
pub(crate) fn read_lines<'a>(path: &Path, text: &'a str) -> Result<Vec<&'a str>> {
    crate::text_input::read_lines(path, text, MAX_LINE_BYTES, MAX_LINES)
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;

    use super::*;
    use crate::arrays::bpm::IlluminaBpmFile;
    use crate::arrays::egt::InfiniumEgtFile;
    use crate::arrays::gtc::InfiniumGtcFile;
    use crate::arrays::infinium::{InfiniumReader, encode_string};
    use crate::arrays::manifest::{illumina_left_shift, parse_csv_line};

    #[test]
    fn lines_end_as_read_line_ends_them() {
        let path = Path::new("x");
        assert_eq!(read_lines(path, "a\r\nb\rc\n").unwrap(), ["a", "b", "c"]);
        let long = "x".repeat(MAX_LINE_BYTES + 1);
        assert!(read_lines(path, &long).is_err());
    }

    #[test]
    fn hostile_binary_counts_are_rejected_before_allocation() {
        // BPM with huge numLoci = 1_000_000_000 in an 18-byte file.
        let mut bpm_bad = Vec::new();
        bpm_bad.extend_from_slice(b"BPM");
        bpm_bad.push(1);
        bpm_bad.extend_from_slice(&(4i32 | 0x1000).to_le_bytes());
        encode_string(&mut bpm_bad, "m");
        encode_string(&mut bpm_bad, "");
        bpm_bad.extend_from_slice(&1_000_000_000i32.to_le_bytes());
        let mut r = InfiniumReader::from_bytes(PathBuf::from("bad.bpm"), bpm_bad);
        assert!(IlluminaBpmFile::parse(&mut r).is_err());

        // EGT with huge numCodes.
        let mut egt_bad = Vec::new();
        egt_bad.extend_from_slice(&3i32.to_le_bytes());
        for _ in 0..5 {
            encode_string(&mut egt_bad, "");
        }
        egt_bad.push(1);
        encode_string(&mut egt_bad, "m");
        egt_bad.extend_from_slice(&9i32.to_le_bytes());
        encode_string(&mut egt_bad, "m");
        egt_bad.extend_from_slice(&500_000_000i32.to_le_bytes());
        let mut r = InfiniumReader::from_bytes(PathBuf::from("bad.egt"), egt_bad);
        assert!(InfiniumEgtFile::parse(&mut r).is_err());

        // GTC with excessive TOC count.
        let mut gtc_bad = Vec::new();
        gtc_bad.extend_from_slice(b"gtc");
        gtc_bad.push(5);
        gtc_bad.extend_from_slice(&100_000i32.to_le_bytes());
        let mut r = InfiniumReader::from_bytes(PathBuf::from("bad.gtc"), gtc_bad);
        assert!(InfiniumGtcFile::parse(&mut r, &[], &[]).is_err());

        // 7-bit string length overflow.
        let mut r = InfiniumReader::from_bytes(
            PathBuf::from("overflow.bin"),
            vec![0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF],
        );
        assert!(r.read_string().is_err());
    }

    #[test]
    fn manifest_helpers_handle_quotes_and_homopolymer_left_shift() {
        assert_eq!(
            parse_csv_line(r#"a,"b,c",,d,"e""f","#),
            vec!["a", "b,c", "", "d", "e\"f", ""]
        );
        // Full indel repeat shift + partial homopolymer shift.
        assert_eq!(
            illumina_left_shift("ACGTAAAA", "AA", "TT"),
            ("ACGT".to_owned(), "AAAATT".to_owned())
        );
        assert_eq!(
            illumina_left_shift("CCGGAGA", "GA", "TT"),
            ("CCG".to_owned(), "GAGATT".to_owned())
        );
    }
}
