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

pub mod baf_regress;
pub mod header_date;
pub mod variant_calling;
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
    use super::*;

    #[test]
    fn lines_end_as_read_line_ends_them() {
        let path = Path::new("x");
        assert_eq!(read_lines(path, "a\r\nb\rc\n").unwrap(), ["a", "b", "c"]);
        let long = "x".repeat(MAX_LINE_BYTES + 1);
        assert!(read_lines(path, &long).is_err());
    }
}
