//! The string steps of Picard 3.5.0 `SamToFastq.writeRecord` on the bases
//! and qualities of one read: `clip`, `SequenceUtil.reverseComplement`,
//! the trims as `String.substring`, and htsjdk's
//! `TrimmingUtil.findQualityTrimPoint`. Every text is ASCII here (bases,
//! phred+33 qualities, `*`), so a byte is a Java character.

use std::fmt;

/// A `String.substring` Java refuses: `StringIndexOutOfBoundsException`
/// with JDK 27's text, `Range [begin, end) out of bounds for length n`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Range {
    pub begin: i64,
    pub end: i64,
    pub length: usize,
}

impl fmt::Display for Range {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "Range [{}, {}) out of bounds for length {}",
            self.begin, self.end, self.length
        )
    }
}

/// `text.substring(begin, end)`.
pub fn substring(text: &[u8], begin: i64, end: i64) -> Result<&[u8], Range> {
    let length = text.len();
    let fits = 0 <= begin && begin <= end && usize::try_from(end).is_ok_and(|e| e <= length);
    if !fits {
        return Err(Range { begin, end, length });
    }
    let (begin, end) = (begin as usize, end as usize);
    Ok(&text[begin..end])
}

/// `text.substring(begin)`.
pub fn substring_from(text: &[u8], begin: i64) -> Result<&[u8], Range> {
    substring(text, begin, text.len() as i64)
}

/// `SamToFastq.clip`: `point` is the 1-based first clipped base in stored
/// (reference) orientation. On the forward strand the bases before it stay
/// and `replacement`, when given, fills the rest; on the reverse strand the
/// last `len - point + 1` bases are the clipped ones, kept from the end.
pub fn clip(
    src: &[u8],
    point: i64,
    replacement: Option<u8>,
    forward: bool,
) -> Result<Vec<u8>, Range> {
    let len = src.len() as i64;
    let kept = if forward {
        substring(src, 0, point - 1)?
    } else {
        substring_from(src, len - point + 1)?
    };
    let Some(fill) = replacement else {
        return Ok(kept.to_vec());
    };
    // Both loops of Picard run `len - point + 1` times.
    let copies = usize::try_from(len - point + 1).unwrap_or(0);
    let mut out = Vec::with_capacity(kept.len() + copies);
    if forward {
        out.extend_from_slice(kept);
        out.resize(kept.len() + copies, fill);
    } else {
        out.resize(copies, fill);
        out.extend_from_slice(kept);
    }
    Ok(out)
}

/// `SequenceUtil.reverseComplement` of a string: `A`, `C`, `G`, `T` and
/// their lower case complemented, every other byte kept, the order
/// reversed.
pub fn reverse_complement(bases: &[u8]) -> Vec<u8> {
    bases
        .iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            b'a' => b't',
            b't' => b'a',
            b'c' => b'g',
            b'g' => b'c',
            other => other,
        })
        .collect()
}

/// htsjdk `TrimmingUtil.findQualityTrimPoint`: walking from the last base,
/// add `trim_quality - quality` and stop when the sum falls below 0; the
/// index where it peaked is the trim point (the length when it never
/// rose). 0 for a quality under 1 or no qualities. Java `int` arithmetic.
pub fn quality_trim_point(quals: &[u8], trim_quality: i32) -> usize {
    let length = quals.len();
    if trim_quality < 1 || length == 0 {
        return 0;
    }
    let (mut score, mut max_score, mut trim_point) = (0i32, 0i32, length);
    for i in (0..length).rev() {
        score = score.wrapping_add(trim_quality.wrapping_sub(i32::from(quals[i])));
        if score < 0 {
            break;
        }
        if score > max_score {
            max_score = score;
            trim_point = i;
        }
    }
    trim_point
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clip_keeps_one_base_less_than_the_point() {
        let src = b"AACCGGTTNR";
        assert_eq!(clip(src, 6, None, true).unwrap(), b"AACCG");
        assert_eq!(clip(src, 6, Some(b'N'), true).unwrap(), b"AACCGNNNNN");
        assert_eq!(clip(src, 6, None, false).unwrap(), b"GTTNR");
        assert_eq!(clip(src, 6, Some(b'N'), false).unwrap(), b"NNNNNGTTNR");
        assert_eq!(clip(src, 11, Some(b'N'), true).unwrap(), src);
        assert_eq!(clip(src, 11, Some(b'N'), false).unwrap(), src);
        assert_eq!(clip(src, 1, None, true).unwrap(), b"");
    }

    /// The JDK 27 texts the spec probed.
    #[test]
    fn clip_out_of_range_gives_javas_ranges() {
        let src = b"ACGTACGTAC";
        let text = |point, forward| clip(src, point, None, forward).unwrap_err().to_string();
        assert_eq!(text(0, true), "Range [0, -1) out of bounds for length 10");
        assert_eq!(text(12, true), "Range [0, 11) out of bounds for length 10");
        assert_eq!(
            text(12, false),
            "Range [-1, 10) out of bounds for length 10"
        );
        assert_eq!(
            substring_from(b"*", 2).unwrap_err().to_string(),
            "Range [2, 1) out of bounds for length 1"
        );
    }

    #[test]
    fn reverse_complement_keeps_other_bytes() {
        assert_eq!(reverse_complement(b"TTGCAANCGA"), b"TCGNTTGCAA");
        assert_eq!(reverse_complement(b"acgtR*"), b"*Racgt");
    }

    #[test]
    fn quality_trim_point_as_htsjdk() {
        assert_eq!(quality_trim_point(&[30, 30, 2, 2], 0), 0);
        assert_eq!(quality_trim_point(&[], 20), 0);
        assert_eq!(quality_trim_point(&[30, 30, 2, 2], 20), 2);
        assert_eq!(quality_trim_point(&[30, 30, 30, 30], 20), 4);
        assert_eq!(quality_trim_point(&[2, 2, 2, 2], 20), 0);
    }
}
