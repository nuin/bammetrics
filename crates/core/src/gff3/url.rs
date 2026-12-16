//! `java.net.URLDecoder.decode(s, UTF_8)` and
//! `URLEncoder.encode(s, UTF_8).replace("+", " ")` of the JDK that runs
//! Picard 3.5.0, as htsjdk's GFF3 codec and writer call them.

use crate::text_input::java_utf8;

/// `URLDecoder.decode`: `+` is a space; each run of `%XX` escapes is
/// decoded as UTF-8, a malformed sequence as one U+FFFD; other characters
/// pass. The error is the `IllegalArgumentException` message: a `%` with
/// fewer than two characters after it, or a character after a `%` that is
/// not a hexadecimal digit (the first one, with its UTF-16 code).
pub fn url_decode(text: &str) -> Result<String, String> {
    if !text.contains(['+', '%']) {
        return Ok(text.to_owned());
    }
    let units: Vec<u16> = text.encode_utf16().collect();
    let n = units.len();
    let mut out: Vec<u16> = Vec::with_capacity(n);
    let mut bytes = Vec::new();
    let mut i = 0;
    while i < n {
        match units[i] {
            0x2B => {
                out.push(u16::from(b' '));
                i += 1;
            }
            0x25 => {
                bytes.clear();
                let mut c = units[i];
                while i + 2 < n && c == 0x25 {
                    let high = hex_digit(units[i + 1])?;
                    let low = hex_digit(units[i + 2])?;
                    bytes.push((high << 4 | low) as u8);
                    i += 3;
                    if i < n {
                        c = units[i];
                    }
                }
                if i < n && c == 0x25 {
                    return Err("URLDecoder: Incomplete trailing escape (%) pattern".to_owned());
                }
                out.extend(java_utf8(&bytes).encode_utf16());
            }
            unit => {
                out.push(unit);
                i += 1;
            }
        }
    }
    Ok(String::from_utf16_lossy(&out))
}

/// `HexFormat.fromHexDigit`.
fn hex_digit(unit: u16) -> Result<u32, String> {
    char::from_u32(u32::from(unit))
        .and_then(|c| c.to_digit(16))
        .ok_or_else(|| {
            let shown = char::from_u32(u32::from(unit)).unwrap_or('?');
            format!(
                "URLDecoder: Illegal hex characters in escape (%) pattern - not a hexadecimal digit: \"{shown}\" = {unit}"
            )
        })
}

/// `URLEncoder.encode(s, UTF_8).replace("+", " ")`: `A-Z a-z 0-9 . - * _`
/// and the space stay; every other character is `%XX` of its UTF-8
/// bytes, upper-case hexadecimal.
pub fn url_encode(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    for &b in text.as_bytes() {
        if b.is_ascii_alphanumeric() || matches!(b, b'.' | b'-' | b'*' | b'_' | b' ') {
            out.push(char::from(b));
        } else {
            out.push_str(&format!("%{b:02X}"));
        }
    }
    out
}
