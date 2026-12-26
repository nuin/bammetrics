//! Small text inputs read as Java reads them: the genotyping-array texts of
//! wave W11 (`arrays`), and the PED, MAP and zCall thresholds files of wave
//! W18 (`pedigree`).
//!
//! - [`read_text`] reads a file whole under a cap the caller gives, gunzipped
//!   when asked, and decodes it as `FileReader` does ([`java_utf8`]).
//! - [`read_lines`] splits text as `BufferedReader.readLine` does, under a
//!   line length and a line count the caller gives.
//! - [`split_java_spaces`], [`split_java_space`] and [`split_java_tab`] are
//!   `String.split` with `\\s+`, `\\s` and `\t`.
//!
//! Each cap is an error that names it.

use std::fs::File;
use std::io::{BufReader, Read};
use std::path::Path;

use crate::error::{Error, Result};

/// The regular file at `path` opened for reading without blocking: a
/// FIFO, a device or a directory is refused before a byte is read, so a
/// pipe given as a settings file never stops a command.
pub fn open_regular(path: &Path) -> std::io::Result<File> {
    use std::os::unix::fs::OpenOptionsExt as _;
    let file = std::fs::OpenOptions::new()
        .read(true)
        .custom_flags(libc::O_NONBLOCK)
        .open(path)?;
    if !file.metadata()?.is_file() {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            "not a regular file",
        ));
    }
    Ok(file)
}

/// The text of the regular file at `path` ([`open_regular`]), at most
/// `cap` bytes: a longer file is a `FileTooLarge` error after `cap + 1`
/// bytes are read, text that is not UTF-8 an `InvalidData` error.
pub fn read_regular_capped(path: &Path, cap: u64) -> std::io::Result<String> {
    use std::io::{Error, ErrorKind};
    let mut bytes = Vec::new();
    open_regular(path)?
        .take(cap.saturating_add(1))
        .read_to_end(&mut bytes)?;
    if bytes.len() as u64 > cap {
        let size = if cap >= 1 << 20 && cap.is_multiple_of(1 << 20) {
            format!("{} MiB", cap >> 20)
        } else {
            format!("{cap} bytes")
        };
        return Err(Error::new(
            ErrorKind::FileTooLarge,
            format!("larger than {size}"),
        ));
    }
    String::from_utf8(bytes).map_err(|e| Error::new(ErrorKind::InvalidData, e.utf8_error()))
}

/// An error about the content of `path`.
pub(crate) fn content_error(path: &Path, message: String) -> Error {
    Error::Intervals {
        path: path.to_path_buf(),
        message,
    }
}

/// The bytes of `path`, at most `cap`, inflated first when `gunzip` is
/// set (gzip members in turn, as `GZIPInputStream` reads them).
pub(crate) fn read_bytes(path: &Path, cap: u64, gunzip: bool) -> Result<Vec<u8>> {
    let input = |source| Error::Input {
        path: path.to_path_buf(),
        source,
    };
    let file = File::open(path).map_err(input)?;
    let mut bytes = Vec::new();
    if gunzip {
        crate::gzip::GzipReader::new(BufReader::new(file))
            .take(cap + 1)
            .read_to_end(&mut bytes)
    } else {
        file.take(cap + 1).read_to_end(&mut bytes)
    }
    .map_err(input)?;
    if bytes.len() as u64 > cap {
        return Err(content_error(
            path,
            format!("over {cap} bytes, the most a text input may hold"),
        ));
    }
    Ok(bytes)
}

/// The whole of `path` as text, at most `cap` bytes, decoded as
/// `FileReader` decodes it.
pub(crate) fn read_text(path: &Path, cap: u64) -> Result<String> {
    Ok(java_utf8(&read_bytes(path, cap, false)?))
}

/// `bytes` decoded as Java's UTF-8 decoder decodes them: each malformed
/// sequence becomes one U+FFFD, as in `String::from_utf8_lossy`, except an
/// encoded surrogate (`ED A0..BF 80..BF`), which Java reads as one
/// malformed sequence of three bytes and Rust as three.
pub(crate) fn java_utf8(bytes: &[u8]) -> String {
    let mut out = String::with_capacity(bytes.len());
    let mut rest = bytes;
    loop {
        match std::str::from_utf8(rest) {
            Ok(text) => {
                out.push_str(text);
                return out;
            }
            Err(error) => {
                let (valid, bad) = rest.split_at(error.valid_up_to());
                out.push_str(std::str::from_utf8(valid).unwrap_or_default());
                out.push('\u{FFFD}');
                let skip = match bad {
                    [0xED, 0xA0..=0xBF, 0x80..=0xBF, ..] => 3,
                    _ => error.error_len().unwrap_or(bad.len()),
                };
                rest = &bad[skip..];
            }
        }
    }
}

/// The lines of `text` as `BufferedReader.readLine` returns them: ended by
/// `\n`, `\r` or `\r\n`, no empty line after a final line end. A line over
/// `max_line_bytes` or a line past `max_lines` is an error.
pub(crate) fn read_lines<'a>(
    path: &Path,
    text: &'a str,
    max_line_bytes: usize,
    max_lines: usize,
) -> Result<Vec<&'a str>> {
    let mut lines = Vec::new();
    let mut rest = text;
    while !rest.is_empty() {
        let (line, skip) = match rest.find(['\n', '\r']) {
            Some(end) => (
                &rest[..end],
                end + 1 + usize::from(rest[end..].starts_with("\r\n")),
            ),
            None => (rest, rest.len()),
        };
        if line.len() > max_line_bytes {
            return Err(content_error(
                path,
                format!("line {} is over {max_line_bytes} bytes", lines.len() + 1),
            ));
        }
        if lines.len() == max_lines {
            return Err(content_error(
                path,
                format!("over {max_lines} lines, the most a text input may hold"),
            ));
        }
        lines.push(line);
        rest = &rest[skip..];
    }
    Ok(lines)
}

/// Java's `\s`: space, tab, line feed, vertical tab, form feed, carriage
/// return.
pub(crate) fn is_java_space(c: char) -> bool {
    matches!(c, ' ' | '\t' | '\n' | '\u{0B}' | '\u{0C}' | '\r')
}

/// `line.split("\\s+")`: the text between runs of [`is_java_space`], an
/// empty first field when the line starts with a space, no empty field at
/// the end, and the whole line when it holds no space.
pub(crate) fn split_java_spaces(line: &str) -> Vec<&str> {
    if !line.contains(is_java_space) {
        return vec![line];
    }
    let mut fields = Vec::new();
    if line.starts_with(is_java_space) {
        fields.push("");
    }
    fields.extend(line.split(is_java_space).filter(|f| !f.is_empty()));
    // Only the leading empty field can be left at the end: a line of
    // spaces splits into no field.
    if fields.len() == 1 && fields[0].is_empty() {
        fields.clear();
    }
    fields
}

/// `String.split` on a one-character delimiter: every field, empty ones
/// inside kept, trailing empty fields dropped, the whole text when the
/// delimiter is absent (so `""` is one empty field).
fn split_java_on(line: &str, delimiter: impl Fn(char) -> bool + Copy) -> Vec<&str> {
    if !line.contains(delimiter) {
        return vec![line];
    }
    let mut fields: Vec<&str> = line.split(delimiter).collect();
    while fields.last().is_some_and(|f| f.is_empty()) {
        fields.pop();
    }
    fields
}

/// A text file streamed line by line as `BufferedReader.readLine` reads
/// it (W19: the UCSC chain file and the GFF3 file, which can run to
/// gigabytes): lines ended by `\n`, `\r` or `\r\n`, an unterminated last
/// line returned and counted, each line decoded by [`java_utf8`], a line
/// over the cap an error.
pub(crate) struct LineReader<R> {
    inner: R,
    bytes: Vec<u8>,
    max_line_bytes: usize,
    lines: u64,
}

impl<R: std::io::BufRead> LineReader<R> {
    pub(crate) fn new(inner: R, max_line_bytes: usize) -> Self {
        Self {
            inner,
            bytes: Vec::new(),
            max_line_bytes,
            lines: 0,
        }
    }

    /// `LineNumberReader.getLineNumber`: the lines returned so far.
    pub(crate) fn line_number(&self) -> u64 {
        self.lines
    }

    /// The next line, `None` at the end of the input.
    pub(crate) fn next_line(&mut self) -> std::io::Result<Option<String>> {
        self.bytes.clear();
        let mut ended = false;
        loop {
            let buffer = self.inner.fill_buf()?;
            if buffer.is_empty() {
                break;
            }
            let (take, end) = match buffer.iter().position(|&b| b == b'\n' || b == b'\r') {
                Some(at) => (at, Some(buffer[at])),
                None => (buffer.len(), None),
            };
            if self.bytes.len() + take > self.max_line_bytes {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::InvalidData,
                    format!(
                        "line {} is over {} bytes",
                        self.lines + 1,
                        self.max_line_bytes
                    ),
                ));
            }
            self.bytes.extend_from_slice(&buffer[..take]);
            match end {
                None => self.inner.consume(take),
                Some(b) => {
                    self.inner.consume(take + 1);
                    if b == b'\r' && self.inner.fill_buf()?.first() == Some(&b'\n') {
                        self.inner.consume(1);
                    }
                    ended = true;
                    break;
                }
            }
        }
        if !ended && self.bytes.is_empty() {
            return Ok(None);
        }
        self.lines += 1;
        Ok(Some(java_utf8(&self.bytes)))
    }
}

/// `line.split("\\s")`: one field per [`is_java_space`] character.
pub(crate) fn split_java_space(line: &str) -> Vec<&str> {
    split_java_on(line, is_java_space)
}

/// `line.split("\t")`.
pub(crate) fn split_java_tab(line: &str) -> Vec<&str> {
    split_java_on(line, |c| c == '\t')
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_settings_file_is_regular_and_capped() {
        let dir = std::env::temp_dir().join(format!("bammetrics-regular-{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("dir");
        let file = dir.join("a.toml");
        std::fs::write(&file, "12345").expect("file");
        assert_eq!(read_regular_capped(&file, 5).expect("fits"), "12345");
        let error = read_regular_capped(&file, 4).expect_err("too long");
        assert_eq!(error.to_string(), "larger than 4 bytes");
        std::fs::write(&file, vec![b'#'; (1 << 20) + 1]).expect("big");
        let error = read_regular_capped(&file, 1 << 20).expect_err("too long");
        assert_eq!(error.to_string(), "larger than 1 MiB");
        let pipe = dir.join("pipe");
        let name = std::ffi::CString::new(pipe.to_str().expect("utf-8")).expect("c string");
        // SAFETY: `name` is a NUL-terminated path.
        assert_eq!(unsafe { libc::mkfifo(name.as_ptr(), 0o600) }, 0);
        let error = read_regular_capped(&pipe, 5).expect_err("a FIFO");
        assert_eq!(error.to_string(), "not a regular file");
        let error = read_regular_capped(&dir, 5).expect_err("a directory");
        assert_eq!(error.to_string(), "not a regular file");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn lines_end_as_read_line_ends_them() {
        let path = Path::new("x");
        let lines = |text| read_lines(path, text, 8, 4);
        assert_eq!(lines("a\r\nb\rc\n").unwrap(), ["a", "b", "c"]);
        assert_eq!(lines("a\n\nb").unwrap(), ["a", "", "b"]);
        assert!(lines("").unwrap().is_empty());
        let error = lines("123456789").unwrap_err().to_string();
        assert!(error.ends_with("line 1 is over 8 bytes"), "{error}");
        let error = lines("a\nb\nc\nd\ne").unwrap_err().to_string();
        assert!(
            error.ends_with("over 4 lines, the most a text input may hold"),
            "{error}"
        );
    }

    #[test]
    fn malformed_bytes_decode_as_java_decodes_them() {
        assert_eq!(java_utf8(b"S\xED\xA0\x80"), "S\u{FFFD}");
        assert_eq!(java_utf8(b"S\xED\xBF\xBFx"), "S\u{FFFD}x");
        assert_eq!(java_utf8(b"\xC0\x80"), "\u{FFFD}\u{FFFD}");
        assert_eq!(java_utf8(b"a\xE2\x82"), "a\u{FFFD}");
        assert_eq!(java_utf8(b"\xFFb\xED\x9F\xBF"), "\u{FFFD}b\u{D7FF}");
        assert_eq!(java_utf8("\u{1F600}".as_bytes()), "\u{1F600}");
        assert_eq!(java_utf8(b"\xF0\x9F\x98"), "\u{FFFD}");
    }

    #[test]
    fn spaces_split_as_java_splits() {
        assert_eq!(split_java_spaces("a\tb  c "), ["a", "b", "c"]);
        assert_eq!(split_java_spaces(" a b"), ["", "a", "b"]);
        assert_eq!(split_java_spaces(""), [""]);
        assert!(split_java_spaces("   ").is_empty());
        assert_eq!(split_java_spaces("abc"), ["abc"]);
        assert_eq!(split_java_spaces("a\u{0B}b\u{A0}c"), ["a", "b\u{A0}c"]);
    }

    #[test]
    fn one_space_and_tab_split_as_java_splits() {
        assert_eq!(split_java_space("a  b\t"), ["a", "", "b"]);
        assert_eq!(split_java_space(" a"), ["", "a"]);
        assert_eq!(split_java_space(""), [""]);
        assert!(split_java_space(" \t").is_empty());
        assert_eq!(split_java_space("a\u{A0}b"), ["a\u{A0}b"]);
        assert_eq!(split_java_tab("a\t\tb\t\t"), ["a", "", "b"]);
        assert_eq!(split_java_tab("a b"), ["a b"]);
        assert_eq!(split_java_tab(""), [""]);
        assert!(split_java_tab("\t").is_empty());
    }

    #[test]
    fn streamed_lines_end_and_count_as_line_number_reader() {
        // A one-byte buffer splits `\r\n` across two reads.
        let text: &[u8] = b"a\r\nb\rc\n\nd\xff";
        let mut lines = LineReader::new(std::io::BufReader::with_capacity(1, text), 8);
        let mut seen = Vec::new();
        while let Some(line) = lines.next_line().unwrap() {
            seen.push(line);
        }
        assert_eq!(seen, ["a", "b", "c", "", "d\u{FFFD}"]);
        // Picard 3.5.0 counts an unterminated last line (probe: a chain
        // cut after `100 0 0` fails `at line 2`).
        assert_eq!(lines.line_number(), 5);
        let mut long = LineReader::new(&b"abc\n123456789"[..], 8);
        assert_eq!(long.next_line().unwrap().as_deref(), Some("abc"));
        let error = long.next_line().unwrap_err().to_string();
        assert_eq!(error, "line 2 is over 8 bytes");
    }

    #[test]
    fn text_over_its_cap_is_refused() {
        let dir =
            std::env::temp_dir().join(format!("bammetrics-text-input-{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("scratch directory");
        let path = dir.join("t.txt");
        std::fs::write(&path, "abcde").expect("write");
        assert_eq!(read_text(&path, 5).expect("five"), "abcde");
        let error = read_text(&path, 4).unwrap_err().to_string();
        assert!(
            error.ends_with("over 4 bytes, the most a text input may hold"),
            "{error}"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }
}
