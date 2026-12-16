//! Illumina ADPC binary file writer (`.adpc.bin`), matching Picard 3.5.0's
//! `picard.arrays.illumina.IlluminaAdpcFileWriter` and `IlluminaGenotype`.
//!
//! File layout:
//! - 16-byte header: `"1234567890123456"`
//! - N_samples × N_loci 18-byte records (sample-outer, locus-inner):
//!   - `u16` LE: raw A (X) intensity
//!   - `u16` LE: raw B (Y) intensity
//!   - `f32` LE: normalized A (X) intensity (`NaN` = `0x7fc00000` when absent)
//!   - `f32` LE: normalized B (Y) intensity (`NaN` = `0x7fc00000` when absent)
//!   - `f32` LE: GC score
//!   - `u16` LE: genotype (`0` = AA, `1` = AB, `2` = BB, `3` = NN)

use std::io::{self, Write};

use crate::arrays::infinium::{write_f32_le, write_unsigned_short};
use crate::error::Result;

pub const ADPC_HEADER: &[u8; 16] = b"1234567890123456";
/// Canonical Java `Float.floatToIntBits(Float.NaN)` = `0x7fc00000`.
const JAVA_NAN: f32 = f32::from_bits(0x7fc0_0000);

/// Illumina genotype encoding in `.adpc.bin` (`IlluminaGenotype`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u16)]
pub enum IlluminaGenotype {
    Aa = 0,
    Ab = 1,
    Bb = 2,
    Nn = 3,
}

/// One 18-byte ADPC record (`IlluminaAdpcFileWriter.Record`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AdpcRecord {
    pub a_intensity: i32,
    pub b_intensity: i32,
    pub a_normalized_intensity: f32,
    pub b_normalized_intensity: f32,
    pub gc_score: f32,
    pub genotype: IlluminaGenotype,
}

impl AdpcRecord {
    pub fn new(
        a_intensity: i32,
        b_intensity: i32,
        a_normalized_intensity: Option<f32>,
        b_normalized_intensity: Option<f32>,
        gc_score: f32,
        genotype: IlluminaGenotype,
    ) -> Self {
        Self {
            a_intensity,
            b_intensity,
            a_normalized_intensity: canonical_f32(a_normalized_intensity),
            b_normalized_intensity: canonical_f32(b_normalized_intensity),
            gc_score: if gc_score.is_nan() {
                JAVA_NAN
            } else {
                gc_score
            },
            genotype,
        }
    }

    pub fn write(&self, out: &mut impl Write) -> Result<()> {
        write_unsigned_short(out, self.a_intensity)?;
        write_unsigned_short(out, self.b_intensity)?;
        write_f32_le(out, self.a_normalized_intensity).map_err(stream_err)?;
        write_f32_le(out, self.b_normalized_intensity).map_err(stream_err)?;
        write_f32_le(out, self.gc_score).map_err(stream_err)?;
        write_unsigned_short(out, i32::from(self.genotype as u16))?;
        Ok(())
    }
}

fn canonical_f32(v: Option<f32>) -> f32 {
    match v {
        Some(f) if !f.is_nan() => f,
        _ => JAVA_NAN,
    }
}

fn stream_err(source: io::Error) -> crate::error::Error {
    crate::error::Error::Output {
        path: std::path::PathBuf::from("<adpc>"),
        source,
    }
}

/// Streaming writer for an `.adpc.bin` file.
pub struct IlluminaAdpcWriter<W: Write> {
    out: W,
}

impl<W: Write> IlluminaAdpcWriter<W> {
    pub fn new(mut out: W) -> io::Result<Self> {
        out.write_all(ADPC_HEADER)?;
        Ok(Self { out })
    }

    pub fn write_record(&mut self, record: &AdpcRecord) -> Result<()> {
        record.write(&mut self.out)
    }

    pub fn flush(&mut self) -> io::Result<()> {
        self.out.flush()
    }
}
