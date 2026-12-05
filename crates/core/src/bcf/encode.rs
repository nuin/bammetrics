//! Typed values written as htsjdk 5.0.0's `BCF2Encoder` writes them for
//! a BCF 2.1 file.
//!
//! - A type byte holds the count in its high nibble (15 and a typed count
//!   after it from 15 values on) and the type in its low one: INT8 1,
//!   INT16 2, INT32 3, FLOAT 5, CHAR 7.
//! - An integer takes the smallest of INT8 (-127 to 127), INT16 (-32767
//!   to 32767) and INT32 (from -2147483647): BCF 2.1 has no end-of-vector
//!   value, so -127 is an INT8 and only -128 needs an INT16.
//! - The missing values pad a vector: INT8 `0x80`, INT16 `0x8000`, INT32
//!   `0x80000000`, FLOAT `0x7F800001`, CHAR `0x00`.
//! - A float is `Float.floatToIntBits((float) d)`, so a NaN is `0x7FC00000`.
//! - Little-endian throughout.

/// `BCF2Type` of a written value.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum Type {
    Int8,
    Int16,
    Int32,
    Float,
    Char,
}

impl Type {
    fn id(self) -> u8 {
        match self {
            Self::Int8 => 1,
            Self::Int16 => 2,
            Self::Int32 => 3,
            Self::Float => 5,
            Self::Char => 7,
        }
    }

    /// `BCF2Utils.determineIntegerType(int)`: the first integer type whose
    /// range holds `value`; `i32::MIN`, INT32's missing value, fits none.
    pub(super) fn of_int(value: i32) -> Result<Self, String> {
        if (-127..=127).contains(&value) {
            Ok(Self::Int8)
        } else if (-32767..=32767).contains(&value) {
            Ok(Self::Int16)
        } else if value != i32::MIN {
            Ok(Self::Int32)
        } else {
            Err(format!(
                "Integer cannot be encoded in allowable range of even INT32: {value}"
            ))
        }
    }

    /// `determineIntegerType(List<Integer>)`: INT8 for none.
    pub(super) fn of_ints(values: impl IntoIterator<Item = i32>) -> Result<Self, String> {
        let mut widest = Self::Int8;
        for value in values {
            widest = widest.max(Self::of_int(value)?);
            if widest == Self::Int32 {
                break;
            }
        }
        Ok(widest)
    }

    /// `determineIntegerType(int[])`: the wider type of the largest and the
    /// smallest value, each counted from 0.
    pub(super) fn of_array(values: &[i32]) -> Result<Self, String> {
        let max = values.iter().copied().fold(0, i32::max);
        let min = values.iter().copied().fold(0, i32::min);
        Ok(Self::of_int(max)?.max(Self::of_int(min)?))
    }
}

/// `FLOAT`'s missing value.
pub(super) const FLOAT_MISSING: u32 = 0x7F80_0001;

/// One block being written (`BCF2Encoder`'s stream).
#[derive(Default)]
pub(super) struct Encoder {
    pub bytes: Vec<u8>,
}

impl Encoder {
    /// `encodeType`.
    pub fn typ(&mut self, size: usize, ty: Type) {
        if size <= 14 {
            self.bytes.push(((size as u8) << 4) | ty.id());
        } else {
            self.bytes.push(0xF0 | ty.id());
            // `encodeTypedInt(size)`: a count past `i32` is cut as Java's
            // `int` would hold it.
            let size = size as i32;
            let count_type = Type::of_int(size).unwrap_or(Type::Int32);
            self.typed_int(size, count_type);
        }
    }

    /// `encodeTypedInt(v, type)`.
    pub fn typed_int(&mut self, value: i32, ty: Type) {
        self.typ(1, ty);
        self.raw_int(value, ty);
    }

    /// `encodeRawInt`: the low bytes of `value` for `ty`.
    pub fn raw_int(&mut self, value: i32, ty: Type) {
        match ty {
            Type::Int8 | Type::Char => self.bytes.push(value as u8),
            Type::Int16 => self.bytes.extend_from_slice(&(value as i16).to_le_bytes()),
            Type::Int32 | Type::Float => self.bytes.extend_from_slice(&value.to_le_bytes()),
        }
    }

    /// `encodeRawMissingValue`.
    pub fn missing(&mut self, ty: Type) {
        match ty {
            Type::Int8 => self.bytes.push(0x80),
            Type::Int16 => self.bytes.extend_from_slice(&0x8000u16.to_le_bytes()),
            Type::Int32 => self.bytes.extend_from_slice(&0x8000_0000u32.to_le_bytes()),
            Type::Float => self.bytes.extend_from_slice(&FLOAT_MISSING.to_le_bytes()),
            Type::Char => self.bytes.push(0),
        }
    }

    /// `encodeRawFloat`: the bits of `(float) value`.
    pub fn float(&mut self, value: f64) {
        self.bytes
            .extend_from_slice(&(value as f32).to_bits().to_le_bytes());
    }

    /// `encodeRawFloat` of a float as read.
    pub fn float_bits(&mut self, bits: u32) {
        self.bytes.extend_from_slice(&bits.to_le_bytes());
    }

    /// `encodeTypedString(byte[])`.
    pub fn typed_string(&mut self, bytes: &[u8]) {
        self.typ(bytes.len(), Type::Char);
        self.bytes.extend_from_slice(bytes);
    }

    /// `encodeRawString(s, size)`: the first `size` bytes of the UTF-8 of
    /// `s`, padded with NUL.
    pub fn raw_string(&mut self, s: &str, size: usize) {
        let bytes = s.as_bytes();
        for i in 0..size {
            self.bytes.push(bytes.get(i).copied().unwrap_or(0));
        }
    }

    /// `getRecordBytes`: the block, the encoder emptied.
    pub fn take(&mut self) -> Vec<u8> {
        std::mem::take(&mut self.bytes)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn integers_take_the_smallest_type_without_an_end_of_vector() {
        assert_eq!(Type::of_int(-127), Ok(Type::Int8));
        assert_eq!(Type::of_int(-128), Ok(Type::Int16));
        assert_eq!(Type::of_int(127), Ok(Type::Int8));
        assert_eq!(Type::of_int(128), Ok(Type::Int16));
        assert_eq!(Type::of_int(-32767), Ok(Type::Int16));
        assert_eq!(Type::of_int(-32768), Ok(Type::Int32));
        assert_eq!(Type::of_int(-2_147_483_647), Ok(Type::Int32));
        assert!(Type::of_int(i32::MIN).is_err());
        assert_eq!(Type::of_ints([-121, -127, -128, 200]), Ok(Type::Int16));
        assert_eq!(Type::of_array(&[5, 300]), Ok(Type::Int16));
    }

    #[test]
    fn counts_past_14_follow_the_type_byte() {
        let mut e = Encoder::default();
        e.typ(15, Type::Int8);
        assert_eq!(e.bytes, [0xF1, 0x11, 0x0F]);
        let mut e = Encoder::default();
        e.typ(200, Type::Char);
        assert_eq!(e.bytes, [0xF7, 0x12, 200, 0]);
    }

    #[test]
    fn strings_are_cut_or_padded_to_their_size() {
        let mut e = Encoder::default();
        e.raw_string("xy", 4);
        e.raw_string("\u{e9}", 1);
        assert_eq!(e.bytes, [b'x', b'y', 0, 0, 0xC3]);
    }
}
