//! Typed values of a BCF 2.1 block as htsjdk 5.0.0's `BCF2Decoder` reads
//! them.
//!
//! - A type byte holds the count in its high nibble and the type in its
//!   low one; a count of 15 is followed by a typed integer holding the
//!   count (`decodeNumberOfElements`, missing reads -1).
//! - Each type has one missing value: INT8 `0x80`, INT16 `0x8000`, INT32
//!   `0x80000000`, FLOAT `0x7F800001`. There is no end-of-vector value, so
//!   INT8 `0x81` is -127 (htslib reads it as the end of a vector).
//! - A count of 0 is `null`; a CHAR value is the bytes up to the first NUL
//!   decoded as UTF-8, `null` when empty, split on `,` into a list when it
//!   starts with one; one value is that value; more are a list with every
//!   missing element dropped, `null` when none is left.
//! - A byte read past the end of the block is `-1` (`0xFF`), as
//!   `ByteArrayInputStream` hands back; a string read past it ends there.
//!   A block may read at most [`SLACK`] bytes past its end in all, so a
//!   forged block of a few bytes under a header of many samples fails
//!   before it decodes a value per sample (htsjdk decodes them all).

/// The bytes one block may read past its end, summed over every value.
pub(super) const SLACK: usize = 64;

/// `BCF2Type`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Type {
    Missing,
    Int8,
    Int16,
    Int32,
    Float,
    Char,
}

/// `INT32`'s missing value.
pub(super) const INT32_MISSING: i32 = i32::MIN;
/// `FLOAT`'s missing value, as the bits `INT32.read` returns.
pub(super) const FLOAT_MISSING: i32 = 0x7F80_0001;

impl Type {
    /// `BCF2Utils.decodeType`: `ID_TO_ENUM[descriptor & 0x0F]`.
    pub(super) fn of(descriptor: u8) -> Result<Self, String> {
        match descriptor & 0x0F {
            0 => Ok(Self::Missing),
            1 => Ok(Self::Int8),
            2 => Ok(Self::Int16),
            3 => Ok(Self::Int32),
            5 => Ok(Self::Float),
            7 => Ok(Self::Char),
            4 | 6 => Err(
                "Cannot invoke \"htsjdk.variant.bcf2.BCF2Type.read(java.io.InputStream)\" \
                 because \"type\" is null"
                    .to_owned(),
            ),
            id => Err(format!("Index {id} out of bounds for length 8")),
        }
    }

    /// `getMissingBytes` as the `int` `read` compares it with.
    pub(super) fn missing(self) -> i32 {
        match self {
            Self::Missing | Self::Char => 0,
            Self::Int8 => -128,
            Self::Int16 => -32768,
            Self::Int32 => INT32_MISSING,
            Self::Float => FLOAT_MISSING,
        }
    }

    /// The bytes one value takes.
    fn width(self) -> usize {
        match self {
            Self::Missing => 0,
            Self::Int8 | Self::Char => 1,
            Self::Int16 => 2,
            Self::Int32 | Self::Float => 4,
        }
    }
}

/// A decoded value (`decodeTypedValue`): `Integer`, `Double` (kept as the
/// float it was read as), `String`, or a `List` of one of them.
#[derive(Clone, Debug, PartialEq)]
pub(super) enum Typed {
    Null,
    Int(i32),
    Float(f32),
    Str(String),
    Ints(Vec<i32>),
    Floats(Vec<f32>),
    Strs(Vec<String>),
}

impl Typed {
    /// The Java class of the value, for a `ClassCastException`.
    pub(super) fn java_class(&self) -> &'static str {
        match self {
            Self::Null => "null",
            Self::Int(_) => "java.lang.Integer",
            Self::Float(_) => "java.lang.Double",
            Self::Str(_) => "java.lang.String",
            Self::Ints(_) | Self::Floats(_) | Self::Strs(_) => "java.util.ArrayList",
        }
    }

    /// The value the BCF writer encodes, a float widened exactly.
    pub(super) fn to_value(&self) -> super::Value {
        use super::Value;
        match self {
            Self::Null => Value::Null,
            Self::Int(v) => Value::Int(*v),
            Self::Float(v) => Value::Float(f64::from(*v)),
            Self::Str(s) => Value::Str(s.clone()),
            Self::Ints(v) => Value::List(v.iter().map(|&i| Value::Int(i)).collect()),
            Self::Floats(v) => Value::List(v.iter().map(|&f| Value::Float(f64::from(f))).collect()),
            Self::Strs(v) => Value::List(v.iter().map(|s| Value::Str(s.clone())).collect()),
        }
    }

    /// A list of one element as that element (`BCF2GenotypeFieldDecoders`
    /// `GenericDecoder`).
    pub(super) fn unwrapped(self) -> Self {
        match self {
            Self::Ints(v) if v.len() == 1 => Self::Int(v[0]),
            Self::Floats(v) if v.len() == 1 => Self::Float(v[0]),
            Self::Strs(mut v) if v.len() == 1 => Self::Str(v.remove(0)),
            other => other,
        }
    }
}

/// `ClassCastException`'s message.
pub(super) fn cast_error(from: &str, to: &str) -> String {
    format!(
        "class {from} cannot be cast to class {to} ({from} and {to} are in module java.base of \
         loader 'bootstrap')"
    )
}

/// The message of the `NullPointerException` an unboxed `null` key gives.
pub(super) const NULL_KEY: &str = "Cannot invoke \"java.lang.Integer.intValue()\" because the \
     return value of \"htsjdk.variant.bcf2.BCF2Decoder.decodeTypedValue()\" is null";

/// One block (sites or genotypes) read as a stream.
pub(super) struct Block<'a> {
    bytes: &'a [u8],
    at: usize,
}

impl<'a> Block<'a> {
    pub(super) fn new(bytes: &'a [u8]) -> Self {
        Self { bytes, at: 0 }
    }

    fn remaining(&self) -> usize {
        self.bytes.len().saturating_sub(self.at)
    }

    /// The bytes read past the end of the block so far.
    fn overrun(&self) -> usize {
        self.at.saturating_sub(self.bytes.len())
    }

    /// Fail once the block has read more than [`SLACK`] bytes past its
    /// end.
    pub(super) fn check_slack(&self) -> Result<(), String> {
        if self.overrun() > SLACK {
            return Err(format!(
                "a BCF block of {} bytes is read {} bytes past its end",
                self.bytes.len(),
                self.overrun()
            ));
        }
        Ok(())
    }

    /// `BCF2Utils.readByte`: a signed byte, -1 past the end.
    fn byte(&mut self) -> i32 {
        let value = self.bytes.get(self.at).map_or(-1, |&b| i32::from(b as i8));
        self.at = self.at.saturating_add(1);
        value
    }

    /// `BCF2Type.read`: little-endian, the high byte signed.
    pub(super) fn read(&mut self, ty: Type) -> i32 {
        match ty {
            Type::Missing => 0,
            Type::Int8 | Type::Char => self.byte(),
            Type::Int16 => {
                let low = self.byte() & 0xFF;
                let high = self.byte();
                i32::from(((high << 8) | low) as i16)
            }
            Type::Int32 | Type::Float => {
                let b4 = self.byte() & 0xFF;
                let b3 = self.byte() & 0xFF;
                let b2 = self.byte() & 0xFF;
                let b1 = self.byte();
                (b1 << 24) | (b2 << 16) | (b3 << 8) | b4
            }
        }
    }

    /// `readTypeDescriptor`.
    pub(super) fn descriptor(&mut self) -> u8 {
        self.byte() as u8
    }

    /// `decodeInt(descriptor, missing)`: one value, `missing` for the
    /// type's missing value.
    pub(super) fn int_or(&mut self, descriptor: u8, missing: i32) -> Result<i32, String> {
        let ty = Type::of(descriptor)?;
        let value = self.read(ty);
        Ok(if value == ty.missing() {
            missing
        } else {
            value
        })
    }

    /// `decodeNumberOfElements`.
    pub(super) fn count(&mut self, descriptor: u8) -> Result<i32, String> {
        if descriptor >> 4 == 15 {
            let inner = self.descriptor();
            self.int_or(inner, -1)
        } else {
            Ok(i32::from(descriptor >> 4))
        }
    }

    /// `decodeTypedValue()`.
    pub(super) fn typed(&mut self) -> Result<Typed, String> {
        let descriptor = self.descriptor();
        let count = self.count(descriptor)?;
        self.typed_of(descriptor, count)
    }

    /// Refuse a count of values the block cannot hold, before anything is
    /// allocated for it (htsjdk allocates the array first). The bytes past
    /// the end come out of the block's one [`SLACK`].
    fn check_count(&self, count: i32, ty: Type) -> Result<usize, String> {
        if count < 0 {
            return Err(format!("Illegal Capacity: {count}"));
        }
        let count = count as usize;
        let slack = SLACK.saturating_sub(self.overrun());
        if count.saturating_mul(ty.width().max(1)) > self.remaining().saturating_add(slack) {
            return Err(format!(
                "a BCF value of {count} elements is longer than the {} bytes left in its block",
                self.remaining()
            ));
        }
        Ok(count)
    }

    /// `decodeTypedValue(descriptor, size)`.
    pub(super) fn typed_of(&mut self, descriptor: u8, count: i32) -> Result<Typed, String> {
        if count == 0 {
            return Ok(Typed::Null);
        }
        let ty = Type::of(descriptor)?;
        if ty == Type::Char {
            return self.literal_string(count);
        }
        if count == 1 {
            return Ok(self.single(ty));
        }
        let count = self.check_count(count, ty)?;
        let (mut ints, mut floats) = (Vec::new(), Vec::new());
        for _ in 0..count {
            match self.single(ty) {
                Typed::Int(v) => ints.push(v),
                Typed::Float(v) => floats.push(v),
                _ => {}
            }
        }
        Ok(if !ints.is_empty() {
            Typed::Ints(ints)
        } else if !floats.is_empty() {
            Typed::Floats(floats)
        } else {
            Typed::Null
        })
    }

    /// `decodeSingleValue`.
    fn single(&mut self, ty: Type) -> Typed {
        let value = self.read(ty);
        if value == ty.missing() {
            return Typed::Null;
        }
        match ty {
            Type::Missing => Typed::Null,
            Type::Int8 | Type::Int16 | Type::Int32 => Typed::Int(value),
            Type::Float => Typed::Float(f32::from_bits(value as u32)),
            Type::Char => Typed::Int(value & 0xFF),
        }
    }

    /// `decodeLiteralString`: the bytes up to the first NUL, `null` when
    /// none; a text starting with `,` exploded into a list.
    fn literal_string(&mut self, count: i32) -> Result<Typed, String> {
        if count < 0 {
            return Err(format!("{count}"));
        }
        let start = self.at.min(self.bytes.len());
        let end = start.saturating_add(count as usize).min(self.bytes.len());
        let bytes = &self.bytes[start..end];
        // `read(byte[])` stops at the end of the stream: nothing past it
        // is taken.
        self.at = self.at.max(end);
        let good = bytes.iter().position(|&b| b == 0).unwrap_or(bytes.len());
        if good == 0 {
            return Ok(Typed::Null);
        }
        let text = crate::java::decode_utf8(&bytes[..good]).into_owned();
        Ok(match text.strip_prefix(',') {
            Some(rest) => Typed::Strs(java_split_commas(rest)),
            None => Typed::Str(text),
        })
    }

    /// `decodeIntArray(size, type, null)`: `None` when the first value is
    /// missing, else the values up to the first missing one; every value
    /// is read.
    pub(super) fn int_array(
        &mut self,
        count: i32,
        descriptor: u8,
    ) -> Result<Option<Vec<i32>>, String> {
        if count == 0 {
            return Ok(None);
        }
        let ty = Type::of(descriptor)?;
        let count = self.check_count(count, ty)?;
        let mut out = Vec::with_capacity(count);
        let mut cut = false;
        for _ in 0..count {
            let value = self.read(ty);
            if value == ty.missing() {
                cut = true;
            }
            if !cut {
                out.push(value);
            }
        }
        Ok((!out.is_empty()).then_some(out))
    }
}

/// `String.split(",")`: the pieces, trailing empty ones dropped; a text
/// with no comma is itself.
pub(super) fn java_split_commas(text: &str) -> Vec<String> {
    if !text.contains(',') {
        return vec![text.to_owned()];
    }
    let mut pieces: Vec<String> = text.split(',').map(str::to_owned).collect();
    while pieces.last().is_some_and(String::is_empty) {
        pieces.pop();
    }
    pieces
}
