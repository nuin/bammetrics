//! The rule framework's vocabulary: htsjdk 5.0.0's `SAMValidationError.Type`
//! (68 values in Java ordinal order, each with its severity) and one error
//! as `SamFileValidator.addError` receives it, written as
//! `SAMValidationError.toString` writes it.
//!
//! `tests/data/validate_sam/types.tsv` holds the names, severities and
//! ordinals copied from `SAMValidationError.java`; a unit test holds the
//! table below to it.

use std::io::{self, Write};

/// `SAMValidationError.Severity`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Severity {
    Error,
    Warning,
}

impl Severity {
    /// `Severity.name()`.
    pub fn name(self) -> &'static str {
        match self {
            Severity::Error => "ERROR",
            Severity::Warning => "WARNING",
        }
    }
}

macro_rules! types {
    ($($name:ident $severity:ident,)*) => {
        /// `SAMValidationError.Type`, in Java ordinal order; the variant names
        /// are Java's, so a line and the source read alike.
        #[allow(non_camel_case_types)]
        #[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
        pub enum Type {
            $($name,)*
        }

        impl Type {
            /// Every value, in ordinal order.
            pub const ALL: [Type; 68] = [$(Type::$name,)*];

            /// `Type.name()`.
            pub fn name(self) -> &'static str {
                match self {
                    $(Type::$name => stringify!($name),)*
                }
            }

            /// The type's severity (`Type.severity`), whatever the stringency.
            pub fn severity(self) -> Severity {
                match self {
                    $(Type::$name => Severity::$severity,)*
                }
            }
        }
    };
}

types! {
    INVALID_QUALITY_FORMAT Warning,
    INVALID_FLAG_PROPER_PAIR Error,
    INVALID_FLAG_MATE_UNMAPPED Error,
    MISMATCH_FLAG_MATE_UNMAPPED Error,
    INVALID_FLAG_MATE_NEG_STRAND Error,
    MISMATCH_FLAG_MATE_NEG_STRAND Error,
    INVALID_FLAG_FIRST_OF_PAIR Error,
    INVALID_FLAG_SECOND_OF_PAIR Error,
    PAIRED_READ_NOT_MARKED_AS_FIRST_OR_SECOND Warning,
    INVALID_FLAG_NOT_PRIM_ALIGNMENT Error,
    INVALID_FLAG_SUPPLEMENTARY_ALIGNMENT Error,
    INVALID_FLAG_READ_UNMAPPED Error,
    INVALID_INSERT_SIZE Error,
    INVALID_MAPPING_QUALITY Error,
    INVALID_CIGAR Error,
    ADJACENT_INDEL_IN_CIGAR Warning,
    INVALID_MATE_REF_INDEX Error,
    MISMATCH_MATE_REF_INDEX Error,
    INVALID_REFERENCE_INDEX Error,
    INVALID_ALIGNMENT_START Error,
    MISMATCH_MATE_ALIGNMENT_START Error,
    MATE_FIELD_MISMATCH Error,
    INVALID_TAG_NM Error,
    MISSING_TAG_NM Warning,
    MISSING_HEADER Error,
    MISSING_SEQUENCE_DICTIONARY Error,
    MISSING_READ_GROUP Error,
    RECORD_OUT_OF_ORDER Error,
    READ_GROUP_NOT_FOUND Error,
    RECORD_MISSING_READ_GROUP Warning,
    INVALID_INDEXING_BIN Error,
    MISSING_VERSION_NUMBER Error,
    INVALID_VERSION_NUMBER Error,
    TRUNCATED_FILE Error,
    MISMATCH_READ_LENGTH_AND_QUALS_LENGTH Error,
    EMPTY_READ Error,
    CIGAR_MAPS_OFF_REFERENCE Error,
    MISMATCH_READ_LENGTH_AND_E2_LENGTH Error,
    MISMATCH_READ_LENGTH_AND_U2_LENGTH Error,
    E2_BASE_EQUALS_PRIMARY_BASE Warning,
    BAM_FILE_MISSING_TERMINATOR_BLOCK Warning,
    UNRECOGNIZED_HEADER_TYPE Error,
    POORLY_FORMATTED_HEADER_TAG Error,
    HEADER_TAG_MULTIPLY_DEFINED Error,
    HEADER_RECORD_MISSING_REQUIRED_TAG Error,
    HEADER_TAG_NON_CONFORMING_VALUE Error,
    INVALID_DATE_STRING Warning,
    TAG_VALUE_TOO_LARGE Error,
    INVALID_INDEX_FILE_POINTER Error,
    INVALID_PREDICTED_MEDIAN_INSERT_SIZE Error,
    DUPLICATE_READ_GROUP_ID Error,
    MISSING_PLATFORM_VALUE Error,
    INVALID_PLATFORM_VALUE Error,
    DUPLICATE_PROGRAM_GROUP_ID Error,
    MATE_NOT_FOUND Error,
    MATES_ARE_SAME_END Error,
    MISMATCH_MATE_CIGAR_STRING Error,
    MATE_CIGAR_STRING_INVALID_PRESENCE Error,
    INVALID_UNPAIRED_MATE_REFERENCE Error,
    INVALID_UNALIGNED_MATE_START Error,
    MISMATCH_CIGAR_SEQ_LENGTH Error,
    MISMATCH_SEQ_QUAL_LENGTH Error,
    MISMATCH_FILE_SEQ_DICT Error,
    QUALITY_NOT_STORED Warning,
    DUPLICATE_SAM_TAG Error,
    CG_TAG_FOUND_IN_ATTRIBUTES Error,
    REF_SEQ_TOO_LONG_FOR_BAI Warning,
    HEADER_TAG_INVALID_KEY Error,
}

impl Type {
    /// `Type.ordinal()`.
    pub fn ordinal(self) -> usize {
        self as usize
    }

    /// `getHistogramString`: `SEVERITY:TYPE`, the key of the SUMMARY table.
    pub fn histogram_string(self) -> String {
        format!("{}:{}", self.severity().name(), self.name())
    }

    /// `Type.valueOf`: the exact name, as Barclay parses an `IGNORE` value.
    pub fn parse(text: &str) -> Option<Type> {
        Type::ALL.into_iter().find(|t| t.name() == text)
    }
}

/// One `SAMValidationError`: its type, message, source, read name and record
/// number.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ValidationError {
    pub kind: Type,
    pub message: String,
    /// The read name slot: a BAM name's bytes (one Java character per byte),
    /// or the file URI of a termination error. `None` prints no slot.
    pub read_name: Option<Vec<u8>>,
    /// The 1-based record number; `None` (Java's -1) prints no slot.
    pub record: Option<u64>,
    /// `setSource`: the file a header codec error of a BAM names
    /// (`getAbsolutePath`); `None` prints no slot.
    pub source: Option<String>,
}

impl ValidationError {
    /// An error with neither a read name nor a record number.
    pub fn new(kind: Type, message: impl Into<String>) -> Self {
        Self {
            kind,
            message: message.into(),
            read_name: None,
            record: None,
            source: None,
        }
    }

    /// The error with this source.
    pub fn from_source(mut self, source: impl Into<String>) -> Self {
        self.source = Some(source.into());
        self
    }

    /// The error with this read name.
    pub fn named(mut self, name: impl Into<Vec<u8>>) -> Self {
        self.read_name = Some(name.into());
        self
    }

    /// The error with this record number.
    pub fn at(mut self, record: u64) -> Self {
        self.record = Some(record);
        self
    }

    /// `SAMValidationError.toString` and a line end:
    /// `<SEVERITY>::<TYPE>:[File <source>, ][Record <n>, ][Read name <name>, ]<message>`.
    /// Only a header codec error of a BAM has a source. The name's bytes print
    /// as the UTF-8 of their one-byte Java characters.
    pub fn write_line(&self, out: &mut dyn Write) -> io::Result<()> {
        let mut line = Vec::with_capacity(self.message.len() + 64);
        line.extend_from_slice(self.kind.severity().name().as_bytes());
        line.extend_from_slice(b"::");
        line.extend_from_slice(self.kind.name().as_bytes());
        line.push(b':');
        if let Some(source) = &self.source {
            line.extend_from_slice(b"File ");
            line.extend_from_slice(source.as_bytes());
            line.extend_from_slice(b", ");
        }
        if let Some(record) = self.record.filter(|&n| n > 0) {
            line.extend_from_slice(format!("Record {record}, ").as_bytes());
        }
        if let Some(name) = &self.read_name {
            line.extend_from_slice(b"Read name ");
            line.extend_from_slice(&crate::java::latin1_utf8(name));
            line.extend_from_slice(b", ");
        }
        line.extend_from_slice(self.message.as_bytes());
        line.push(b'\n');
        out.write_all(&line)
    }
}
