//! ValidateSamFile, part 1 (wave W29, docs/07 rows W29 to W31): Picard 3.5.0's
//! `ValidateSamFile` over htsjdk 5.0.0's `SamFileValidator`, `SAMRecord.isValid`
//! and `SAMUtils`, for the record, flag, CIGAR, mate and quality rules.
//!
//! The module grows over the wave: a lenient BAM reader that hands every record
//! on as bytes and fails where htsjdk fails, the rule framework (the 68
//! `SAMValidationError.Type` values, their messages and severities, the counts
//! and the output of `MODE=VERBOSE` and `MODE=SUMMARY`), the rules, and the pair
//! maps. [`reader`] is the lenient reader; [`testing`] is a raw-bytes BAM writer that writes one
//! broken record per rule, any field of it wrong, for the unit tests and the
//! corpus generators. It writes the bytes `tests/concordance/raw_bam.py` writes.
//!
//! There is no registry tool until W31: the module is driven by the core example
//! `validate_sam`, which `tests/concordance/test_validate_sam_file.py` holds to
//! Picard's output byte for byte.

pub mod reader;
pub mod testing;
