//! The chain-reader of wave W19 (docs/07): htsjdk 5.0.0's UCSC chain file
//! reader (`Chain.loadChains`) and its lifter (`LiftOver`), for
//! `LiftOverIntervalList` and `LiftoverVcf`.
//!
//! - [`ChainSet::read`] and [`ChainSet::parse`] read a chain file as
//!   `loadChain` reads it: comment lines between chains, a header of 13
//!   fields split by `split("\\s")`, block lines up to a blank line or the
//!   end, each chain validated as it is read. Every message is htsjdk's,
//!   with `in chain file <name> at line <n>` where htsjdk adds it; a bad
//!   number in a block line is the raw `NumberFormatException`.
//! - Chains are kept as `OverlapDetector<Chain>(0, 0)` keeps them: one
//!   node per from-interval `(fromStart + 1, fromEnd)`, the chains of a
//!   node a `HashSet<Chain>`, so two equal chains (every field and block)
//!   are one. [`ChainSet::overlaps`] gives the chains over a query in the
//!   order of the `HashSet<Chain>` `getOverlaps` returns.
//! - [`Lifter::lift`] is `LiftOver.liftOver(interval, minMatch)`: no lift
//!   when two chains pass, the below-threshold `INFO` lines through the
//!   caller's closure, the counter of `getFailedIntervalsBelowThreshold`.
//!   [`Lifter::diagnostic`] gives the `PartialLiftover` lines of
//!   `diagnosticLiftover`.
//! - [`ChainSet::validate_to_sequences`] names the first chain of
//!   `getAll()` whose target the dictionary lacks, as htsjdk names it.
//!
//! Arithmetic is Java `int` arithmetic (block starts wrap). A chain whose
//! block sizes are all at least 0 and whose block ends do not wrap is
//! searched from the first block that can meet the query (a binary search
//! over the block ends); any other chain is walked from its first block as
//! htsjdk walks every chain. The result is the same.
//!
//! The file is streamed: a line holds at most [`MAX_LINE_BYTES`]; there is
//! no cap on the file (an hg38 chain is about 1.3 million blocks, 16 MB as
//! [`Block`]s).

mod chain;
mod lift;
mod order;

pub use chain::{Block, Chain, ChainSet, MAX_LINE_BYTES};
pub use lift::Lifter;

/// An interval to lift: htsjdk's `Interval`, 1-based and closed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Query<'a> {
    pub contig: &'a str,
    pub start: i32,
    pub end: i32,
    pub negative: bool,
    /// `None` prints `null` in a message and `.` in an interval's text.
    pub name: Option<&'a str>,
}

/// A lifted interval, 1-based and closed; the caller keeps the name.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Lifted {
    pub contig: String,
    pub start: i32,
    pub end: i32,
    pub negative: bool,
}

#[cfg(test)]
mod tests;
