//! The verdict-first per-sample report (docs/05 section 4): one
//! self-contained HTML page from a [`Verdict`] and the parsed metrics files
//! it was evaluated over, and the run index over a set of verdicts
//! (section 4.5). No script, no network request, no dependency
//! beyond the core and verdict crates; HTML by `write!` into a `String`,
//! CSS by `include_str!`, the four plots as inline SVG.
//!
//! The rules of docs/05 section 4.9 apply as in the verdict crate: the page
//! is built from the inputs it is given, with one exception. The `Coverage
//! gaps` table reads the BED beside a `CoverageGapMetrics` input
//! (`<metrics path>.bed`, the name `qc` writes, in the same run directory;
//! docs/06 section 1.7), so the page bytes depend on that file too.

pub mod cohort;
pub mod gaps;
pub mod html;
pub mod index;
pub mod page;
pub mod plots;
pub mod svg;
pub mod theme;

pub use bammetrics_verdict::{Input, Verdict};
pub use cohort::{CohortSample, render_cohort};
pub use html::escape;
pub use index::{SampleSummary, Tally, page_name, render_index, verdict_name, write_index};
pub use page::{FRAGMENT_CLASS, FRAGMENT_POINTS, Options, fragment, render, write};
pub use plots::{Family, Standalone, figure, figure_standalone, figure_with};
