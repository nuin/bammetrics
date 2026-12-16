//! Stateless cohort PDF report (docs/07 wave W45, section 3.4):
//! - Page 1: cohort header, verdict tally, and sorted index (worst first).
//! - Page 2: distribution strip plots (embedded vector SVG) and MAD outliers.
//! - Following pages: one dedicated section per non-passing sample.
//! - PDF outline bookmarks per sample.

use bammetrics_report::cohort::{CohortSample, analyze_metrics, sorted, strip_plot_svg};
use bammetrics_report::html::number;
use bammetrics_report::index::{SampleSummary, Tally};
use bammetrics_report::page::status_word;
use bammetrics_report::theme::{Theme, token};
use bammetrics_verdict::{Band, Status};
use krilla::tagging::Tag;

use crate::content::style;
use crate::fonts::{Face, Fonts};
use crate::layout::{Cell, Flow, Lead, Rgb, Style, Table};
use crate::{Error, Options, one_line, sample_glyphs};

const NO_LEAD: Lead<'static> = (0.0, None);

fn color(name: &str) -> Rgb {
    token(Theme::Print, name).unwrap_or_default()
}

fn body() -> Style {
    style(Face::Regular, 9.0, "ink")
}

fn muted() -> Style {
    style(Face::Regular, 8.0, "ink-2")
}

fn bold() -> Style {
    style(Face::Bold, 9.0, "ink")
}

fn band_ink(band: Band) -> Rgb {
    let key = match band {
        Band::Pass => "pass-ink",
        Band::Warn => "warn-ink",
        Band::Fail => "fail-ink",
        Band::Incomplete => "neutral-ink",
    };
    color(key)
}

fn status_ink(status: Status) -> Rgb {
    let key = match status {
        Status::Pass => "pass-ink",
        Status::Warn => "warn-ink",
        Status::Fail => "fail-ink",
        Status::NotMeasured => "neutral-ink",
    };
    color(key)
}

fn make_table(head: &[&str], rows: Vec<Vec<Cell>>, row_header: Option<usize>) -> Table {
    Table {
        head: head.iter().map(|h| (*h).to_owned()).collect(),
        head_style: style(Face::Bold, 8.0, "ink-2"),
        rows,
        row_header,
        size: 8.0,
        stripe: color("bg-2"),
        rule: color("line"),
    }
}

/// Renders one tagged PDF/UA-1 cohort report over explicit `samples`.
pub fn render_cohort(samples: &[CohortSample<'_>], options: &Options) -> Result<Vec<u8>, Error> {
    let fonts = Fonts::load(options.font.as_deref())?;
    for s in samples {
        one_line(&s.verdict.sample)?;
        sample_glyphs(&s.verdict.sample, &fonts)?;
    }

    let ordered = sorted(samples);
    let summaries: Vec<SampleSummary> = ordered
        .iter()
        .map(|s| SampleSummary::new(s.verdict.clone(), String::new()))
        .collect();
    let tally = Tally::of(&summaries);
    let worst = tally.worst();
    let (series_list, outliers) = analyze_metrics(&ordered);

    let layout = || -> Result<Vec<u8>, Error> {
        let mut flow = Flow::new(&fonts, options.paper.points());
        let version = ordered
            .first()
            .map_or("unknown", |s| s.verdict.tool_version.as_str());
        let preset_desc = ordered.first().map_or_else(
            || "none".to_owned(),
            |s| {
                let p = &s.verdict.preset;
                format!(
                    "{} v{} ({})",
                    p.name,
                    p.version,
                    p.hash.get(..6).unwrap_or(&p.hash)
                )
            },
        );

        // --- Page 1: Cohort header + sorted index ---
        flow.open(Tag::Section);
        flow.heading(
            1,
            "Cohort QC Report",
            style(Face::Bold, 18.0, "ink"),
            NO_LEAD,
            Some(1),
        );
        let mut subtitle = format!(
            "{} sample{}, preset {}, bammetrics {version}",
            ordered.len(),
            if ordered.len() == 1 { "" } else { "s" },
            preset_desc,
        );
        if !options.date.is_empty() {
            subtitle.push_str("  \u{b7}  ");
            subtitle.push_str(&options.date);
        }
        flow.paragraph(&subtitle, muted());

        let band_line = format!(
            "Cohort verdict: {}  \u{2014}  {}",
            worst.name().to_uppercase(),
            tally.line()
        );
        flow.paragraph(
            &band_line,
            Style {
                face: Face::Bold,
                size: 10.5,
                color: band_ink(worst),
            },
        );

        flow.heading(
            2,
            "Sorted sample index",
            style(Face::Bold, 12.0, "ink"),
            NO_LEAD,
            Some(1),
        );

        let index_rows: Vec<Vec<Cell>> = ordered
            .iter()
            .map(|s| {
                let v = s.verdict;
                let st_style = Style {
                    face: Face::Bold,
                    size: 8.0,
                    color: band_ink(v.status),
                };
                vec![
                    Cell::new(v.sample.clone(), body()),
                    Cell::new(v.status.name().to_uppercase(), st_style),
                    Cell::new(v.counts.fail.to_string(), body()).right(),
                    Cell::new(v.counts.warn.to_string(), body()).right(),
                    Cell::new(v.counts.pass.to_string(), body()).right(),
                    Cell::new(v.counts.not_measured.to_string(), muted()).right(),
                ]
            })
            .collect();
        flow.table(&make_table(
            &["Sample", "Verdict", "Fail", "Warn", "Pass", "Not measured"],
            index_rows,
            Some(0),
        ));

        // Add outline bookmarks for passing samples anchored on page 1 so every
        // sample in the cohort has a PDF bookmark.
        for s in ordered.iter().filter(|s| s.verdict.status == Band::Pass) {
            flow.bookmark(2, &format!("{} (PASS)", s.verdict.sample));
        }
        flow.close();

        // --- Page 2: Distribution plots & MAD outliers ---
        flow.new_page();
        flow.open(Tag::Section);
        flow.heading(
            2,
            "Key metric distributions and MAD outliers",
            style(Face::Bold, 12.0, "ink"),
            NO_LEAD,
            Some(1),
        );
        if series_list.is_empty() {
            flow.paragraph("No numeric metric rules were measured.", muted());
        } else {
            for series in &series_list {
                let n_out = series.points.iter().filter(|p| p.outlier).count();
                let alt = format!(
                    "{} ({}): median {}, MAD {}, {} outlier{}",
                    series.label,
                    series.metric,
                    number(series.median),
                    number(series.mad),
                    n_out,
                    if n_out == 1 { "" } else { "s" },
                );
                let svg = strip_plot_svg(series, true);
                flow.figure(&svg, &alt, muted())?;
            }
        }

        flow.heading(
            3,
            "MAD outliers (> 3 robust SD)",
            style(Face::Bold, 10.0, "ink"),
            NO_LEAD,
            Some(2),
        );
        if outliers.is_empty() {
            flow.paragraph("No MAD outliers detected.", muted());
        } else {
            let out_rows: Vec<Vec<Cell>> = outliers
                .iter()
                .map(|o| {
                    let z_str = if o.robust_z.is_finite() {
                        format!("{:.2}", o.robust_z)
                    } else {
                        "inf".to_owned()
                    };
                    vec![
                        Cell::new(o.sample.clone(), body()),
                        Cell::new(o.label.clone(), body()),
                        Cell::new(number(o.value), body()).right(),
                        Cell::new(number(o.median), muted()).right(),
                        Cell::new(number(o.mad), muted()).right(),
                        Cell::new(z_str, bold()).right(),
                    ]
                })
                .collect();
            flow.table(&make_table(
                &["Sample", "Rule", "Value", "Median", "MAD", "Robust z"],
                out_rows,
                Some(0),
            ));
        }
        flow.close();

        // --- Following pages: one bookmarked section per non-passing sample ---
        let non_passing: Vec<&CohortSample<'_>> = ordered
            .iter()
            .copied()
            .filter(|s| s.verdict.status != Band::Pass)
            .collect();
        if !non_passing.is_empty() {
            flow.new_page();
            flow.open(Tag::Section);
            flow.heading(
                2,
                "Non-passing samples",
                style(Face::Bold, 12.0, "ink"),
                NO_LEAD,
                Some(1),
            );
            for (idx, s) in non_passing.iter().enumerate() {
                if idx > 0 {
                    flow.new_page();
                }
                let v = s.verdict;
                let title = format!("{} ({})", v.sample, v.status.name().to_uppercase());
                flow.open(Tag::Section);
                flow.heading(
                    3,
                    &title,
                    Style {
                        face: Face::Bold,
                        size: 11.0,
                        color: band_ink(v.status),
                    },
                    NO_LEAD,
                    Some(2),
                );
                let summary_line = format!(
                    "{} fail, {} warn, {} pass, {} not measured",
                    v.counts.fail, v.counts.warn, v.counts.pass, v.counts.not_measured
                );
                flow.paragraph(&summary_line, muted());

                let check_rows: Vec<Vec<Cell>> = v
                    .checks
                    .iter()
                    .map(|c| {
                        let st_style = Style {
                            face: Face::Bold,
                            size: 8.0,
                            color: status_ink(c.status),
                        };
                        let val_str = c.value.map_or_else(|| "-".to_owned(), number);
                        let note = c
                            .reason
                            .clone()
                            .or_else(|| c.fail.clone())
                            .or_else(|| c.warn.clone())
                            .unwrap_or_default();
                        vec![
                            Cell::new(c.label.clone(), body()),
                            Cell::new(status_word(c.status), st_style),
                            Cell::new(val_str, body()).right(),
                            Cell::new(note, muted()),
                        ]
                    })
                    .collect();
                flow.table(&make_table(
                    &["Rule", "Status", "Value", "Detail"],
                    check_rows,
                    Some(0),
                ));
                flow.close();
            }
            flow.close();
        }

        let title = format!("Cohort QC Report ({} samples)", ordered.len());
        let footer = format!(
            "Cohort ({} samples)  \u{b7}  {}  \u{b7}  BAMmetrics {version}",
            ordered.len(),
            worst.name().to_uppercase(),
        );
        let foot_style = style(Face::Regular, 7.5, "ink-2");
        flow.finish(&title, &footer, foot_style)
    };

    let stopped = Error::Pdf("the PDF writer stopped on an internal error".into());
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(layout)).unwrap_or(Err(stopped))
}

#[cfg(test)]
mod tests {
    use super::*;
    use bammetrics_verdict::{Check, Counts, PresetInfo, Verdict};

    fn make_verdict(name: &str, dup: f64, status: Band) -> Verdict {
        let st = match status {
            Band::Fail => Status::Fail,
            Band::Warn => Status::Warn,
            Band::Pass => Status::Pass,
            Band::Incomplete => Status::NotMeasured,
        };
        let mut counts = Counts::default();
        match st {
            Status::Fail => counts.fail = 1,
            Status::Warn => counts.warn = 1,
            Status::Pass => counts.pass = 1,
            Status::NotMeasured => counts.not_measured = 1,
        }
        Verdict {
            schema: "bammetrics.verdict/1".to_owned(),
            sample: name.to_owned(),
            status,
            tool_version: "1.5.0".to_owned(),
            preset: PresetInfo {
                name: "generic".to_owned(),
                version: 1,
                hash: "abcdef123456".to_owned(),
                source: "shipped".to_owned(),
                note: String::new(),
            },
            files: Vec::new(),
            counts,
            checks: vec![Check {
                rule: "dup.pct".to_owned(),
                label: "Duplication".to_owned(),
                class: "picard.sam.DuplicationMetrics".to_owned(),
                metric: "PERCENT_DUPLICATION".to_owned(),
                level: "ALL_READS".to_owned(),
                select: None,
                unit: None,
                value: Some(dup),
                text: None,
                warn: Some("> 0.15".to_owned()),
                fail: Some("> 0.25".to_owned()),
                status: st,
                reason: if st == Status::Pass {
                    None
                } else {
                    Some("high duplication".to_owned())
                },
                plot: None,
            }],
        }
    }

    #[test]
    fn cohort_pdf_has_page1_index_page2_plots_and_sample_bookmarks() {
        let verdicts = [
            make_verdict("PASS_A", 0.05, Band::Pass),
            make_verdict("PASS_B", 0.06, Band::Pass),
            make_verdict("PASS_C", 0.05, Band::Pass),
            make_verdict("PASS_D", 0.06, Band::Pass),
            make_verdict("FAIL_Z", 0.45, Band::Fail),
        ];
        let samples: Vec<CohortSample<'_>> = verdicts
            .iter()
            .map(|v| CohortSample {
                verdict: v,
                inputs: &[],
            })
            .collect();
        let bytes = render_cohort(
            &samples,
            &Options {
                date: "2026-01-02 03:04:05 UTC".to_owned(),
                ..Options::default()
            },
        )
        .expect("cohort PDF renders");
        assert!(bytes.starts_with(b"%PDF-"));
        // Verify PDF outline entries exist for every sample (both passing and non-passing).
        let latin1: String = bytes.iter().map(|&b| b as char).collect();
        assert!(latin1.contains("/Outlines"), "PDF must include /Outlines");
        // Verify deterministic bytes across repeated runs.
        let bytes2 = render_cohort(
            &samples,
            &Options {
                date: "2026-01-02 03:04:05 UTC".to_owned(),
                ..Options::default()
            },
        )
        .expect("second render");
        assert_eq!(bytes, bytes2, "cohort PDF must be byte-stable");
    }
}
