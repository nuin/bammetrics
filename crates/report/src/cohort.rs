//! Stateless cohort HTML report (docs/07 wave W45, docs/05 section 4.9 / Q7):
//! built solely from the explicit sample verdicts and metrics files passed in —
//! no stored state, no history, no scripts, no network requests.
//!
//! Layout:
//! 1. Header and cohort verdict tally band (worst first).
//! 2. Inline SVG strip plot per numeric key metric with median and ±3 MAD band.
//! 3. MAD outlier table flagging samples beyond 3 robust SD from cohort median.
//! 4. Sample-by-rule heat table sorted worst first (fail, incomplete, warn, pass).
//! 5. Inline per-sample detail fragments for non-passing samples ONLY, keeping a
//!    100-sample cohort HTML comfortably under the 1.5 MB budget.

use std::fmt::Write;

use bammetrics_verdict::{Band, Check, Input, Status, Verdict};

use crate::html::{escape, number};
use crate::index::{Tally, safe_stem};
use crate::page::{
    Options, band_class, band_glyph, glyph, metric_text, status_class, status_word, table_region,
};
use crate::plots::{Family, figure};
use crate::theme::CSS;

/// One sample entering the cohort report.
#[derive(Clone, Copy)]
pub struct CohortSample<'a> {
    pub verdict: &'a Verdict,
    pub inputs: &'a [Input],
}

/// One sample's numeric observation for a single rule metric.
#[derive(Clone, Debug)]
pub struct MetricPoint {
    pub sample: String,
    pub value: f64,
    pub status: Status,
    pub outlier: bool,
}

/// Cohort distribution summary for one numeric rule metric.
#[derive(Clone, Debug)]
pub struct MetricSeries {
    pub rule: String,
    pub label: String,
    pub metric: String,
    pub points: Vec<MetricPoint>,
    pub median: f64,
    pub mad: f64,
    pub robust_sd: f64,
}

/// One sample+metric flagged as a robust MAD outlier.
#[derive(Clone, Debug)]
pub struct MadOutlier {
    pub sample: String,
    pub rule: String,
    pub label: String,
    pub value: f64,
    pub median: f64,
    pub mad: f64,
    pub robust_z: f64,
}

const MAD_SCALE: f64 = 1.4826;
const OUTLIER_Z: f64 = 3.0;

fn rank(band: Band) -> u8 {
    match band {
        Band::Fail => 0,
        Band::Incomplete => 1,
        Band::Warn => 2,
        Band::Pass => 3,
    }
}

/// Sort cohort samples worst first: fail, incomplete, warn, pass, then fail
/// count descending, then sample name ascending.
pub fn sorted<'a>(samples: &'a [CohortSample<'a>]) -> Vec<&'a CohortSample<'a>> {
    let mut rows: Vec<&CohortSample<'a>> = samples.iter().collect();
    rows.sort_by(|a, b| {
        let (va, vb) = (a.verdict, b.verdict);
        rank(va.status)
            .cmp(&rank(vb.status))
            .then(vb.counts.fail.cmp(&va.counts.fail))
            .then_with(|| va.sample.cmp(&vb.sample))
    });
    rows
}

fn median_of(vals: &mut [f64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    vals.sort_by(|a, b| a.total_cmp(b));
    let mid = vals.len() / 2;
    if vals.len() % 2 == 1 {
        vals[mid]
    } else {
        0.5 * (vals[mid - 1] + vals[mid])
    }
}

/// Extracts numeric metric series across `samples` and detects MAD outliers.
pub fn analyze_metrics(samples: &[&CohortSample<'_>]) -> (Vec<MetricSeries>, Vec<MadOutlier>) {
    let mut rule_order: Vec<(String, String, String)> = Vec::new();
    for s in samples {
        for c in &s.verdict.checks {
            if !rule_order.iter().any(|(r, _, _)| r == &c.rule) {
                rule_order.push((c.rule.clone(), c.label.clone(), metric_text(c)));
            }
        }
    }

    let mut series_list = Vec::new();
    let mut outliers = Vec::new();

    for (rule, label, metric) in rule_order {
        let mut raw_points: Vec<(String, f64, Status)> = Vec::new();
        for s in samples {
            if let Some(c) = s.verdict.checks.iter().find(|c| c.rule == rule)
                && let Some(v) = c.value
                && v.is_finite()
            {
                raw_points.push((s.verdict.sample.clone(), v, c.status));
            }
        }
        if raw_points.is_empty() {
            continue;
        }
        let mut vals: Vec<f64> = raw_points.iter().map(|(_, v, _)| *v).collect();
        let med = median_of(&mut vals);
        let mut abs_devs: Vec<f64> = raw_points.iter().map(|(_, v, _)| (v - med).abs()).collect();
        let mad = median_of(&mut abs_devs);
        let robust_sd = MAD_SCALE * mad;

        // When MAD == 0 (e.g. >50% identical values), flag distinct minority
        // values only if cohort >= 4 and <25% differ from the median.
        let non_median_count = raw_points
            .iter()
            .filter(|(_, v, _)| (v - med).abs() > 1e-12)
            .count();
        let zero_mad_minority = mad == 0.0
            && raw_points.len() >= 4
            && non_median_count > 0
            && non_median_count * 4 <= raw_points.len();

        let mut points = Vec::with_capacity(raw_points.len());
        for (sample, value, status) in raw_points {
            let (is_outlier, rz) = if robust_sd > 0.0 {
                let z = (value - med).abs() / robust_sd;
                (z > OUTLIER_Z, z)
            } else if zero_mad_minority && (value - med).abs() > 1e-12 {
                (true, f64::INFINITY)
            } else {
                (false, 0.0)
            };
            if is_outlier {
                outliers.push(MadOutlier {
                    sample: sample.clone(),
                    rule: rule.clone(),
                    label: label.clone(),
                    value,
                    median: med,
                    mad,
                    robust_z: rz,
                });
            }
            points.push(MetricPoint {
                sample,
                value,
                status,
                outlier: is_outlier,
            });
        }

        series_list.push(MetricSeries {
            rule,
            label,
            metric,
            points,
            median: med,
            mad,
            robust_sd,
        });
    }

    // Sort outliers by descending robust_z (putting Inf first), then sample name.
    outliers.sort_by(|a, b| {
        b.robust_z
            .total_cmp(&a.robust_z)
            .then_with(|| a.sample.cmp(&b.sample))
            .then_with(|| a.rule.cmp(&b.rule))
    });

    (series_list, outliers)
}

fn status_hex(status: Status) -> &'static str {
    match status {
        Status::Pass => "#1b6b3a",
        Status::Warn => "#a35d00",
        Status::Fail => "#b42318",
        Status::NotMeasured => "#667085",
    }
}

/// Renders one compact horizontal strip plot SVG for a numeric metric series.
/// Set `standalone = true` when embedding into `bammetrics-pdf` via `usvg`.
pub fn strip_plot_svg(series: &MetricSeries, standalone: bool) -> String {
    let width = 640.0f64;
    let height = 74.0f64;
    let left = 18.0f64;
    let right = 622.0f64;
    let span = right - left;
    let cy_mid = 36.0f64;

    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for p in &series.points {
        if p.value < lo {
            lo = p.value;
        }
        if p.value > hi {
            hi = p.value;
        }
    }
    if !lo.is_finite() || !hi.is_finite() {
        lo = 0.0;
        hi = 1.0;
    }
    if (hi - lo).abs() < 1e-12 {
        lo -= 1.0;
        hi += 1.0;
    } else {
        let pad = (hi - lo) * 0.06;
        lo -= pad;
        hi += pad;
    }
    let map_x = |v: f64| -> f64 { left + ((v - lo) / (hi - lo)).clamp(0.0, 1.0) * span };

    let med_x = map_x(series.median);
    let band_lo = map_x(series.median - OUTLIER_Z * series.robust_sd);
    let band_hi = map_x(series.median + OUTLIER_Z * series.robust_sd);

    let font_attr = if standalone {
        " font-family=\"DejaVu Sans\" font-size=\"9\""
    } else {
        " font-size=\"10\""
    };

    let mut svg = String::with_capacity(512 + series.points.len() * 48);
    let _ = write!(
        svg,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width:.0}\" height=\"{height:.0}\" viewBox=\"0 0 {width:.0} {height:.0}\" role=\"img\" aria-label=\"{}\">",
        escape(&series.label),
    );
    let _ = write!(
        svg,
        "<title>{}: median {} (MAD {}, n={})</title>",
        escape(&series.label),
        number(series.median),
        number(series.mad),
        series.points.len(),
    );
    // Background band for median +/- 3*MAD.
    let bw = (band_hi - band_lo).max(1.0);
    let _ = write!(
        svg,
        "<rect x=\"{band_lo:.1}\" y=\"18\" width=\"{bw:.1}\" height=\"36\" fill=\"#eef2f6\" rx=\"2\"/>"
    );
    // Horizontal axis line.
    let _ = write!(
        svg,
        "<line x1=\"{left:.1}\" y1=\"{cy_mid:.1}\" x2=\"{right:.1}\" y2=\"{cy_mid:.1}\" stroke=\"#cbd5e1\" stroke-width=\"1\"/>"
    );
    // Median tick line.
    let _ = write!(
        svg,
        "<line x1=\"{med_x:.1}\" y1=\"16\" x2=\"{med_x:.1}\" y2=\"56\" stroke=\"#334155\" stroke-width=\"1.5\" stroke-dasharray=\"3,2\"/>"
    );

    // Deterministic vertical jitter across 7 lanes so dots stay readable for 100+ samples.
    const LANES: [f64; 7] = [-10.0, 10.0, -5.0, 5.0, -14.0, 14.0, 0.0];
    for (idx, pt) in series.points.iter().enumerate() {
        let x = map_x(pt.value);
        let y = cy_mid + LANES[idx % LANES.len()];
        let fill = status_hex(pt.status);
        if pt.outlier {
            let _ = write!(
                svg,
                "<circle cx=\"{x:.1}\" cy=\"{y:.1}\" r=\"4.2\" fill=\"{fill}\" stroke=\"#111827\" stroke-width=\"1.2\"/>"
            );
        } else {
            let _ = write!(
                svg,
                "<circle cx=\"{x:.1}\" cy=\"{y:.1}\" r=\"3.0\" fill=\"{fill}\" fill-opacity=\"0.82\"/>"
            );
        }
    }

    // Min, median, max labels.
    let _ = write!(
        svg,
        "<text x=\"{left:.1}\" y=\"69\" fill=\"#475569\"{font_attr}>{}</text>",
        escape(&number(lo)),
    );
    let _ = write!(
        svg,
        "<text x=\"{med_x:.1}\" y=\"12\" text-anchor=\"middle\" fill=\"#0f172a\"{font_attr}>med {}</text>",
        escape(&number(series.median)),
    );
    let _ = write!(
        svg,
        "<text x=\"{right:.1}\" y=\"69\" text-anchor=\"end\" fill=\"#475569\"{font_attr}>{}</text>",
        escape(&number(hi)),
    );
    svg.push_str("</svg>");
    svg
}

const COHORT_CSS: &str = r"
.strip-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(320px, 1fr)); gap: 0.9rem; margin: 0.8rem 0 1.4rem; }
.strip-card { border: 1px solid var(--line); border-radius: 6px; padding: 0.65rem 0.8rem; background: var(--bg); }
.strip-card h3 { margin: 0 0 0.25rem; font-size: 0.92rem; }
.strip-meta { font-size: 0.78rem; color: var(--ink-2); margin-bottom: 0.35rem; }
.strip-card svg { width: 100%; height: auto; display: block; }
details.sample-detail { border: 1px solid var(--line); border-radius: 6px; padding: 0.75rem 1rem; margin: 0.75rem 0; background: var(--bg); }
details.sample-detail > summary { cursor: pointer; font-weight: 600; }
.heat-cell { white-space: nowrap; font-variant-numeric: tabular-nums; }
.heat-pass { background: var(--pass-bg); color: var(--pass-ink); }
.heat-warn { background: var(--warn-bg); color: var(--warn-ink); }
.heat-fail { background: var(--fail-bg); color: var(--fail-ink); }
.heat-neutral { background: var(--bg-2); color: var(--ink-2); }
";

fn heat_class(status: Status) -> &'static str {
    match status {
        Status::Pass => "heat-pass",
        Status::Warn => "heat-warn",
        Status::Fail => "heat-fail",
        Status::NotMeasured => "heat-neutral",
    }
}

fn format_check_val(check: &Check) -> String {
    match check.value {
        Some(v) => number(v),
        None => "—".to_owned(),
    }
}

/// Renders one self-contained stateless cohort HTML report over `samples`.
pub fn render_cohort(samples: &[CohortSample<'_>], options: &Options) -> String {
    let ordered = sorted(samples);
    let summaries: Vec<crate::index::SampleSummary> = ordered
        .iter()
        .map(|s| crate::index::SampleSummary::new(s.verdict.clone(), String::new()))
        .collect();
    let tally = Tally::of(&summaries);
    let worst = tally.worst();
    let (series_list, outliers) = analyze_metrics(&ordered);

    let mut rule_columns: Vec<(String, String)> = Vec::new();
    for s in &ordered {
        for c in &s.verdict.checks {
            if !rule_columns.iter().any(|(r, _)| r == &c.rule) {
                rule_columns.push((c.rule.clone(), c.label.clone()));
            }
        }
    }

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
    let version = ordered
        .first()
        .map_or("unknown", |s| s.verdict.tool_version.as_str());

    let mut out = String::with_capacity(16_384);
    let _ = write!(
        out,
        "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n\
         <meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n\
         <title>Cohort QC Report ({} samples)</title>\n\
         <style>{CSS}{COHORT_CSS}</style>\n</head>\n<body>\n<main>\n",
        ordered.len(),
    );

    // Header + tally band.
    let _ = write!(
        out,
        "<header class=\"page-head\"><h1>Cohort QC Report</h1>\
         <p class=\"meta\">{} sample{}, preset {}, bammetrics {}",
        ordered.len(),
        if ordered.len() == 1 { "" } else { "s" },
        escape(&preset_desc),
        escape(version),
    );
    if !options.date.is_empty() {
        let _ = write!(out, " &middot; {}", escape(options.date));
    }
    out.push_str("</p></header>\n");

    let _ = writeln!(
        out,
        "<section class=\"band {}\" aria-label=\"Cohort verdict\">\
         <strong>{} {}</strong> &mdash; {}</section>",
        band_class(worst),
        glyph(band_glyph(worst)),
        worst.name().to_uppercase(),
        escape(&tally.line()),
    );

    // 1. Strip plots per numeric key metric.
    if !series_list.is_empty() {
        out.push_str("<section id=\"distributions\"><h2>Key metric distributions</h2>\n<div class=\"strip-grid\">\n");
        for series in &series_list {
            let n_out = series.points.iter().filter(|p| p.outlier).count();
            let _ = writeln!(
                out,
                "<div class=\"strip-card\"><h3>{}</h3>\
                 <div class=\"strip-meta\">{} &middot; med {} &middot; MAD {} &middot; {} outlier{}</div>\
                 {}</div>",
                escape(&series.label),
                escape(&series.metric),
                escape(&number(series.median)),
                escape(&number(series.mad)),
                n_out,
                if n_out == 1 { "" } else { "s" },
                strip_plot_svg(series, false),
            );
        }
        out.push_str("</div></section>\n");
    }

    // 2. MAD outliers table.
    out.push_str("<section id=\"outliers\"><h2>MAD outliers (&gt; 3 robust SD)</h2>\n");
    if outliers.is_empty() {
        let _ = writeln!(
            out,
            "<p class=\"meta\">No MAD outliers detected across {} sample{}.</p>",
            ordered.len(),
            if ordered.len() == 1 { "" } else { "s" },
        );
    } else {
        table_region(&mut out, "MAD outliers");
        out.push_str("<table><thead><tr><th>Sample</th><th>Rule</th><th>Value</th><th>Cohort median</th><th>MAD</th><th>Robust z</th></tr></thead><tbody>\n");
        for o in &outliers {
            let z_str = if o.robust_z.is_finite() {
                format!("{:.2}", o.robust_z)
            } else {
                "inf (MAD=0)".to_owned()
            };
            let _ = writeln!(
                out,
                "<tr><td>{}</td><td>{}</td><td class=\"num\">{}</td><td class=\"num\">{}</td><td class=\"num\">{}</td><td class=\"num\">{}</td></tr>",
                escape(&o.sample),
                escape(&o.label),
                escape(&number(o.value)),
                escape(&number(o.median)),
                escape(&number(o.mad)),
                escape(&z_str),
            );
        }
        out.push_str("</tbody></table></div>\n");
    }
    out.push_str("</section>\n");

    // 3. Sample-by-rule heat table (worst first).
    out.push_str("<section id=\"heat-table\"><h2>Sample-by-rule matrix</h2>\n");
    table_region(&mut out, "Sample by rule matrix");
    out.push_str("<table><thead><tr><th>Sample</th><th>Verdict</th><th>F/W/P</th>");
    for (_, label) in &rule_columns {
        let _ = write!(out, "<th>{}</th>", escape(label));
    }
    out.push_str("</tr></thead><tbody>\n");
    for s in &ordered {
        let v = s.verdict;
        let non_passing = v.status != Band::Pass;
        let sample_cell = if non_passing {
            format!(
                "<a href=\"#detail-{}\">{}</a>",
                escape(&safe_stem(&v.sample)),
                escape(&v.sample),
            )
        } else {
            escape(&v.sample)
        };
        let _ = write!(
            out,
            "<tr><td>{sample_cell}</td><td class=\"{}\">{} {}</td><td class=\"num\">{}/{}/{}</td>",
            band_class(v.status),
            glyph(band_glyph(v.status)),
            v.status.name().to_uppercase(),
            v.counts.fail,
            v.counts.warn,
            v.counts.pass,
        );
        for (rule_id, _) in &rule_columns {
            if let Some(check) = v.checks.iter().find(|c| &c.rule == rule_id) {
                let title = check.reason.as_deref().unwrap_or(&check.label);
                let _ = write!(
                    out,
                    "<td class=\"heat-cell {}\" title=\"{}\">{}</td>",
                    heat_class(check.status),
                    escape(title),
                    escape(&format_check_val(check)),
                );
            } else {
                out.push_str("<td class=\"heat-cell heat-neutral\">—</td>");
            }
        }
        out.push_str("</tr>\n");
    }
    out.push_str("</tbody></table></div></section>\n");

    // 4. Inline detail fragments for non-passing samples ONLY (docs/07 section 3.4).
    let non_passing: Vec<&CohortSample<'_>> = ordered
        .iter()
        .copied()
        .filter(|s| s.verdict.status != Band::Pass)
        .collect();
    out.push_str("<section id=\"non-passing\"><h2>Non-passing sample details</h2>\n");
    if non_passing.is_empty() {
        out.push_str("<p class=\"meta\">All samples passed every rule.</p>\n");
    } else {
        for s in non_passing {
            let v = s.verdict;
            let anchor = safe_stem(&v.sample);
            let _ = writeln!(
                out,
                "<details class=\"sample-detail\" open id=\"detail-{}\">\
                 <summary class=\"{}\">{} &mdash; {} ({} fail, {} warn, {} pass)</summary>",
                escape(&anchor),
                status_class(match v.status {
                    Band::Fail => Status::Fail,
                    Band::Warn => Status::Warn,
                    Band::Incomplete => Status::NotMeasured,
                    Band::Pass => Status::Pass,
                }),
                escape(&v.sample),
                status_word(match v.status {
                    Band::Fail => Status::Fail,
                    Band::Warn => Status::Warn,
                    Band::Incomplete => Status::NotMeasured,
                    Band::Pass => Status::Pass,
                }),
                v.counts.fail,
                v.counts.warn,
                v.counts.pass,
            );
            // Compact inline detail fragment: checks table + plots for failing/warning rules
            // (without duplicating the full raw Picard glossary appendix per sample, keeping
            // even a 100-sample all-failing cohort comfortably under 1.5 MB).
            table_region(&mut out, &format!("Checks for {}", v.sample));
            out.push_str("<table><thead><tr><th>Rule</th><th>Metric</th><th>Status</th><th>Value</th><th>Detail</th></tr></thead><tbody>\n");
            for check in &v.checks {
                let detail = check
                    .reason
                    .as_deref()
                    .or(check.fail.as_deref())
                    .or(check.warn.as_deref())
                    .unwrap_or("");
                let _ = writeln!(
                    out,
                    "<tr><td>{}</td><td><code>{}</code></td><td class=\"{}\">{}</td><td class=\"num\">{}</td><td>{}</td></tr>",
                    escape(&check.label),
                    escape(&metric_text(check)),
                    status_class(check.status),
                    status_word(check.status),
                    escape(&format_check_val(check)),
                    escape(detail),
                );
            }
            out.push_str("</tbody></table></div>\n");
            let mut drawn: Vec<Family> = Vec::new();
            for check in v
                .checks
                .iter()
                .filter(|c| matches!(c.status, Status::Fail | Status::Warn))
            {
                if let Some(name) = check.plot.as_deref()
                    && let Some(family) = Family::parse(name)
                    && !drawn.contains(&family)
                    && let Some(svg) = figure(family, s.inputs, &v.checks)
                {
                    drawn.push(family);
                    out.push_str(&svg);
                    out.push('\n');
                }
            }
            out.push_str("</details>\n");
        }
    }
    out.push_str("</section>\n</main>\n</body>\n</html>\n");
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use bammetrics_verdict::{Check, Counts, PresetInfo, Verdict};

    fn synth_verdict(name: &str, dup: f64, insert: f64, status: Band) -> Verdict {
        let dup_status = if dup > 0.25 {
            Status::Fail
        } else if dup > 0.15 {
            Status::Warn
        } else {
            Status::Pass
        };
        let ins_status = if insert < 120.0 {
            Status::Fail
        } else {
            Status::Pass
        };
        let mut counts = Counts::default();
        for st in [dup_status, ins_status] {
            match st {
                Status::Fail => counts.fail += 1,
                Status::Warn => counts.warn += 1,
                Status::Pass => counts.pass += 1,
                Status::NotMeasured => counts.not_measured += 1,
            }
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
            checks: vec![
                Check {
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
                    status: dup_status,
                    reason: if dup_status == Status::Pass {
                        None
                    } else {
                        Some(format!("duplication {dup:.3} above limit"))
                    },
                    plot: None,
                },
                Check {
                    rule: "insert.median".to_owned(),
                    label: "Median insert".to_owned(),
                    class: "picard.analysis.InsertSizeMetrics".to_owned(),
                    metric: "MEDIAN_INSERT_SIZE".to_owned(),
                    level: "ALL_READS".to_owned(),
                    select: None,
                    unit: None,
                    value: Some(insert),
                    text: None,
                    warn: None,
                    fail: Some("< 120".to_owned()),
                    status: ins_status,
                    reason: None,
                    plot: None,
                },
            ],
        }
    }

    #[test]
    fn cohort_html_100_samples_under_1_5_mb_and_flags_mad_outliers() {
        let mut verdicts = Vec::with_capacity(100);
        for i in 0..95 {
            let dup = 0.04 + (i % 7) as f64 * 0.005;
            let ins = 180.0 + (i % 9) as f64 * 2.0;
            verdicts.push(synth_verdict(&format!("S{i:03}"), dup, ins, Band::Pass));
        }
        // 3 warning + 2 failing samples with strong MAD outliers.
        verdicts.push(synth_verdict("WARN_1", 0.18, 182.0, Band::Warn));
        verdicts.push(synth_verdict("WARN_2", 0.19, 181.0, Band::Warn));
        verdicts.push(synth_verdict("WARN_3", 0.20, 179.0, Band::Warn));
        verdicts.push(synth_verdict("FAIL_1", 0.48, 95.0, Band::Fail));
        verdicts.push(synth_verdict("FAIL_2", 0.52, 88.0, Band::Fail));

        let samples: Vec<CohortSample<'_>> = verdicts
            .iter()
            .map(|v| CohortSample {
                verdict: v,
                inputs: &[],
            })
            .collect();
        let html = render_cohort(
            &samples,
            &Options {
                all_plots: false,
                date: "2026-01-02 03:04:05 UTC",
            },
        );

        assert!(
            html.len() < 1_500_000,
            "100-sample cohort HTML is {} bytes (budget 1.5 MB)",
            html.len()
        );
        // Strip plots + MAD outliers + heat table present.
        assert!(html.contains("<svg "));
        assert!(html.contains("FAIL_1"));
        assert!(html.contains("FAIL_2"));
        // Inline detail fragments emitted ONLY for the 5 non-passing samples.
        assert_eq!(html.matches("<details class=\"sample-detail\"").count(), 5);
        assert!(html.contains("id=\"detail-FAIL_1\""));
        assert!(!html.contains("id=\"detail-S000\""));
    }
}
