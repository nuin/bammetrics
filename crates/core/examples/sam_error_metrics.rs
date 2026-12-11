//! `CollectSamErrorMetrics` of Picard 3.5.0, part 1 (wave W32), over
//! `bammetrics_core::sam_error_metrics`, for the concordance module
//! `tests/concordance/test_collect_sam_error_metrics.py`:
//!
//!     cargo run -p bammetrics-core --example sam_error_metrics -- \
//!         I=in.bam R=ref.fa O=out/x ERROR_METRICS=null ERROR_METRICS=ERROR:CYCLE
//!
//! Arguments are Picard's (`KEY=VALUE`, long or short names). The tool is
//! not in the registry until wave W33. Exit 0, or 1 with the error.

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if let Err(error) = bammetrics_core::sam_error_metrics::TOOL.run_cli(&args) {
        eprintln!("sam_error_metrics: {error}");
        std::process::exit(1);
    }
}
