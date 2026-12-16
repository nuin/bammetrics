//! `ValidateSamFile` of Picard 3.5.0 over `bammetrics_core::validate_sam`
//! (wave W29: the record, flag, CIGAR, mate and quality rules of a BAM), for
//! the concordance module `tests/concordance/test_validate_sam_file.py`:
//!
//!     cargo run --release -p bammetrics-core --example validate_sam -- \
//!         I=in.bam MODE=SUMMARY
//!
//! Arguments are Picard's (`KEY=VALUE`, long or short names). The report goes
//! to standard output or `OUTPUT`; the exit status is Picard's: 0 to 3, 255
//! for an exception, 1 for a usage error.

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let status = bammetrics_core::validate_sam::run_cli(
        &args,
        &mut std::io::stdout().lock(),
        &mut std::io::stderr().lock(),
        "validate_sam: ",
    );
    std::process::exit(status);
}
