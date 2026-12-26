//! ER5: `qc`, `check` and `report` read the config file only when their
//! arguments hold `"config": true`, as `run_tool` and `chain` do. This
//! binary sets `XDG_CONFIG_HOME` once, before any call, in its one test.

mod common;

use bammetrics_embed::api;
use common::{data, fresh_dir, quoted};

#[test]
fn qc_check_and_report_honour_config_true() {
    let home = fresh_dir("config-home");
    std::fs::create_dir_all(home.join("bammetrics")).expect("config dir");
    let missing = home.join("no-such.fa");
    std::fs::write(
        home.join("bammetrics/config.toml"),
        format!("reference = {}\n", quoted(&missing.display().to_string())),
    )
    .expect("config file");
    // SAFETY: the only test of this binary sets the variable before any
    // call runs, so no other thread reads the environment meanwhile.
    unsafe {
        std::env::set_var("XDG_CONFIG_HOME", &home);
        std::env::remove_var("BAMMETRICS_REFERENCE");
    }
    let note = "not used";
    let dir = fresh_dir("config-qc");
    let qc = |config: &str, prefix: &str| {
        let argv = format!(
            "[{}, \"-o\", {}]",
            quoted(&data("insert_size.bam")),
            quoted(&dir.join(prefix).display().to_string())
        );
        let args = match config {
            "" => argv,
            flag => format!("{{\"args\": {argv}, \"config\": {flag}}}"),
        };
        api::qc(&args)
    };
    let read = qc("true", "with");
    assert!(read.ok(), "{}", read.to_json());
    assert!(
        read.log.iter().any(|line| line.contains(note)),
        "config true read no config file: {}",
        read.to_json()
    );
    for (config, prefix) in [("", "plain"), ("false", "without")] {
        let ignored = qc(config, prefix);
        assert!(ignored.ok(), "{}", ignored.to_json());
        assert!(
            !ignored.log.iter().any(|line| line.contains(note)),
            "config {config:?} read the config file: {}",
            ignored.to_json()
        );
    }

    let metrics = dir.join("with.verdict.json").display().to_string();
    let check = api::check(&format!(
        "{{\"args\": [{}], \"config\": true}}",
        quoted(&metrics)
    ));
    assert!(check.error.is_none(), "{}", check.to_json());
    let report = api::report(&format!(
        "{{\"args\": [{}, \"-o\", {}], \"config\": false}}",
        quoted(&dir.display().to_string()),
        quoted(&dir.join("pages").display().to_string())
    ));
    assert!(report.ok(), "{}", report.to_json());
    let unknown = api::check("{\"argv\": []}");
    assert_eq!(unknown.exit_code, 2, "{}", unknown.to_json());
    let _ = std::fs::remove_dir_all(&dir);
    let _ = std::fs::remove_dir_all(&home);
}
