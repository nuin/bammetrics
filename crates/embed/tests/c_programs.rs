//! The C and C++ headers: `tests/c/smoke.c` and `smoke.cpp` compiled with the
//! system compilers against the static library, run from the repository
//! root; the committed header equals what cbindgen writes from the source.

mod common;

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::{Mutex, PoisonError};

use common::{fresh_dir, root};

/// The profile directory this test runs from (`release` or `debug`).
fn profile() -> &'static str {
    let exe = std::env::current_exe().expect("test executable");
    if exe.components().any(|c| c.as_os_str() == "release") {
        "release"
    } else {
        "debug"
    }
}

/// The packages this process has built. Each is built once, under the
/// lock, so no test relinks the library while another compiles against it.
static BUILT: Mutex<Vec<String>> = Mutex::new(Vec::new());

/// Build `package` in this profile and return the profile directory. A
/// current library, not the one an earlier `cargo build` left.
fn built(package: &str) -> PathBuf {
    let mut done = BUILT.lock().unwrap_or_else(PoisonError::into_inner);
    if done.iter().any(|name| name == package) {
        return root().join("target").join(profile());
    }
    let cargo = std::env::var("CARGO").unwrap_or_else(|_| "cargo".to_owned());
    let mut command = Command::new(cargo);
    command.args(["build", "-p", package]).current_dir(root());
    if profile() == "release" {
        command.arg("--release");
    }
    let status = command.status().expect("run cargo build");
    assert!(status.success(), "cargo build -p {package} failed");
    done.push(package.to_owned());
    root().join("target").join(profile())
}

/// The system libraries a program linked against the static library names
/// (`rustc --print native-static-libs`, measured per platform).
fn system_libraries() -> Vec<&'static str> {
    if cfg!(target_os = "macos") {
        vec![
            "-framework",
            "CoreFoundation",
            "-liconv",
            "-lSystem",
            "-lc",
            "-lm",
        ]
    } else {
        vec!["-lm", "-lpthread", "-ldl", "-lc"]
    }
}

/// Compile one program; returns the executable.
fn compile(compiler: &str, standard: &str, source: &str, out: &Path) -> PathBuf {
    let library = built("bammetrics-embed").join("libbammetrics_embed.a");
    assert!(library.exists(), "{} is missing", library.display());
    let root = root();
    let exe = out.join(source.replace('.', "_"));
    let output = Command::new(compiler)
        .args([standard, "-Wall", "-Wextra", "-Wpedantic", "-Werror"])
        .arg(format!("-I{}", root.join("crates/embed/include").display()))
        .arg(root.join("crates/embed/tests/c").join(source))
        .arg(&library)
        .args(system_libraries())
        .arg("-o")
        .arg(&exe)
        .output()
        .expect("run the compiler");
    assert!(
        output.status.success(),
        "{compiler} {source}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    exe
}

/// The metrics file of the CLI's own chain on the same input.
fn cli_metrics(dir: &Path) -> String {
    let binary = built("bammetrics-cli").join("bammetrics");
    let prefix = dir.join("cli");
    let status = Command::new(binary)
        .args(["chain", "tests/data/insert_size.bam", "-o"])
        .arg(&prefix)
        .args(["+", "insert-size"])
        .current_dir(root())
        .output()
        .expect("run the CLI");
    assert!(status.status.success(), "{status:?}");
    metrics_text(&dir.join("cli.insert_size_metrics"))
}

/// A metrics file without the lines that hold the start time and the
/// command line (it names the output).
fn metrics_text(path: &Path) -> String {
    fs::read_to_string(path)
        .unwrap_or_else(|e| panic!("{}: {e}", path.display()))
        .lines()
        .filter(|line| !line.contains("Started on") && !line.starts_with("# Collect"))
        .collect::<Vec<_>>()
        .join("\n")
}

/// Run a compiled program from the repository root; returns its lines.
fn run(exe: &Path, dir: &Path) -> Vec<String> {
    let big = common::big_sam(dir, 300_000);
    let output = Command::new(exe)
        .arg(dir.join("out"))
        .arg(&big)
        .current_dir(root())
        .output()
        .expect("run the program");
    assert!(
        output.status.success(),
        "{}: {}",
        exe.display(),
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(output.stderr.is_empty(), "stderr: {:?}", output.stderr);
    String::from_utf8(output.stdout)
        .expect("UTF-8 output")
        .lines()
        .map(str::to_owned)
        .collect()
}

fn version_line() -> String {
    format!("\"version\":\"{}\"", env!("CARGO_PKG_VERSION"))
}

#[test]
fn c_program_runs_the_library() {
    let dir = fresh_dir("c-smoke");
    let exe = compile("/usr/bin/cc", "-std=c11", "smoke.c", &dir);
    let lines = run(&exe, &dir);
    assert_eq!(lines.len(), 5, "{lines:?}");
    assert_eq!(lines[0], "abi=1");
    assert!(
        lines[1].starts_with("version={\"schema\":\"bammetrics.embed/1\""),
        "{}",
        lines[1]
    );
    assert!(lines[1].contains(&version_line()), "{}", lines[1]);
    assert_eq!(lines[2], "chain=0 ok=1");
    assert_eq!(lines[3], "usage=2");
    assert_eq!(lines[4], "cancel=130");
    assert_eq!(
        metrics_text(&dir.join("out.insert_size_metrics")),
        cli_metrics(&dir)
    );
    assert!(
        !dir.join("out.cancelled.bam").exists()
            && !fs::read_dir(&dir).expect("dir").any(|e| {
                let name = e.expect("entry").file_name().to_string_lossy().into_owned();
                name.contains("cancelled") || name.ends_with(".tmp")
            }),
        "a cancelled call left a file"
    );
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn cpp_program_runs_the_library() {
    let dir = fresh_dir("cpp-smoke");
    let exe = compile("/usr/bin/c++", "-std=c++17", "smoke.cpp", &dir);
    let lines = run(&exe, &dir);
    assert_eq!(lines.len(), 9, "{lines:?}");
    assert_eq!(lines[0], "abi=1");
    assert!(lines[1].contains(&version_line()), "{}", lines[1]);
    assert_eq!(lines[2], "chain=0 ok=1");
    assert_eq!(
        lines[3],
        "usage=usage exit=2 message=bammetrics: NoSuchTool is not a tool of bammetrics"
    );
    assert_eq!(lines[4], "cancel=130 kind=cancelled");
    assert_eq!(lines[5], "dropped=ok");
    assert_eq!(lines[6], "waited=130");
    assert_eq!(lines[7], "nested_ok=0");
    assert_eq!(lines[8], "pair=4 U+1F600");
    assert_eq!(
        metrics_text(&dir.join("out.insert_size_metrics")),
        cli_metrics(&dir)
    );
    let left: Vec<String> = fs::read_dir(&dir)
        .expect("dir")
        .map(|e| e.expect("entry").file_name().to_string_lossy().into_owned())
        .filter(|name| {
            name.contains("cancelled")
                || name.contains("dropped")
                || name.contains("waited")
                || name.ends_with(".tmp")
        })
        .collect();
    assert!(left.is_empty(), "a cancelled call left {left:?}");
    let _ = fs::remove_dir_all(&dir);
}

/// The committed header is what cbindgen writes now.
#[test]
fn header_matches_source() {
    let tool = root().join("target/tools/bin/cbindgen");
    if !tool.exists() {
        eprintln!(
            "skipped: no {}; `make header` installs cbindgen 0.29.4",
            tool.display()
        );
        return;
    }
    let dir = fresh_dir("header");
    let made = dir.join("bammetrics.h");
    let output = Command::new(&tool)
        .args(["--config", "crates/embed/cbindgen.toml", "--output"])
        .arg(&made)
        .arg("crates/embed")
        .current_dir(root())
        .output()
        .expect("run cbindgen");
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let committed = fs::read_to_string(root().join("crates/embed/include/bammetrics.h"))
        .expect("the committed header");
    assert_eq!(
        fs::read_to_string(&made).expect("the made header"),
        committed,
        "the header is stale; run `make header`"
    );
    let _ = fs::remove_dir_all(&dir);
}

/// Every `extern "C"` function of `src/lib.rs` is in the header.
#[test]
fn header_names_every_export() {
    let source = fs::read_to_string(root().join("crates/embed/src/lib.rs")).expect("lib.rs");
    let header = fs::read_to_string(root().join("crates/embed/include/bammetrics.h"))
        .expect("the committed header");
    let mut names = Vec::new();
    let mut lines = source.lines().peekable();
    while let Some(line) = lines.next() {
        if !line.contains("no_mangle") {
            continue;
        }
        let decl = lines.next().expect("a declaration after no_mangle");
        let name = decl
            .split("fn ")
            .nth(1)
            .and_then(|rest| rest.split('(').next())
            .expect("a function name")
            .trim()
            .to_owned();
        assert!(decl.contains("extern \"C\""), "{decl}");
        names.push(name);
    }
    assert_eq!(names.len(), 13, "{names:?}");
    for name in &names {
        assert!(
            header.contains(&format!("{name}(")),
            "{name} is not in bammetrics.h"
        );
    }
    assert!(header.contains("#define BM_ABI_VERSION 1"));
    assert!(header.contains("#ifndef BAMMETRICS_H"));
    let cpp = fs::read_to_string(root().join("crates/embed/include/bammetrics.hpp")).expect("hpp");
    assert!(cpp.contains("#include \"bammetrics.h\""));
}
