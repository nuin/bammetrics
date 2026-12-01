//! What the tests of `crates/embed` share: the repository root, a fresh
//! directory, the reply as JSON, the `embed-1` schema and its validator.

#![allow(dead_code)]

use std::fs;
use std::path::{Path, PathBuf};

use bammetrics_formats::json::Json;

#[path = "../../../formats/tests/validator/mod.rs"]
mod validator;

pub fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("repository root")
}

/// `tests/data/NAME` as an absolute path.
pub fn data(name: &str) -> String {
    root().join("tests/data").join(name).display().to_string()
}

/// An empty directory of its own for one test.
pub fn fresh_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("bammetrics-embed-{}-{name}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch dir");
    dir
}

pub fn parse(reply: &str) -> Json {
    Json::parse(reply).unwrap_or_else(|e| panic!("the reply is no JSON ({e}): {reply}"))
}

pub fn int(reply: &Json, key: &str) -> i64 {
    match reply.get(key) {
        Some(Json::Number(text)) => text.parse().expect("an integer"),
        other => panic!("{key}: {other:?}"),
    }
}

pub fn ok(reply: &Json) -> bool {
    reply.get("ok") == Some(&Json::Bool(true))
}

/// `error.kind` and `error.message`, or empty texts for no error.
pub fn error(reply: &Json) -> (String, String) {
    match reply.get("error") {
        Some(Json::Object(_)) => {
            let error = reply.get("error").expect("error");
            let text = |key| {
                error
                    .get(key)
                    .and_then(Json::as_str)
                    .unwrap_or_default()
                    .to_owned()
            };
            (text("kind"), text("message"))
        }
        _ => (String::new(), String::new()),
    }
}

/// `docs/schema/embed-1.json`.
pub fn schema() -> Json {
    let text = fs::read_to_string(root().join("docs/schema/embed-1.json")).expect("the schema");
    Json::parse(&text).expect("the schema is JSON")
}

/// Panics with the first way `reply` breaks `embed-1`.
pub fn valid(reply: &Json, what: &str) {
    let schema = schema();
    validator::validate(&schema, reply, &schema, "$").unwrap_or_else(|e| panic!("{what}: {e}"));
}

/// A JSON text for a string.
pub fn quoted(text: &str) -> String {
    Json::text(text).render_line()
}
