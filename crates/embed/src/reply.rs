//! The reply of one call, rendered as schema `bammetrics.embed/1`
//! (`docs/schema/embed-1.json`).

use bammetrics_formats::json::Json;

use crate::BM_ABI_VERSION;

/// The `schema` member of every reply.
pub const SCHEMA: &str = "bammetrics.embed/1";

/// The exit code of a usage error: nothing ran.
pub const USAGE: u8 = 2;

/// A usage error found before a call runs, boxed so a `Result` that
/// carries it stays small.
pub type Refused = Box<Reply>;

/// The usage error `message` as a [`Refused`].
pub fn refused(message: impl Into<String>) -> Refused {
    Box::new(Reply::usage(message))
}

/// Why a call has no answer: `error.kind`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// The arguments cannot be acted on (exit 2).
    Usage,
    /// The call ran and failed, or a step of it failed (exit 1).
    Input,
    /// A panic inside the library (exit 1).
    Internal,
    /// The call's cancel flag stopped it (exit 130).
    Cancelled,
}

impl Kind {
    pub fn name(self) -> &'static str {
        match self {
            Kind::Usage => "usage",
            Kind::Input => "input",
            Kind::Internal => "internal",
            Kind::Cancelled => "cancelled",
        }
    }

    /// The kind the command's exit code stands for: 2 a usage error, 130
    /// a cancel, any other an input error.
    pub fn of_code(code: u8) -> Self {
        match code {
            USAGE => Kind::Usage,
            bammetrics_cli::error::CANCELLED => Kind::Cancelled,
            _ => Kind::Input,
        }
    }
}

/// `error`: the kind and the message the command prints on standard error.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Failure {
    pub kind: Kind,
    pub message: String,
}

/// One file the call wrote.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct File {
    pub path: String,
    /// `metrics`, `bam`, `index`, `verdict`, `page`, `manifest`, ...
    pub kind: String,
}

/// The values of one reply. `rows` holds JSON text, so the type carries
/// no JSON value of its own.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Reply {
    /// The command's exit code for the same call.
    pub exit_code: u8,
    pub error: Option<Failure>,
    pub files: Vec<File>,
    /// The call's data as JSON text (`metrics-1`, `tools-1`, ...).
    pub rows: Option<String>,
    /// What the command prints on standard output for the same call.
    pub stdout: Option<String>,
    /// The note lines the command prints on standard error.
    pub log: Vec<String>,
}

impl Reply {
    /// A finished call with the command's exit code `code`.
    pub fn done(code: u8) -> Self {
        Self {
            exit_code: code,
            ..Self::default()
        }
    }

    /// A call that failed with `code`, its kind from the code.
    pub fn failed(code: u8, message: impl Into<String>) -> Self {
        Self::failure(Kind::of_code(code), code, message)
    }

    pub fn failure(kind: Kind, code: u8, message: impl Into<String>) -> Self {
        Self {
            exit_code: code,
            error: Some(Failure {
                kind,
                message: message.into(),
            }),
            ..Self::default()
        }
    }

    /// A usage error: exit 2.
    pub fn usage(message: impl Into<String>) -> Self {
        Self::failure(Kind::Usage, USAGE, message)
    }

    /// A panic or a refused thread: exit 1.
    pub fn internal(message: impl Into<String>) -> Self {
        Self::failure(Kind::Internal, 1, message)
    }

    /// `ok`: false exactly when `error` is set.
    pub fn ok(&self) -> bool {
        self.error.is_none()
    }

    pub fn with_rows(mut self, rows: &Json) -> Self {
        self.rows = Some(rows.render_line());
        self
    }

    pub fn with_stdout(mut self, text: Option<String>) -> Self {
        self.stdout = text;
        self
    }

    pub fn with_files(mut self, files: Vec<File>) -> Self {
        self.files = files;
        self
    }

    /// The reply as one line of `embed-1` JSON: the text the C exports
    /// return.
    pub fn to_json(&self) -> String {
        self.value().render_line()
    }

    fn value(&self) -> Json {
        let member = |key: &str, value: Json| (key.to_owned(), value);
        let error = self.error.as_ref().map_or(Json::Null, |failure| {
            Json::Object(vec![
                member("kind", Json::text(failure.kind.name())),
                member("message", Json::text(&failure.message)),
            ])
        });
        let files = self
            .files
            .iter()
            .map(|file| {
                Json::Object(vec![
                    member("path", Json::text(&file.path)),
                    member("kind", Json::text(&file.kind)),
                ])
            })
            .collect();
        // The rows are the library's own JSON text, so they parse; a
        // text that does not is held as a string rather than dropped.
        let rows = self.rows.as_deref().map_or(Json::Null, |text| {
            Json::parse(text).unwrap_or_else(|_| Json::text(text))
        });
        Json::Object(vec![
            member("schema", Json::text(SCHEMA)),
            member("abi", Json::int(i64::from(BM_ABI_VERSION))),
            member("ok", Json::Bool(self.ok())),
            member("exit_code", Json::int(i64::from(self.exit_code))),
            member("error", error),
            member("files", Json::Array(files)),
            member("rows", rows),
            member("stdout", Json::option_text(self.stdout.as_deref())),
            member("log", Json::strings(self.log.iter().map(String::as_str))),
        ])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ok_is_false_exactly_when_error_is_set() {
        assert!(Reply::done(10).ok());
        assert!(!Reply::usage("x").ok());
        let line = Reply::failed(130, "cancelled").to_json();
        assert!(line.contains("\"kind\":\"cancelled\""), "{line}");
        assert!(line.contains("\"exit_code\":130"), "{line}");
        assert!(line.starts_with("{\"schema\":\"bammetrics.embed/1\",\"abi\":1,"));
    }
}
