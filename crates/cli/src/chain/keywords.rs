//! Keyword arguments into the argv of `bammetrics chain`: the Python
//! `chain` and `step` and the embedding library spell a chain's options
//! and each step's options through these, over plain values.

use bammetrics_core::registry::Ty;

use super::python::{self as table, Keyword, Many};
use super::{STEP, VERB};
use crate::config::NO_CONFIG;
use crate::error::VerbError;

/// One keyword value. `Other` is a value of a type the keywords never
/// take, by the name of its type (`dict`), so the error can name it.
#[derive(Clone, Debug, PartialEq)]
pub enum KwValue {
    Bool(bool),
    Int(i64),
    Float(f64),
    Text(String),
    List(Vec<KwValue>),
    Null,
    Other(String),
}

impl KwValue {
    /// The name Python gives the type of the value, as the errors say it.
    pub fn type_name(&self) -> &str {
        match self {
            KwValue::Bool(_) => "bool",
            KwValue::Int(_) => "int",
            KwValue::Float(_) => "float",
            KwValue::Text(_) => "str",
            KwValue::List(_) => "list",
            KwValue::Null => "NoneType",
            KwValue::Other(name) => name,
        }
    }
}

/// Why a keyword cannot be spelled: `Usage` and `Verb` are usage errors
/// (Python `UsageError`), `Type` a value of a type the keyword never takes
/// (Python `TypeError`).
#[derive(Debug)]
pub enum KwError {
    Usage(String),
    Type(String),
    Verb(VerbError),
}

impl std::fmt::Display for KwError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            KwError::Usage(message) | KwError::Type(message) => f.write_str(message),
            KwError::Verb(error) => write!(f, "{error}"),
        }
    }
}

impl From<VerbError> for KwError {
    fn from(error: VerbError) -> Self {
        KwError::Verb(error)
    }
}

/// `x` as Python's `repr` writes a float: the shortest digits that read
/// back as `x`, in positional notation for a decimal exponent from -4 to
/// 15 (`0.0001`, `1.0`), else as `1e-07` or `1.5e+16`.
pub fn python_float(x: f64) -> String {
    if x.is_nan() {
        return "nan".to_owned();
    }
    if x.is_infinite() {
        return if x > 0.0 { "inf" } else { "-inf" }.to_owned();
    }
    let scientific = format!("{x:e}");
    let (mantissa, exponent) = scientific
        .split_once('e')
        .expect("`{:e}` writes an exponent");
    let exponent: i32 = exponent.parse().expect("an integer exponent");
    let (sign, mantissa) = match mantissa.strip_prefix('-') {
        Some(rest) => ("-", rest),
        None => ("", mantissa),
    };
    let digits: String = mantissa.chars().filter(|c| *c != '.').collect();
    if !(-4..16).contains(&exponent) {
        let sign_of_exponent = if exponent < 0 { '-' } else { '+' };
        return format!("{sign}{mantissa}e{sign_of_exponent}{:02}", exponent.abs());
    }
    if exponent < 0 {
        let zeros = "0".repeat((-exponent - 1) as usize);
        return format!("{sign}0.{zeros}{digits}");
    }
    let whole = exponent as usize + 1;
    if digits.len() <= whole {
        format!("{sign}{digits}{}.0", "0".repeat(whole - digits.len()))
    } else {
        format!("{sign}{}.{}", &digits[..whole], &digits[whole..])
    }
}

/// The text a value stands for on a command line: `true` or `false`,
/// Python's `str` of a number, a text as it is.
pub fn plain_text(value: &KwValue) -> String {
    match value {
        KwValue::Bool(flag) => flag.to_string(),
        KwValue::Int(number) => number.to_string(),
        KwValue::Float(number) => python_float(*number),
        KwValue::Text(text) => text.clone(),
        KwValue::List(_) | KwValue::Null | KwValue::Other(_) => String::new(),
    }
}

/// One value of `keyword` as the text the command takes. `label` is empty
/// for a chain option and `step VERB: ` for a step's; `listed` says the
/// value is an item of a list. A value of the wrong type is a usage error
/// naming the keyword: a float that is NaN or infinite, and an item of a
/// list of texts that is not a text (one number alone stands for its
/// text). A path takes a text only ([`KwError::Type`]).
fn value_text(
    label: &str,
    keyword: &Keyword,
    value: &KwValue,
    listed: bool,
) -> Result<String, KwError> {
    let is_bool = matches!(value, KwValue::Bool(_));
    let is_int = matches!(value, KwValue::Int(_));
    let is_number = is_int || matches!(value, KwValue::Float(_));
    let is_text = matches!(value, KwValue::Text(_));
    let finite = !matches!(value, KwValue::Float(x) if !x.is_finite());
    let wanted = match keyword.ty {
        Ty::Bool if is_bool => None,
        Ty::Bool => Some("True or False"),
        Ty::Int if is_int => None,
        Ty::Int => Some("an int"),
        Ty::Float | Ty::Text if !finite => Some("a finite number"),
        Ty::Float if is_number => None,
        Ty::Float => Some("a number"),
        Ty::Text if listed && !is_text => Some("a list of str"),
        Ty::Text if is_bool || is_number || is_text => None,
        Ty::Text => Some("a str or a number"),
        Ty::Path if is_text => None,
        Ty::Path => {
            return Err(KwError::Type(format!(
                "bammetrics {VERB}: {label}{} takes a str or os.PathLike, not {}",
                keyword.name,
                value.type_name()
            )));
        }
    };
    if let Some(wanted) = wanted {
        // `nan` and `inf` say more than `float` does.
        let given = match value {
            KwValue::Float(x) if !finite => python_float(*x),
            other => other.type_name().to_owned(),
        };
        let holding = if listed && finite { "one holding " } else { "" };
        return Err(KwError::Usage(format!(
            "bammetrics {VERB}: {label}{} takes {wanted}, not {holding}{given}",
            keyword.name
        )));
    }
    let text = plain_text(value);
    if text.contains('\0') {
        return Err(KwError::Usage(format!(
            "bammetrics {VERB}: {label}{} cannot hold a NUL byte",
            keyword.name
        )));
    }
    Ok(text)
}

/// The arguments `keyword=value` spells: `--long=VALUE`, once per item of
/// a list for a repeatable option, once with the items joined by commas
/// for `format` and `also`.
pub fn keyword_args(
    label: &str,
    keyword: &Keyword,
    value: &KwValue,
) -> Result<Vec<String>, KwError> {
    let texts = if let KwValue::List(items) = value {
        if keyword.many == Many::One {
            return Err(KwError::Usage(format!(
                "bammetrics {VERB}: {label}{} takes one value, not a {}",
                keyword.name,
                value.type_name()
            )));
        }
        items
            .iter()
            .map(|item| value_text(label, keyword, item, true))
            .collect::<Result<Vec<String>, KwError>>()?
    } else {
        vec![value_text(label, keyword, value, false)?]
    };
    let flag = |text: &str| format!("--{}={text}", keyword.long);
    Ok(match keyword.many {
        Many::Joined if texts.is_empty() => Vec::new(),
        Many::Joined => vec![flag(&texts.join(","))],
        Many::One | Many::Repeated => texts.iter().map(|text| flag(text)).collect(),
    })
}

/// One step as the command spells it: the verb, its role and its
/// options.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct StepArgv {
    /// The verb as the command spells it: `insert-size`, or `write`.
    pub verb: &'static str,
    /// `transform`, `tap`, `write`, `split`, `materialize` or `qc`.
    pub role: &'static str,
    /// The options: `["--minimum-pct=0.1"]`.
    pub args: Vec<String>,
}

impl StepArgv {
    /// `+ VERB OPTIONS`, the words of the step in a chain's argv.
    pub fn words(&self) -> impl Iterator<Item = String> + '_ {
        [STEP.to_owned(), self.verb.to_owned()]
            .into_iter()
            .chain(self.args.iter().cloned())
    }
}

/// The step `verb` (a verb in snake or kebab case, its Picard class, or
/// `write`) with `options` checked against its keywords, in the order
/// given. A `Null` value is left out.
pub fn step_argv(verb: &str, options: &[(String, KwValue)]) -> Result<StepArgv, KwError> {
    let table = table::step_table(verb)?;
    let label = format!("step {}: ", table.verb);
    let mut args = Vec::new();
    for (name, value) in options {
        let keyword = table.keyword(name)?;
        if *value == KwValue::Null {
            continue;
        }
        args.extend(keyword_args(&label, keyword, value)?);
    }
    Ok(StepArgv {
        verb: table.verb,
        role: table.role.name(),
        args,
    })
}

/// The argv of `bammetrics chain` after the verb: the chain's options in
/// the order given (`config` false is `--no-config`), the source, then
/// `+ VERB OPTIONS` per step. A `Null` value is left out.
pub fn chain_argv(
    source: Option<&KwValue>,
    steps: &[StepArgv],
    options: &[(String, KwValue)],
) -> Result<Vec<String>, KwError> {
    let mut argv = Vec::new();
    for (name, value) in options {
        if name == "config" {
            match value {
                KwValue::Bool(true) => {}
                KwValue::Bool(false) => argv.push(NO_CONFIG.to_owned()),
                other => {
                    return Err(KwError::Usage(format!(
                        "bammetrics {VERB}: config takes True or False, not {}",
                        other.type_name()
                    )));
                }
            }
            continue;
        }
        let keyword = table::chain_keyword(name)?;
        if *value != KwValue::Null {
            argv.extend(keyword_args("", &keyword, value)?);
        }
    }
    if let Some(source) = source.filter(|source| **source != KwValue::Null) {
        argv.extend(keyword_args("", &table::source_keyword(), source)?);
    }
    for step in steps {
        argv.extend(step.words());
    }
    Ok(argv)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn floats_print_as_python_prints_them() {
        for (x, text) in [
            (0.1, "0.1"),
            (1.0, "1.0"),
            (0.0, "0.0"),
            (-0.0, "-0.0"),
            (1e-7, "1e-07"),
            (0.0001, "0.0001"),
            (0.00012, "0.00012"),
            (1.5e16, "1.5e+16"),
            (1e15, "1000000000000000.0"),
            (123.456, "123.456"),
            (-2.5, "-2.5"),
            (1e100, "1e+100"),
            (5e-324, "5e-324"),
            (f64::NAN, "nan"),
            (f64::NEG_INFINITY, "-inf"),
        ] {
            assert_eq!(python_float(x), text, "{x}");
        }
    }
}
