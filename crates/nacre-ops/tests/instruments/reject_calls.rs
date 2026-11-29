//! **A refusal is recorded at the nacre-ops line that raised it, so `reject`, `reject_at` and
//! `or_reject` are only ever called, never handed on as values.**
//!
//! In a test build the three are `#[track_caller]`, and the census and `raise_probe` record
//! `Location::caller()`. A function handed on as a value (`.map_err(reject)`) is called by `core`,
//! and the line recorded is the toolchain's `ops/function.rs`: a census fixture would have to pin
//! a path that differs per machine, `distinct_sites` would count every such site as one, and a
//! scoreboard's `Refused(name, file)` could not name the guard. A reason carried in a `Result` is
//! raised with `OrReject::or_reject` (`src/error.rs`).
//!
//! **The rule.** In the code part of a line ([`crate::lex::split_line`]), each of the three names
//! as a whole word (`_` is a word character, so `reject_census` is another word) is followed by
//! `(` — a call, `.or_reject()`, or the definition — or stands in a one-line `use` without `as`.
//! Anything else is a value. The walk is all of `src`, tests included, because test code raises
//! refusals too; other crates cannot name the three, which are `pub(crate)`.
//!
//! Being textual it is a tripwire, not a proof: a `use` spread over lines, or a block comment, is
//! not read (the tree has neither), so [`the_rule_reads_what_it_should`] pins it against literal
//! lines. Why this is a scan and not clippy's `disallowed-methods` is the design's «가지 말 것» row
//! on this scan.

/// The funnel's names.
const NAMES: [&str; 3] = ["reject", "reject_at", "or_reject"];

fn is_word(c: char) -> bool {
    c.is_alphanumeric() || c == '_'
}

/// Is `code` a one-line `use` (any visibility) with no rename?
fn plain_use(code: &str) -> bool {
    let t = code.trim_start();
    let t = match t.strip_prefix("pub") {
        Some(rest) if rest.starts_with('(') => rest.find(')').map_or(rest, |k| &rest[k + 1..]),
        Some(rest) => rest,
        None => t,
    };
    t.trim_start().starts_with("use ")
        && code.trim_end().ends_with(';')
        && !words(code).any(|(w, _)| w == "as")
}

/// Every whole word of `code`, with the byte offset just past it.
fn words(code: &str) -> impl Iterator<Item = (&str, usize)> {
    let mut start = None;
    code.char_indices()
        .chain(std::iter::once((code.len(), ' ')))
        .filter_map(move |(k, c)| match (start, is_word(c)) {
            (None, true) => {
                start = Some(k);
                None
            }
            (Some(s), false) => {
                start = None;
                Some((&code[s..k], k))
            }
            _ => None,
        })
}

/// Does `line` hand one of [`NAMES`] on as a value?
fn hands_on(line: &str) -> bool {
    let code = crate::lex::split_line(line).0;
    let in_use = plain_use(&code);
    words(&code)
        .any(|(w, end)| NAMES.contains(&w) && !in_use && !code[end..].trim_start().starts_with('('))
}

fn sources() -> Vec<std::path::PathBuf> {
    let src = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
    let mut out: Vec<_> = crate::walk::files_under(&src, |_| true)
        .into_iter()
        .filter(|p| p.extension().is_some_and(|e| e == "rs"))
        .collect();
    out.sort();
    out
}

/// No exemptions: a site that wants the reason as a value has `or_reject`.
#[test]
fn a_refusal_is_raised_where_it_is_called() {
    let mut offenders = Vec::new();
    for path in sources() {
        let text = std::fs::read_to_string(&path).expect("read");
        for (n, line) in text.lines().enumerate() {
            if hands_on(line) {
                offenders.push(format!("{}:{}", path.display(), n + 1));
            }
        }
    }
    assert_eq!(
        offenders,
        Vec::<String>::new(),
        "`reject`, `reject_at` or `or_reject` handed on as a value records core's line, not the \
         guard's -- call it, or raise a `Result`'s reason with `.or_reject()`"
    );
}

/// **The rule is exercised on strings, not on the tree** — a scan that only ever sees a clean tree
/// has not been shown to say anything at all.
#[test]
fn the_rule_reads_what_it_should() {
    for line in [
        "let mat = side.map_err(reject)?;",
        "let f = reject;",
        "    .unwrap_or_else(reject)",
        "use crate::reject as r;",
        "x.and_then(OrReject::or_reject)",
    ] {
        assert!(hands_on(line), "a value: {line}");
    }
    for line in [
        "return Err(reject(RejectReason::X));",
        "crate::reject_at(t, w)",
        "let mat = side.or_reject()?;",
        "pub(crate) use error::{abstention_reason, reject, reject_at};",
        "use crate::{reject, RejectReason};",
        "// .map_err(reject)",
        r#"let s = "map_err(reject)";"#,
        "reject_census::raised(reason, loc);",
        "pub(crate) fn reject(reason: RejectReason) -> BoolError {",
        "fn or_reject(self) -> Result<T, BoolError> {",
    ] {
        assert!(!hands_on(line), "not a value: {line}");
    }
}
