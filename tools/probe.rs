// A spike's probe line: one row per call, appended to the file the run names.
//
// Mount it at the head of the module that probes, then call `probe!` in that module:
//
//     include!(concat!(env!("CARGO_MANIFEST_DIR"), "/../../tools/probe.rs"));
//     probe!("ARC", centre_err as u8, meet_none as u8);
//
// and run with the file named: `NACRE_PROBE=/abs/path/probe.txt cargo test ...`. The row is
// `owner \t tag \t field ... \n`. The owner is the name of the thread that called: the test, on a
// test's own thread, and `?` on a rayon worker, which has no name. In the default (parallel)
// build most of the boolean's work runs on rayon workers, so most rows are `?`; a probe that
// counts per test runs `cargo test -p nacre-ops --no-default-features`, where the same rows all
// carry their test.
//
// Why a file and one write: a passing test's stderr is captured and thrown away, so `eprintln!`
// undercounts the suite; and `writeln!` issues several writes per line, so the rows of tests
// running in parallel interleave inside a line. The line is built whole and written with one
// `write_all` on a file opened for append.
//
// Every failure panics -- no `NACRE_PROBE`, a file that does not open, a write that fails, a field
// that renders a tab or a newline -- because a probe that stays silent reads as a count of zero.
// Risk: a probe inside a test that expects a panic through `catch_unwind` has its own panic read
// as the expected one.
//
// The file is included, not imported: it has no `use` (a host module's own `Write` import would
// clash) and no inner doc. `probe!` is seen after the `include!` line and resolves `probe_line`
// where it is called: in the module that included it, and in a child that imports it
// (`use super::*;`, as every child file here starts) -- not in a child without that import.

macro_rules! probe {
    ($tag:expr $(, $field:expr)* $(,)?) => {
        probe_line(&[&$tag as &dyn ::std::fmt::Display $(, &$field as &dyn ::std::fmt::Display)*])
    };
}

/// Appends one row to the file `NACRE_PROBE` names, in one write.
fn probe_line(fields: &[&dyn ::std::fmt::Display]) {
    static FILE: ::std::sync::OnceLock<::std::fs::File> = ::std::sync::OnceLock::new();
    let file = FILE.get_or_init(|| {
        let path = probe_path(::std::env::var_os("NACRE_PROBE"));
        ::std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(&path)
            .unwrap_or_else(|e| panic!("probe: cannot open {}: {e}", path.display()))
    });
    probe_emit(file, &probe_owner(), fields);
}

/// The probe file: the run must name one.
fn probe_path(var: Option<::std::ffi::OsString>) -> ::std::path::PathBuf {
    var.map(::std::path::PathBuf::from)
        .expect("probe: NACRE_PROBE names no file -- run with NACRE_PROBE=/abs/path")
}

/// The test that did the work. The rule is `ledger::make_owner`'s in nacre-ops: a pool worker of
/// `ledger::owned` is named `{test}#{i}`, so the name is cut at `#`. It is spelled again here
/// because a spike in a crate below nacre-ops cannot call it.
fn probe_owner() -> String {
    let t = ::std::thread::current();
    let name = t.name().unwrap_or("?");
    name.split('#').next().unwrap_or(name).to_owned()
}

/// Builds the row whole and hands it to `w` in one `write_all`.
fn probe_emit(mut w: impl ::std::io::Write, owner: &str, fields: &[&dyn ::std::fmt::Display]) {
    let mut line = String::from(owner);
    for field in fields {
        let text = field.to_string();
        assert!(
            !text.contains(['\t', '\n']),
            "probe: a field renders a tab or a newline, which would break the row: {text:?}"
        );
        line.push('\t');
        line.push_str(&text);
    }
    line.push('\n');
    w.write_all(line.as_bytes())
        .unwrap_or_else(|e| panic!("probe: the write failed: {e}"));
}
