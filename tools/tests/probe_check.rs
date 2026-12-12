// The tests of `tools/probe.rs`, built and run by `test_probe.py` (the file is not in any crate, so
// no cargo command reaches it).

include!("../probe.rs");

/// Takes whatever it is given and counts the `write` calls that gave it.
struct Counting {
    calls: usize,
    bytes: Vec<u8>,
}

impl ::std::io::Write for Counting {
    fn write(&mut self, buf: &[u8]) -> ::std::io::Result<usize> {
        self.calls += 1;
        self.bytes.extend_from_slice(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> ::std::io::Result<()> {
        Ok(())
    }
}

/// The proposition the file exists for: a row reaches the file in one write, so rows written by
/// tests in parallel cannot interleave inside a line.
#[test]
fn one_write_per_line() {
    let mut w = Counting {
        calls: 0,
        bytes: Vec::new(),
    };
    probe_emit(&mut w, "a_test", &[&"ARC", &1u8, &-2.5f64]);
    assert_eq!(w.calls, 1);
    assert_eq!(
        String::from_utf8(w.bytes).unwrap(),
        "a_test\tARC\t1\t-2.5\n"
    );
}

#[test]
#[should_panic(expected = "a tab or a newline")]
fn tab_field_panics() {
    probe_emit(Vec::new(), "a_test", &[&"ARC", &"x\ty"]);
}

#[test]
#[should_panic(expected = "a tab or a newline")]
fn newline_field_panics() {
    probe_emit(Vec::new(), "a_test", &[&"ARC", &"x\ny"]);
}

#[test]
#[should_panic(expected = "NACRE_PROBE names no file")]
fn no_file_named_panics() {
    probe_path(None);
}

/// The whole path: the file the run names gets one row per call, owned by the calling test. The
/// only test here that reads `NACRE_PROBE`, so no other test races it for the variable.
#[test]
fn rows_reach_the_named_file() {
    let path = ::std::env::temp_dir().join(format!("probe-check-{}.txt", ::std::process::id()));
    let _ = ::std::fs::remove_file(&path);
    // SAFETY: no other test of this binary reads or writes the environment.
    unsafe { ::std::env::set_var("NACRE_PROBE", &path) };
    probe!("ARC", 1, "x");
    probe!("TAG");
    let text = ::std::fs::read_to_string(&path).unwrap();
    ::std::fs::remove_file(&path).unwrap();
    assert_eq!(
        text,
        "rows_reach_the_named_file\tARC\t1\tx\nrows_reach_the_named_file\tTAG\n"
    );
}
