"""`tools/probe.rs`, built with rustc and run test by test.

The file is not in any crate, so neither the suite nor `cargo fmt`/clippy reaches it: this test builds
`probe_check.rs` (which includes it) with the workspace's edition and warnings as errors, checks
both files' format, and runs each Rust test by its exact name -- one Python test per Rust test, so a
plant can expect a single name. A missing `rustc` is a failure, not a skip: the gate would read a
probe nobody measured as green.
"""
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

TOOLS = Path(__file__).resolve().parent.parent
SOURCES = [TOOLS / "probe.rs", TOOLS / "tests" / "probe_check.rs"]
EDITION = "2024"


class Probe(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.dir = tempfile.mkdtemp(prefix="probe-check-")
        cls.binary = Path(cls.dir) / "probe_check"
        built = subprocess.run(
            ["rustc", "--edition", EDITION, "--test", "-D", "warnings",
             "-o", str(cls.binary), str(SOURCES[1])],
            capture_output=True, text=True)
        if built.returncode != 0:
            shutil.rmtree(cls.dir)
            raise AssertionError(f"probe_check.rs did not build:\n{built.stderr}")

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.dir)

    def run_rust(self, name):
        done = subprocess.run([str(self.binary), "--exact", name], capture_output=True, text=True)
        self.assertEqual(done.returncode, 0, done.stdout + done.stderr)
        self.assertIn("1 passed", done.stdout)

    def test_one_write_per_line(self):
        self.run_rust("one_write_per_line")

    def test_tab_field_panics(self):
        self.run_rust("tab_field_panics")

    def test_newline_field_panics(self):
        self.run_rust("newline_field_panics")

    def test_no_file_named_panics(self):
        self.run_rust("no_file_named_panics")

    def test_rows_reach_the_named_file(self):
        self.run_rust("rows_reach_the_named_file")

    def test_format(self):
        done = subprocess.run(
            ["rustfmt", "--edition", EDITION, "--check", *map(str, SOURCES)],
            capture_output=True, text=True)
        self.assertEqual(done.returncode, 0, done.stdout + done.stderr)


if __name__ == "__main__":
    unittest.main()
