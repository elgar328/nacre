import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import gate

ROOT = Path(__file__).resolve().parent.parent.parent

SAMPLE = """\
# Title

### 관문 (x)

```sh
cargo fmt --all -- --check        # [글]
# a comment line

cargo test --workspace            # runs
cargo tree -p a > target/t.txt    # [글] no rayon
```

```sh
not this block
```
"""


def census(rows, result="test result: ok. 1 passed; 0 failed"):
    body = "".join(f"c {r}\\n" for r in rows) + (result + "\\n" if result else "")
    return f"printf '{body}'"


QUIET = "Processes: 1\n\nCOMMAND %CPU\nidle 0.0\nProcesses: 1\n\nCOMMAND %CPU\nWindowServer 9.0\n"
BUSY = QUIET.replace("WindowServer 9.0", "rustc 300.0")
TOP = "top -l 1 -n 0 >/dev/null; "


class Block(unittest.TestCase):
    def test_reads_the_first_sh_block_under_the_heading(self):
        lines = gate.gate_lines(SAMPLE)
        self.assertEqual([l.number for l in lines], [1, 2, 3])
        self.assertEqual([l.text_only for l in lines], [True, False, True])
        self.assertEqual(lines[2].out, "target/t.txt")
        self.assertIsNone(lines[0].out)

    def test_refuses_a_continued_line_an_empty_block_and_no_heading(self):
        for text in (
            SAMPLE.replace("cargo test --workspace ", "cargo test \\\n  --workspace "),
            "### 관문\n\n```sh\n# only a comment\n```\n",
            "### Gate\n\n```sh\ncargo fmt\n```\n",
        ):
            with self.assertRaises(ValueError, msg=text):
                gate.gate_lines(text)

    def test_the_overview_block_holds_its_anchors(self):
        lines = gate.gate_lines((ROOT / "docs" / "overview.md").read_text(encoding="utf-8"))
        self.assertTrue(lines[0].text.startswith("cargo fmt --all -- --check"))
        tops = [l for l in lines if l.is_top]
        self.assertEqual(len(tops), 1)
        after = lines[tops[0].number]
        self.assertIn("--release --test perf", after.text)
        self.assertEqual(sorted(l.census_kind for l in lines if l.census_kind), ["debug", "release", "serial"])
        self.assertTrue(any(l.is_serial_tree for l in lines))
        self.assertTrue(any(l.text.startswith("cargo build --release -p nacre-ops") for l in lines))
        self.assertTrue(any(l.text.startswith("cargo check -p nacre --no-default-features --target wasm32-unknown-unknown") for l in lines))
        self.assertTrue(any(l.text.startswith("v=$(sed") and 'cargo "+$v" check -p nacre --lib' in l.text for l in lines))
        self.assertTrue(any(l.text.startswith("python3 -B -m unittest discover -s tools/tests") and l.text_only for l in lines))
        for sibling in ("../nacre-kit", "../nacre-playground/wasm", "../nacre-playground/web"):
            self.assertTrue(any(l.text.startswith(f"(cd {sibling} ") for l in lines), sibling)

    def test_text_selects_marked_lines_and_the_line_after_top_brings_top(self):
        lines = [gate.Line(1, "a   # [글]"), gate.Line(2, "top -l 2 > x"), gate.Line(3, "perf"), gate.Line(4, "b")]
        self.assertEqual([l.number for l in gate.select(lines, text=True)], [1])
        self.assertEqual([l.number for l in gate.select(lines, only={3})], [2, 3])
        self.assertEqual([l.number for l in gate.select(lines, start=4)], [4])


class Run(unittest.TestCase):
    def setUp(self):
        self.root = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.root)
        subprocess.run(["git", "init", "-q"], cwd=self.root, check=True)
        subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@t", "commit", "-q", "--allow-empty", "-m", "i"],
                       cwd=self.root, check=True)
        (self.root / "target").mkdir()
        self.slept = []

    def gate(self, texts):
        lines = [gate.Line(i + 1, t) for i, t in enumerate(texts)]
        g = gate.Gate(self.root, wait=30, wait_limit=60, sleep=self.slept.append, echo=False)
        ok = g.run(lines, lines)
        return ok, g, (g.dir / "summary.txt").read_text(encoding="utf-8")

    def test_exit_codes_outputs_and_summary(self):
        ok, g, summary = self.gate(["echo hello", "exit 3"])
        self.assertFalse(ok)
        self.assertEqual((g.dir / "01.txt").read_text(), "hello\n")
        self.assertIn("01 exit   0", summary)
        self.assertIn("02 exit   3", summary)
        self.assertIn("RED", summary)

    def test_all_green(self):
        ok, _, summary = self.gate(["true", "echo x"])
        self.assertTrue(ok)
        self.assertIn("gate: green", summary)

    def test_a_census_line_that_failed_does_not_read_the_older_file(self):
        (self.root / "target" / "census-debug.txt").write_text("c old\ntest result: ok. 1 passed\n")
        ok, _, summary = self.gate([census(["x"]) + " > target/census-debug.txt; exit 1 # --test census"])
        self.assertFalse(ok)
        self.assertIn("census debug: not checked", summary)

    def test_an_incomplete_census_fails_and_does_not_become_the_baseline(self):
        # Cut short: rows, but no `1 passed`.
        line = census(["x"], result="test result: FAILED. 0 passed; 1 failed") + " > target/census-debug.txt # --test census"
        good = census(["a", "b"]) + " > target/census-debug.txt # --test census"
        self.gate([good])
        ok, g, summary = self.gate([line])
        self.assertFalse(ok)
        self.assertIn("lacks `1 passed` or a c row", summary)
        self.gate([good])
        self.assertEqual(gate.c_rows((g.dir / "prev" / "census-debug.txt").read_text()), ["c a", "c b"])
        ok, _, summary = self.gate([good])
        self.assertTrue(ok)
        self.assertIn("2 c rows; against", summary)
        self.assertIn("0 gone, 0 new", summary)

    def test_serial_and_release_must_equal_debug(self):
        debug = census(["a", "b"]) + " > target/census-debug.txt # --test census"
        serial = census(["a", "b"]) + " > target/census-serial.txt # --test census --no-default-features"
        release = census(["a", "z"]) + " > target/census-release.txt # --test census --release"
        ok, _, summary = self.gate([debug, serial, release])
        self.assertFalse(ok)
        self.assertIn("census serial = debug: yes", summary)
        self.assertIn("census release = debug: NO", summary)

    def test_serial_without_debug_this_run_is_not_checked(self):
        serial = census(["a"]) + " > target/census-serial.txt # --test census --no-default-features"
        ok, _, summary = self.gate([serial])
        self.assertTrue(ok)
        self.assertIn("census serial = debug: not checked", summary)

    def test_tree_line_must_not_name_rayon(self):
        tree = "cargo tree --no-default-features >/dev/null 2>&1; echo '{}' > target/tree.txt"
        ok, _, summary = self.gate([tree.format("rayon v1.10")])
        self.assertFalse(ok)
        self.assertIn("names rayon", summary)
        ok, _, summary = self.gate([tree.format("nacre-ops v0")])
        self.assertTrue(ok)
        self.assertIn("has no rayon", summary)

    def test_a_busy_cpu_blocks_the_perf_line(self):
        (self.root / "busy").write_text(BUSY)
        lines = [gate.Line(1, TOP + "cat busy > target/cpu.txt"), gate.Line(2, "echo perf > target/perf.txt")]
        g = gate.Gate(self.root, wait=30, wait_limit=60, sleep=self.slept.append, echo=False)
        self.assertFalse(g.run(lines, lines))
        self.assertEqual(self.slept, [30, 30])
        self.assertFalse((self.root / "target" / "perf.txt").exists())
        self.assertIn("02 not run: the CPU stayed busy", (g.dir / "summary.txt").read_text())

    def test_a_machine_that_quiets_lets_the_perf_line_run(self):
        (self.root / "busy").write_text(BUSY)
        (self.root / "quiet").write_text(QUIET)
        # The first sample is busy, the rerun after the wait is quiet.
        line = TOP + "if [ -e seen ]; then cat quiet; else touch seen; cat busy; fi > target/cpu.txt"
        lines = [gate.Line(1, line), gate.Line(2, "echo perf > target/perf.txt")]
        g = gate.Gate(self.root, sleep=self.slept.append, echo=False)
        self.assertTrue(g.run(lines, lines))
        self.assertEqual(self.slept, [30])
        self.assertTrue((self.root / "target" / "perf.txt").exists())


if __name__ == "__main__":
    unittest.main()
