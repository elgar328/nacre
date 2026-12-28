import contextlib
import io
import os
import re
import shutil
import subprocess
import tempfile
import unittest
import unittest.mock
from pathlib import Path

import common
import gate
import passed
from tests.test_gate import QUIET

ROOT = Path(__file__).resolve().parent.parent.parent


class Passed(unittest.TestCase):
    def setUp(self):
        self.root = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.root)
        self.git("init", "-q")
        (self.root / ".gitignore").write_text("target/\n")
        (self.root / "a").write_text("one")
        self.git("add", "-A")
        self.git("commit", "-qm", "first")
        (self.root / "target").mkdir()
        self.runs = self.root / "target" / "runs"

    def git(self, *args):
        subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@t", *args], cwd=self.root,
                       check=True, capture_output=True)

    def count(self, command="true"):
        """How often the command has run after one more ask."""
        with contextlib.redirect_stdout(io.StringIO()):
            self.code = passed.run(self.root, "line", f"echo x >> target/runs; {command}")
        return len(self.runs.read_text().splitlines())

    def test_the_same_content_is_not_run_again(self):
        self.assertEqual([self.count(), self.count()], [1, 1])
        self.assertEqual(self.code, 0)
        self.assertFalse(passed.has(self.root, passed.staged_tree(self.root), "another line"))

    def test_any_difference_runs(self):
        self.count()
        (self.root / "a").write_text("two")
        self.git("add", "-A")
        self.assertEqual(self.count(), 2)
        # A file the commit leaves out: what ran had it, what is committed has not.
        (self.root / "b").write_text("untracked")
        (self.root / "a").write_text("three")
        self.git("add", "a")
        self.assertEqual([self.count(), self.count()], [3, 4])

    def test_a_failure_and_an_edit_under_way_are_not_recorded(self):
        self.count("exit 3")
        self.assertEqual(self.code, 3)
        self.count("echo y > a")
        self.git("checkout", "a")
        self.assertEqual(self.count(), 3)

    def test_a_gate_line_is_recorded_without_its_comment(self):
        lines = [gate.Line(1, "true   # [글]"), gate.Line(2, "false")]
        gate.Gate(self.root, echo=False).run(lines, lines)
        tree = passed.staged_tree(self.root)
        self.assertTrue(passed.has(self.root, tree, "true"))
        self.assertFalse(passed.has(self.root, tree, "false"))

    def test_every_line_the_hook_asks_for_is_a_gate_line(self):
        hook = (ROOT / ".cargo-husky" / "hooks" / "pre-commit").read_text(encoding="utf-8")
        asked = re.findall(r"^(?:check|doc=)\s*'([^']+)'", hook, re.M)
        lines = gate.gate_lines((ROOT / "docs" / "overview.md").read_text(encoding="utf-8"))
        self.assertEqual(len(asked), len(re.findall(r"^check ", hook, re.M)))
        self.assertEqual(len(asked), 4)
        self.assertLessEqual(set(asked), {l.command for l in lines})

    def test_a_commit_asks_with_the_tree_git_hands_its_hook(self):
        hook = self.root / ".git" / "hooks" / "pre-commit"
        hook.parent.mkdir(exist_ok=True)
        hook.write_text(f"#!/bin/sh\nset -e\npython3 -B '{ROOT}/tools/passed.py' line 'echo x >> target/runs'\n")
        hook.chmod(0o755)

        def commit(*args):
            self.git("commit", "-q", *args)
            return len(self.runs.read_text().splitlines())

        (self.root / "a").write_text("two")
        self.assertEqual(commit("-am", "second"), 1)
        self.assertEqual(commit("--amend", "-m", "reworded"), 1)
        (self.root / "a").write_text("three")
        (self.root / "b").write_text("b")
        self.git("add", "b")
        self.assertEqual(commit("-m", "b alone, a left out"), 2)
        # What ran held both files; a commit of both is that content, one of `b` alone was not.
        self.assertEqual(commit("-m", "a by its path", "a"), 2)


class Calm(unittest.TestCase):
    def test_the_numbers_follow_the_cores(self):
        for cores, numbers in ((1, (1, 1, 1)), (4, (1, 1, 1)), (8, (4, 3, 3)), (14, (10, 8, 8))):
            argv, env = common.calm("true", env={}, cores=cores)
            asked = ("CARGO_BUILD_JOBS", "RUST_TEST_THREADS", "RAYON_NUM_THREADS")
            self.assertEqual(tuple(int(env[k]) for k in asked), numbers, cores)
        self.assertEqual(common.calm("true", env={}, cores=14, pool=False)[1]["RUST_TEST_THREADS"], "10")
        self.assertEqual([gate.Line(1, l).has_pool for l in ("cargo test -p a --no-default-features", "cargo test")],
                         [False, True])
        self.assertEqual(argv, ["nice", "-n", "10", "/bin/sh", "-c", "true"])
        self.assertEqual(common.calm(["a", "b"], env={"RUST_TEST_THREADS": "1"})[0][3:], ["a", "b"])
        self.assertEqual(common.calm("a", env={"RUST_TEST_THREADS": "1"})[1]["RUST_TEST_THREADS"], "1")

    def test_only_the_line_after_top_runs_on_the_whole_machine(self):
        root = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, root)
        for args in (["init", "-q"], ["-c", "user.name=t", "-c", "user.email=t@t", "commit", "-q", "--allow-empty", "-m", "i"]):
            subprocess.run(["git", *args], cwd=root, check=True)
        (root / "target").mkdir()
        show = 'echo $(ps -o nice= -p $$) "${RAYON_NUM_THREADS:-all}"'
        (root / "quiet").write_text(QUIET)
        top = "top -l 1 -n 0 >/dev/null; cat quiet > target/top.txt"
        lines = [gate.Line(1, show), gate.Line(2, top), gate.Line(3, show)]
        g = gate.Gate(root, echo=False)
        with unittest.mock.patch.dict(os.environ):
            os.environ.pop("RAYON_NUM_THREADS", None)
            self.assertTrue(g.run(lines, lines))
        own = os.nice(0)
        first, last = ((g.dir / f"{n}.txt").read_text().split() for n in ("01", "03"))
        self.assertEqual(last, [str(own), "all"])
        self.assertEqual(first[0], str(min(own + 10, 20)))
        self.assertNotEqual(first[1], "all")


if __name__ == "__main__":
    unittest.main()
