import json
import os
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path

import plant

TOOLS = Path(__file__).resolve().parent.parent

# A stand-in for cargo: what it prints depends on the mode and on whether the plant is in.
FAKE = r'''
import os, sys, time
from pathlib import Path
mode = sys.argv[1]
planted = "false" in Path("crates/demo/src/lib.rs").read_text()
built = "   Compiling demo v0.1.0 (/x/crates/demo)"
def suite(*tests):
    print(built)
    print("     Running tests/a.rs (target/debug/deps/a-1)")
    for name, red in tests:
        print(f"test {name} ... {'FAILED' if red else 'ok'}")
    failed = sum(1 for _, r in tests if r)
    print(f"test result: {'FAILED' if failed else 'ok'}. {len(tests) - failed} passed; {failed} failed; 0 ignored")
if mode == "cargo":
    suite(("guard_holds", planted), ("other", False))
elif mode == "nocompile":
    print("error[E0425]: cannot find value `x`\nerror: could not compile `demo` (lib) due to 1 previous error")
elif mode == "doctest":
    print(built)
    print("   Doc-tests demo")
    print(f"test crates/demo/src/lib.rs - guard (line 1) ... {'FAILED' if planted else 'ok'}")
    print("---- crates/demo/src/lib.rs - guard (line 1) stdout ----\nerror[E0425]: cannot find value `y`")
    print(f"test result: FAILED. 0 passed; 1 failed; 0 ignored")
    print("error: 2 targets failed:")
elif mode == "zero":
    print(built)
    print("test result: ok. 0 passed; 0 failed; 0 ignored")
elif mode == "ignored":
    print(built)
    print("test guard_holds ... ignored, slow")
    print("test other ... ok")
    print("test result: ok. 1 passed; 0 failed; 1 ignored")
elif mode == "nobuild":
    print("     Running tests/a.rs (target/debug/deps/a-1)")
    print(f"test guard_holds ... {'FAILED' if planted else 'ok'}")
    print("test result: ok. 1 passed; 0 failed")
elif mode == "ambiguous":
    suite(("guard_holds", planted))
    print("     Running tests/b.rs (target/debug/deps/b-1)")
    print("test guard_holds ... ok")
    print("test result: ok. 1 passed; 0 failed")
elif mode == "unittest":
    data_planted = "planted" in Path("data.txt").read_text()
    print("test_guard (tests.test_x.T.test_guard)")
    print(f"What the guard does ... {'FAIL' if data_planted else 'ok'}")
    print("test_other (tests.test_x.T.test_other) ... ok")
    print("-" * 70)
    print("Ran 2 tests in 0.1s")
elif mode == "rustdoc":
    # A rustdoc build names the crates it rebuilt `Documenting` and `Checking`, not `Compiling`.
    print("    Checking demo v0.1.0 (/x/crates/demo)" if sys.argv[2:] == ["dep"] else "   Documenting demo v0.1.0 (/x/crates/demo)")
    print(f"test_guard (tests.test_x.T.test_guard) ... {'FAIL' if planted else 'ok'}")
    print("-" * 70)
    print("Ran 1 test in 0.1s")
elif mode == "unittest39":
    # Python 3.9 and 3.10 name only the class in the parentheses.
    data_planted = "planted" in Path("data.txt").read_text()
    print("test_guard (tests.test_x.T)")
    print(f"What the guard does ... {'FAIL' if data_planted else 'ok'}")
    print("test_other (tests.test_x.T) ... ok")
    if data_planted:
        print("=" * 70 + "\nFAIL: test_guard (tests.test_x.T)")
    print("-" * 70)
    print("Ran 2 tests in 0.1s")
elif mode == "writes":
    Path("crates/demo/x.proptest-regressions").write_text("cc 1\n")
    Path("crates/demo/proptest-regressions").mkdir(exist_ok=True)
    Path("crates/demo/proptest-regressions/y.txt").write_text("cc 2\n")
    Path("Cargo.lock").write_text("changed\n")
    suite(("guard_holds", planted))
elif mode == "stray":
    Path("stray.txt").write_text("left behind\n")
    suite(("guard_holds", planted))
elif mode == "moredata":
    Path("data.txt").write_text(Path("data.txt").read_text() + "more\n")
    suite(("guard_holds", planted))
elif mode == "drift":
    p = Path("crates/demo/src/lib.rs")
    p.write_text(p.read_text() + "// someone else's edit\n")
    suite(("guard_holds", planted))
elif mode in ("sleep", "straysleep"):
    if mode == "straysleep":
        Path("stray.txt").write_text("left behind\n")
    Path("target/child.pid").write_text(str(os.getpid()))
    Path("target/started").write_text("")
    time.sleep(60)
'''

LIB = "pub fn guard() -> bool { true }\n"


def spec(mode="cargo", expect=("guard_holds",), file="crates/demo/src/lib.rs", old="true", new="false", name="p"):
    return {"name": name, "edits": [{"file": file, "old": old, "new": new}], "expect": list(expect),
            "command": [sys.executable, "-B", "fake.py", mode]}


def wait_for(path, seconds=20):
    end = time.monotonic() + seconds
    while not path.exists():
        if time.monotonic() > end:
            raise AssertionError(f"{path} never appeared")
        time.sleep(0.05)


class Repo(unittest.TestCase):
    def setUp(self):
        self.root = Path(tempfile.mkdtemp()).resolve()
        self.addCleanup(shutil.rmtree, self.root)
        r = self.root
        (r / "crates/demo/src").mkdir(parents=True)
        (r / "crates/demo/Cargo.toml").write_text('[package]\nname = "demo"\n')
        (r / "crates/demo/src/lib.rs").write_text(LIB)
        (r / "data.txt").write_text("data\n")
        (r / "Cargo.lock").write_text("lock\n")
        (r / "fake.py").write_text(FAKE)
        (r / ".gitignore").write_text("/target\n__pycache__/\n")
        self.git("init", "-q")
        self.git("add", "-A")
        self.git("-c", "user.name=t", "-c", "user.email=t@t", "commit", "-q", "-m", "i")
        (r / "target").mkdir()

    def git(self, *args):
        return subprocess.run(["git", *args], cwd=self.root, check=True, capture_output=True, text=True).stdout

    def plant(self, p):
        return plant.plant(self.root, plant.load_spec(self.write_spec([p]))[0], echo=lambda *_: None)

    def write_spec(self, plants):
        path = self.root / "target" / "spec.json"
        path.write_text(json.dumps(plants))
        return path

    def assertClean(self):
        self.assertEqual(self.git("status", "--porcelain", "--untracked-files=all"), "")
        self.assertEqual(plant.unfinished(self.root), [])

    def main(self, *args, **kw):
        return subprocess.Popen([sys.executable, "-B", str(TOOLS / "plant.py"), *args], cwd=self.root,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, **kw)


class Verdicts(Repo):
    def test_bites(self):
        self.assertEqual(self.plant(spec())[0], "bites")
        self.assertClean()

    def test_misses_and_also(self):
        word, detail = self.plant(spec(expect=["other"]))
        self.assertEqual(word, "misses+also")
        self.assertIn("stayed green: other", detail)
        self.assertIn("also red: guard_holds", detail)
        self.assertClean()

    def test_old_must_occur_once(self):
        for old in ("absent", "u"):  # zero times, and three times ("pub", "guard", "true")
            word, detail = self.plant(spec(old=old))
            self.assertEqual(word, "unmeasured", old)
            self.assertIn("not applied", detail)
            self.assertClean()

    def test_a_compile_failure_is_unmeasured(self):
        self.assertEqual(self.plant(spec("nocompile")), ("unmeasured", "did not compile"))
        self.assertClean()

    def test_a_doctest_failure_body_is_not_a_compile_failure(self):
        word, _ = self.plant(spec("doctest", expect=["crates/demo/src/lib.rs - guard (line 1)"]))
        self.assertEqual(word, "bites")

    def test_zero_tests_is_unmeasured(self):
        self.assertEqual(self.plant(spec("zero")), ("unmeasured", "no test ran"))

    def test_an_ignored_or_absent_expectation_is_unmeasured(self):
        self.assertEqual(self.plant(spec("ignored"))[0], "unmeasured")
        word, detail = self.plant(spec(expect=["no_such_test"]))
        self.assertEqual(word, "unmeasured")
        self.assertIn("did not run: no_such_test", detail)

    def test_an_ambiguous_name_fails(self):
        word, detail = self.plant(spec("ambiguous"))
        self.assertEqual(word, "fail")
        self.assertIn("names 2 tests", detail)

    def test_a_planted_crate_that_was_not_rebuilt_is_unmeasured(self):
        self.assertEqual(self.plant(spec("nobuild")), ("unmeasured", "not rebuilt: demo"))
        # A file under no crate's source is not compiled, so nothing is asked of the build.
        self.assertEqual(self.plant(spec("nobuild", file="data.txt", old="data", new="planted"))[0], "misses")

    def test_a_rustdoc_build_names_its_rebuilt_crates_too(self):
        for arg in ([], ["dep"]):
            s = spec("rustdoc", expect=["test_guard"])
            s["command"] += arg
            word, _ = self.plant(s)
            self.assertEqual(word, "bites", arg)
        self.assertClean()

    def test_a_python_suite_with_a_docstring_line(self):
        p = spec("unittest", expect=["test_guard"], file="data.txt", old="data", new="planted")
        self.assertEqual(self.plant(p)[0], "bites")
        self.assertClean()

    def test_a_python_39_suite_names_each_test(self):
        p = spec("unittest39", expect=["test_guard"], file="data.txt", old="data", new="planted")
        self.assertEqual(self.plant(p), ("bites", "1 expected red, 2 ran"))
        p = spec("unittest39", expect=["test_other"], file="data.txt", old="data", new="planted")
        self.assertEqual(self.plant(p)[0], "misses+also")


class Tree(Repo):
    def test_uncommitted_work_survives(self):
        (self.root / "data.txt").write_text("my work\n")
        (self.root / "crates/demo/src/lib.rs").write_text(LIB + "// my note\n")
        (self.root / "new.txt").write_text("untracked work\n")
        before = self.git("diff", "HEAD")
        self.assertEqual(self.plant(spec())[0], "bites")
        self.assertEqual(self.git("diff", "HEAD"), before)
        self.assertEqual((self.root / "new.txt").read_text(), "untracked work\n")

    def test_written_regressions_and_lock_are_put_back(self):
        self.assertEqual(self.plant(spec("writes"))[0], "bites")
        self.assertEqual((self.root / "Cargo.lock").read_text(), "lock\n")
        self.assertFalse((self.root / "crates/demo/x.proptest-regressions").exists())
        self.assertFalse((self.root / "crates/demo/proptest-regressions").exists())
        self.assertClean()

    def test_a_stray_file_fails_the_plant_and_is_left(self):
        word, detail = self.plant(spec("stray"))
        self.assertEqual(word, "fail")
        self.assertIn("stray.txt", detail)
        self.assertTrue((self.root / "stray.txt").exists())
        self.assertEqual(plant.unfinished(self.root), [])

    def test_more_work_on_a_changed_file_fails_the_plant(self):
        (self.root / "data.txt").write_text("my work\n")
        word, detail = self.plant(spec("moredata"))
        self.assertEqual(word, "fail")
        self.assertIn("already changed before the plant", detail)

    def test_an_edit_during_the_run_is_kept_in_drift(self):
        word, detail = self.plant(spec("drift"))
        self.assertEqual(word, "fail")
        self.assertIn("changed during the run", detail)
        self.assertEqual((self.root / "crates/demo/src/lib.rs").read_text(), LIB)
        drift = self.root / "target/plant/p/drift/crates__demo__src__lib.rs"
        self.assertIn("someone else's edit", drift.read_text())


class Signals(Repo):
    def test_sigterm_restores(self):
        proc = self.main(str(self.write_spec([spec("sleep")])))
        wait_for(self.root / "target/started")
        self.assertIn("false", (self.root / "crates/demo/src/lib.rs").read_text())
        proc.send_signal(signal.SIGTERM)
        out, _ = proc.communicate(timeout=30)
        self.assertEqual(proc.returncode, 1, out)
        self.assertIn("restored", out)
        self.assertClean()
        with self.assertRaises(ProcessLookupError):
            os.kill(int((self.root / "target/child.pid").read_text()), 0)

    def test_sigterm_reports_what_taking_the_plant_out_found(self):
        proc = self.main(str(self.write_spec([spec("straysleep")])))
        wait_for(self.root / "target/started")
        proc.send_signal(signal.SIGTERM)
        out, _ = proc.communicate(timeout=30)
        self.assertEqual(proc.returncode, 1, out)
        self.assertIn("stray.txt", out)
        self.assertEqual(plant.unfinished(self.root), [])

    def test_kill_9_leaves_a_journal_that_blocks_until_restored(self):
        proc = self.main(str(self.write_spec([spec("sleep")])))
        wait_for(self.root / "target/started")
        proc.kill()
        proc.communicate(timeout=30)
        os.kill(int((self.root / "target/child.pid").read_text()), signal.SIGKILL)
        self.assertEqual(plant.unfinished(self.root), ["p"])
        again = self.main(str(self.write_spec([spec()])))
        out, _ = again.communicate(timeout=30)
        self.assertEqual(again.returncode, 2)
        self.assertIn("--restore p", out)
        self.assertIn("false", (self.root / "crates/demo/src/lib.rs").read_text())
        fix = self.main("--restore", "p")
        out, _ = fix.communicate(timeout=30)
        self.assertEqual(fix.returncode, 0, out)
        self.assertClean()


class Spec(Repo):
    def test_refusals(self):
        bad = [
            dict(spec(), command=["cargo", "test", "-q"]),
            dict(spec(), command=["cargo", "test", "--", "--format=terse"]),
            dict(spec(), command=["cargo", "test", "--", "--nocapture"]),
            dict(spec(), command="cargo test -q"),
            dict(spec(), command=[]),
            spec(old="true", new="true"),
            dict(spec(), expect=[]),
            dict(spec(), name="Bad Name"),
        ]
        for p in bad:
            with self.assertRaises(plant.SpecError, msg=p):
                plant.load_spec(self.write_spec([p]))
        with self.assertRaises(plant.SpecError):
            plant.load_spec(self.write_spec([spec(), spec()]))

    def test_main_exits_zero_only_when_every_plant_bites(self):
        proc = self.main(str(self.write_spec([spec(name="a"), spec(name="b", expect=["other"])])))
        out, _ = proc.communicate(timeout=60)
        self.assertEqual(proc.returncode, 1, out)
        self.assertIn("a: bites", out)
        self.assertIn("b: misses+also", out)
        self.assertIn("b: misses+also", (self.root / "target/plant/b/verdict.txt").read_text())
        self.assertClean()


if __name__ == "__main__":
    unittest.main()
