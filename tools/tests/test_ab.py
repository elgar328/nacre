import contextlib
import io
import json
import shutil
import tempfile
import unittest
from pathlib import Path

import ab


def artifact(name, kind, exe):
    return json.dumps({"reason": "compiler-artifact", "target": {"name": name, "kind": kind}, "executable": exe})


TIME = """
running 1 test
== nacre boolean wall clock ==  mode=serial  cores=14
test measure_boolean_wall_clock ... ok

test result: ok. 1 passed; 0 failed; 0 ignored; 0 measured; 2 filtered out; finished in 7.60s

        8.12 real         7.90 user         0.10 sys
           342562011234  instructions retired
"""


class Executables(unittest.TestCase):
    def test_picks_test_binaries_by_target_name(self):
        text = "\n".join([
            "   Compiling nacre-ops v0.1.0",
            artifact("nacre_ops", ["lib"], None),
            artifact("perf", ["test"], "/t/release/deps/perf-1"),
            artifact("census", ["test"], "/t/release/deps/census-2"),
            # A binary target of the same name is built too, and is not the test.
            artifact("perf", ["bin"], "/t/release/perf"),
            json.dumps({"reason": "build-finished", "success": True}),
        ])
        self.assertEqual(ab.executables(text), {"perf": "/t/release/deps/perf-1", "census": "/t/release/deps/census-2"})


class ReadRun(unittest.TestCase):
    def test_a_run_that_counts(self):
        self.assertEqual(ab.read_run(TIME, 0, "measure_boolean_wall_clock"), (342562011234, 8.12, None))

    def test_runs_that_do_not_count(self):
        cases = [
            (TIME, 101, "measure_census", "exit 101"),
            (TIME.replace("1 passed", "0 passed"), 0, "measure_census", "not `1 passed`"),
            (TIME.replace("mode=serial", "mode=parallel"), 0, "measure_boolean_wall_clock", "mode=serial"),
            (TIME.replace("instructions retired", "cycles"), 0, "measure_census", "time -l"),
        ]
        for text, code, binary, why in cases:
            got = ab.read_run(text, code, binary)
            self.assertEqual(got[:2], (None, None), why)
            self.assertIn(why, got[2])

    def test_only_the_test_that_prints_the_mode_is_asked_for_it(self):
        no_mode = TIME.replace("mode=serial", "")
        for test in ("measure_long_decimal_boxes", "measure_census"):
            self.assertEqual(ab.read_run(no_mode, 0, test)[0], 342562011234, test)
        self.assertIsNone(ab.read_run(no_mode, 0, "measure_boolean_wall_clock")[0])


class Summary(unittest.TestCase):
    def test_one_run_has_no_spread_and_no_judgement(self):
        s = ab.summary([1000], [1010])
        self.assertIsNone(s["base_spread"])
        self.assertIsNone(s["inside"])
        self.assertAlmostEqual(s["change"], 1.0)

    def test_three_runs_judge_the_change_against_the_spread(self):
        s = ab.summary([1000, 1002, 1001], [1001, 1003, 1002])
        self.assertAlmostEqual(s["base_spread"], 100 * 2 / 1001)
        self.assertTrue(s["inside"])
        s = ab.summary([1000, 1002, 1001], [1100, 1101, 1102])
        self.assertFalse(s["inside"])
        self.assertAlmostEqual(s["change"], 100 * 100 / 1001)


class Table(unittest.TestCase):
    def test_a_test_with_no_count_names_each_side_without_one(self):
        root = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, root)
        (root / "target" / "ab").mkdir(parents=True)
        counts = {(side, t): [] for side in ("base", "new") for _, t in ab.TESTS}
        first, second = ab.TESTS[0][1], ab.TESTS[1][1]
        counts["new", first] = [1]
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertFalse(ab.AB(root, "x", 1).table(counts, counts))
        report = (root / "target" / "ab" / "report.txt").read_text()
        self.assertIn(f"{first}: no count on base --", report)
        self.assertIn(f"{second}: no count on base and new --", report)


if __name__ == "__main__":
    unittest.main()
