import os
import shutil
import signal
import subprocess
import sys
import tempfile
import textwrap
import time
import unittest
from pathlib import Path

import common

TOOLS = Path(__file__).resolve().parent.parent


def sample(rows):
    head = "Processes: 1 total\nLoad Avg: 1\n\nCOMMAND          %CPU\n"
    return head + "idle             0.0\n" + head + "".join(f"{n:<16} {c}\n" for n, c in rows)


def wait_for(path, seconds=20):
    end = time.monotonic() + seconds
    while not path.exists():
        if time.monotonic() > end:
            raise AssertionError(f"{path} never appeared")
        time.sleep(0.05)


class CpuCheck(unittest.TestCase):
    def test_a_quiet_second_sample_is_empty(self):
        self.assertEqual(common.cpu_check(sample([("WindowServer", "12.6"), ("top", "8.8")])), [])

    def test_a_process_over_one_core_is_busy(self):
        self.assertEqual(common.cpu_check(sample([("rustc", "350.1"), ("kernel_task", "9.4")])), [("rustc", 350.1)])

    def test_a_cut_name_with_spaces_keeps_its_percent(self):
        self.assertEqual(common.cpu_check(sample([("Google Chrome He", "140.0")])), [("Google Chrome He", 140.0)])

    def test_top_itself_is_not_another_process(self):
        self.assertEqual(common.cpu_check(sample([("top", "120.0")])), [])

    def test_only_the_second_sample_is_read(self):
        busy_first = "Processes: 1\n\nCOMMAND %CPU\nrustc 400.0\n" + "Processes: 1\n\nCOMMAND %CPU\nidle 0.0\n"
        self.assertEqual(common.cpu_check(busy_first), [])

    def test_an_unreadable_sample_raises(self):
        for text in ("", "Processes: 1\n\nCOMMAND %CPU\nidle 0.0\n", sample([]), sample([("x", "lots")])):
            with self.assertRaises(ValueError, msg=repr(text)):
                common.cpu_check(text)


class Signals(unittest.TestCase):
    def setUp(self):
        self.dir = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.dir)

    def test_sigterm_ends_the_child_group_and_runs_the_cleanup(self):
        script = textwrap.dedent(f"""
            import sys; sys.path.insert(0, {str(TOOLS)!r})
            import common
            from pathlib import Path
            d = Path({str(self.dir)!r})
            common.raise_on_signals()
            try:
                common.run_logged("echo $$ > pid; touch started; sleep 30", d, d / "out.txt")
            except common.Interrupted as e:
                (d / "cleaned").write_text(str(e))
                sys.exit(1)
        """)
        proc = subprocess.Popen([sys.executable, "-B", "-c", script])
        wait_for(self.dir / "started")
        proc.send_signal(signal.SIGTERM)
        self.assertEqual(proc.wait(timeout=20), 1)
        self.assertEqual((self.dir / "cleaned").read_text(), "SIGTERM")
        pid = int((self.dir / "pid").read_text())
        with self.assertRaises(ProcessLookupError):
            os.kill(pid, 0)

    def test_run_logged_returns_the_exit_code_and_keeps_both_streams(self):
        code = common.run_logged("echo out; echo err >&2; exit 3", self.dir, self.dir / "o.txt")
        self.assertEqual(code, 3)
        self.assertEqual(sorted((self.dir / "o.txt").read_text().split()), ["err", "out"])


if __name__ == "__main__":
    unittest.main()
