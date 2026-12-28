#!/usr/bin/env python3
"""Run the gate: the first `sh` block under overview's `### 관문` heading, line by line.

The block is the only list. Nothing here copies a gate line: a line added to the block is run, and
a line left out of the block is not, so no copy can fall behind it.

Each line runs under `/bin/sh -c` from the repository root; its output (what the line does not
redirect itself) goes to `target/gate/NN.txt`, and its exit code and seconds go to
`target/gate/summary.txt`, written line by line so a run cut short still leaves what it did. What
the block asks a person to read after a line is read here:

* after the `top` line, the CPU check (`common.cpu_check`): a busy machine is waited out, 30 seconds
  at a time for up to ten minutes, rerunning the `top` line; still busy, the line after it (release
  perf) is not run and fails as busy. Selecting that line selects the `top` line too.
* the census lines (`--test census` redirected to a file): before one runs, its last file moves to
  `target/gate/prev/` -- only a complete one (`1 passed`, a `c` row), so a cut-short run does not
  become the next baseline. After the run each file written this run must be complete; serial and
  release `c` rows must equal debug's; and the rows that changed against `prev/` are counted, with
  the commit and diff each was made from.
* the `cargo tree` line of the serial build: its file must not name `rayon`.
Every line but release perf runs on part of the machine (`common.calm`), and one that passed is
written down for the commit hook, which does not run it again on the same content (`passed.py`).
A check whose line did not run, or did not exit 0, in this call says so -- it reads no older file.

Usage, from anywhere in the repository; a whole gate is minutes (the two suites most of it), so
run it in the background:
    python3 tools/gate.py            # every line
    python3 tools/gate.py --text     # the lines marked [글]: what a change to prose alone reruns
    python3 tools/gate.py --only 3,5 --from 9 --list
Exit 0 when every selected line and every check passed.
"""
import argparse
import hashlib
import re
import shutil
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402
import passed  # noqa: E402

TEXT_MARK = re.compile(r"\s#\s*\[글\]")
REDIRECT = re.compile(r"(?<![0-9&])>\s*(\S+)")


class Line:
    def __init__(self, number, text):
        self.number = number
        self.text = text
        self.command = text.split(" #", 1)[0].rstrip()
        self.text_only = bool(TEXT_MARK.search(text))
        targets = REDIRECT.findall(self.command)
        self.out = targets[-1] if targets else None

    @property
    def is_top(self):
        return self.text.startswith("top ")

    @property
    def census_kind(self):
        if "--test census" not in self.text or not self.out:
            return None
        if "--release" in self.text:
            return "release"
        if "--no-default-features" in self.text:
            return "serial"
        return "debug"

    @property
    def has_pool(self):
        return "--no-default-features" not in self.command

    @property
    def is_serial_tree(self):
        return self.text.startswith("cargo tree") and "--no-default-features" in self.text and self.out


def gate_lines(overview_text):
    """The commands of the first `sh` block after the `### 관문` heading."""
    lines = overview_text.splitlines()
    try:
        head = next(i for i, l in enumerate(lines) if l.startswith("### 관문"))
        start = next(i for i in range(head + 1, len(lines)) if lines[i].strip() == "```sh")
        end = next(i for i in range(start + 1, len(lines)) if lines[i].strip() == "```")
    except StopIteration:
        raise ValueError("no ```sh block under a `### 관문` heading") from None
    out = []
    for raw in lines[start + 1:end]:
        text = raw.strip()
        if not text or text.startswith("#"):
            continue
        line = Line(len(out) + 1, text)
        if line.command.endswith("\\"):
            raise ValueError(f"a gate line continues onto the next, which this runner reads as two: {text}")
        out.append(line)
    if not out:
        raise ValueError("the gate block has no command")
    return out


def select(lines, text=False, only=None, start=None):
    chosen = [
        l for l in lines
        if (not text or l.text_only)
        and (only is None or l.number in only)
        and (start is None or l.number >= start)
    ]
    # The line after `top` is read against a fresh sample.
    for i, l in enumerate(lines[1:], 1):
        if l in chosen and lines[i - 1].is_top and lines[i - 1] not in chosen:
            chosen.append(lines[i - 1])
    return sorted(chosen, key=lambda l: l.number)


def census_complete(text):
    return "test result: ok. 1 passed" in text and c_rows(text)


def c_rows(text):
    return [l for l in text.splitlines() if l.startswith("c ")]


def tree_stamp(root):
    head = common.git(root, "rev-parse", "--short", "HEAD").strip()
    diff = common.git(root, "diff", "--binary", "HEAD", binary=True)
    return f"{head} clean" if not diff else f"{head} diff {hashlib.sha1(diff).hexdigest()[:10]}"


class Gate:
    def __init__(self, root, out_dir=None, wait=30, wait_limit=600, sleep=time.sleep, echo=True):
        self.root = Path(root)
        self.echo = echo
        self.dir = Path(out_dir) if out_dir else self.root / "target" / "gate"
        self.wait, self.wait_limit, self.sleep = wait, wait_limit, sleep
        self.failed = []
        self.ran_ok = set()

    def log(self, message):
        if self.echo:
            print(message, flush=True)
        with open(self.dir / "summary.txt", "a", encoding="utf-8") as f:
            f.write(message + "\n")

    def run_line(self, line, timed=False):
        """Run one line. A `timed` one, whose seconds are read, has the machine to itself."""
        command, env = (line.text, None) if timed else common.calm(line.text, pool=line.has_pool)
        tree = passed.work_tree(self.root)
        began = time.monotonic()
        code = common.run_logged(command, self.root, self.dir / f"{line.number:02}.txt", env)
        self.log(f"{line.number:02} exit {code:>3} {time.monotonic() - began:7.1f}s  {line.text}")
        if code == 0:
            self.ran_ok.add(line.number)
            if not passed.note(self.root, tree, line.command):
                self.log(f"   {passed.MOVED}")
        else:
            self.failed.append(f"{line.number:02} exit {code}")
        return code

    def rotate_census(self, line):
        path = self.root / line.out
        if not path.exists():
            return
        prev = self.dir / "prev"
        prev.mkdir(exist_ok=True)
        if census_complete(path.read_text(encoding="utf-8", errors="replace")):
            shutil.move(path, prev / path.name)
            stamp = self.dir / f"stamp-{path.name}"
            if stamp.exists():
                shutil.move(stamp, prev / stamp.name)
        else:
            self.log(f"   {line.out} is incomplete: the baseline in {prev} stays")

    def after_top(self, line):
        """Wait out a busy machine. None when the CPU is clear, else why the next line must not run."""
        waited = 0
        while True:
            if line.number not in self.ran_ok:
                return "the top line failed"
            try:
                busy = common.cpu_check((self.root / line.out).read_text(encoding="utf-8", errors="replace"))
            except ValueError as e:
                self.log(f"   CPU check unread: {e}")
                return "the CPU sample was unread"
            if not busy:
                self.log("   CPU check: no other process over one core")
                return None
            self.log(f"   CPU busy: {', '.join(f'{n} {p}%' for n, p in busy)}")
            if waited >= self.wait_limit:
                return "the CPU stayed busy"
            self.sleep(self.wait)
            waited += self.wait
            self.ran_ok.discard(line.number)
            self.run_line(line)

    def run(self, lines, chosen):
        self.dir.mkdir(parents=True, exist_ok=True)
        (self.dir / "summary.txt").write_text("", encoding="utf-8")
        self.log(f"gate at {tree_stamp(self.root)}, {len(chosen)} of {len(lines)} lines")
        blocked = {}
        timed = {l.number + 1 for l in lines if l.is_top}
        for line in chosen:
            if line.number in blocked:
                self.log(f"{line.number:02} not run: {blocked[line.number]}  {line.text}")
                self.failed.append(f"{line.number:02} not run")
                continue
            if line.census_kind:
                self.rotate_census(line)
            self.run_line(line, timed=line.number in timed)
            if line.census_kind and line.number in self.ran_ok:
                (self.dir / f"stamp-{Path(line.out).name}").write_text(tree_stamp(self.root), encoding="utf-8")
            if line.is_top:
                why = self.after_top(line)
                if why:
                    blocked[line.number + 1] = why
                    if line.number in self.ran_ok and all(l.number != line.number + 1 for l in chosen):
                        self.failed.append(f"{line.number:02} {why}")
        self.checks(chosen)
        self.log("gate: " + ("green" if not self.failed else "RED -- " + "; ".join(self.failed)))
        return not self.failed

    def checks(self, chosen):
        census = {}
        for line in chosen:
            ran = line.number in self.ran_ok
            if line.is_serial_tree:
                if not ran:
                    self.log(f"   tree check: not checked, line {line.number:02} did not pass this run")
                elif "rayon" in (self.root / line.out).read_text(encoding="utf-8", errors="replace"):
                    self.log(f"   tree check: {line.out} names rayon")
                    self.failed.append("tree names rayon")
                else:
                    self.log(f"   tree check: {line.out} has no rayon")
            kind = line.census_kind
            if kind is None:
                continue
            if not ran:
                self.log(f"   census {kind}: not checked, line {line.number:02} did not pass this run")
                continue
            path = self.root / line.out
            text = path.read_text(encoding="utf-8", errors="replace")
            if not census_complete(text):
                self.log(f"   census {kind}: {line.out} lacks `1 passed` or a c row")
                self.failed.append(f"census {kind} incomplete")
                continue
            rows = c_rows(text)
            census[kind] = rows
            prev = self.dir / "prev" / path.name
            if prev.exists():
                old = c_rows(prev.read_text(encoding="utf-8", errors="replace"))
                gone, new = sorted(set(old) - set(rows)), sorted(set(rows) - set(old))
                stamp = self.dir / "prev" / f"stamp-{path.name}"
                was = stamp.read_text(encoding="utf-8").strip() if stamp.exists() else "an unstamped run"
                self.log(f"   census {kind}: {len(rows)} c rows; against {was}: {len(gone)} gone, {len(new)} new")
            else:
                self.log(f"   census {kind}: {len(rows)} c rows; no earlier run to compare")
        for kind in ("serial", "release"):
            if kind not in census:
                continue
            if "debug" not in census:
                self.log(f"   census {kind} = debug: not checked, debug did not pass this run")
            elif census[kind] != census["debug"]:
                self.log(f"   census {kind} = debug: NO, the c rows differ")
                self.failed.append(f"census {kind} differs from debug")
            else:
                self.log(f"   census {kind} = debug: yes")


def numbers(text):
    return {int(x) for x in text.split(",") if x}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--text", action="store_true", help="only the lines marked [글]")
    ap.add_argument("--only", type=numbers)
    ap.add_argument("--from", dest="start", type=int)
    ap.add_argument("--list", action="store_true")
    args = ap.parse_args()
    root = Path(common.git(Path(__file__).resolve().parent, "rev-parse", "--show-toplevel").strip())
    try:
        lines = gate_lines((root / "docs" / "overview.md").read_text(encoding="utf-8"))
    except ValueError as e:
        common.die(f"gate.py: {e}")
    chosen = select(lines, args.text, args.only, args.start)
    if args.list:
        for l in lines:
            print(f"{'*' if l in chosen else ' '} {l.number:02} {'[글]' if l.text_only else '    '} {l.text}")
        return
    if not chosen:
        common.die("gate.py: no line selected")
    common.raise_on_signals()
    try:
        ok = Gate(root).run(lines, chosen)
    except common.Interrupted as e:
        print(f"gate.py: stopped by {e}", file=sys.stderr)
        sys.exit(1)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
