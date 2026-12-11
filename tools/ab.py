#!/usr/bin/env python3
"""A/B the kernel's cost: the same test binaries built from a base commit and from the working tree,
run directly and counted in instructions retired.

What it measures is what overview's A/B paragraph names: the serial release build's instruction
count (`/usr/bin/time -l` on the test binary itself -- around `cargo` it counts cargo), with the
wall clock as a rough check. The tests are the perf binary's two (`measure_boolean_wall_clock`,
and `measure_long_decimal_boxes`, the fixture for the exact roads) and the census
(`measure_census`, which crosses every road the gate's census does).

1. It prints the base's hash and subject, `git diff --stat <base> -- crates` (empty: the same code,
   said out loud) and whether the working tree is dirty, so a wrong base shows before any count.
2. The base is checked out at `target/ab/base` (a detached worktree, removed at the end, signals
   included) and built into its own `target/ab/base-target`: a shared target dir bakes one tree's
   path into the other's `env!`.
3. Both sides build with `--message-format=json`; the binaries are the paths cargo reports.
4. The sides alternate, a CPU check before each run. A run counts only if it exited 0, printed
   `test result: ok. 1 passed` and, from the test that prints it, `mode=serial`.
5. The table: each run's count, the median per side, the spread one binary shows against itself
   (unknown with one run -- `--runs 3` measures it), and the median's change.

Usage, from anywhere in the repository; the base's first build is minutes, so in the background:
    python3 tools/ab.py --base HEAD~1 [--runs N]
"""
import argparse
import json
import os
import re
import shutil
import statistics
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402

BUILD = ["cargo", "test", "-p", "nacre-ops", "--release", "--no-default-features",
         "--test", "perf", "--test", "census", "--no-run", "--message-format=json"]
TESTS = (("perf", "measure_boolean_wall_clock"), ("perf", "measure_long_decimal_boxes"),
         ("census", "measure_census"))
TOP = ["top", "-l", "2", "-n", "5", "-o", "cpu", "-s", "1", "-stats", "command,cpu"]
INSTRUCTIONS = re.compile(r"^\s*(\d+)\s+instructions retired", re.M)
REAL = re.compile(r"^\s*([\d.]+) real", re.M)
# The test that prints the build's mode; the perf binary's other test runs in the same binary.
MODE_LINE = "measure_boolean_wall_clock"


def executables(cargo_json):
    """`{test target name: binary path}` from cargo's JSON messages."""
    out = {}
    for line in cargo_json.splitlines():
        if not line.startswith("{"):
            continue
        msg = json.loads(line)
        if msg.get("reason") != "compiler-artifact" or not msg.get("executable"):
            continue
        if "test" in msg["target"]["kind"]:
            out[msg["target"]["name"]] = msg["executable"]
    return out


def read_run(text, code, test):
    """`(instructions, real seconds, None)` for a run that counts, else `(None, None, why)`."""
    if code != 0:
        return None, None, f"exit {code}"
    if "test result: ok. 1 passed" not in text:
        return None, None, "not `1 passed`"
    if test == MODE_LINE and "mode=serial" not in text:
        return None, None, "no `mode=serial` line: not the serial build"
    ins, real = INSTRUCTIONS.search(text), REAL.search(text)
    if not ins or not real:
        return None, None, "no `time -l` counts"
    return int(ins.group(1)), float(real.group(1)), None


def summary(base, new):
    """Per side median and spread (%; None from one run), and the medians' change (%)."""
    def side(xs):
        med = statistics.median(xs)
        return med, (100.0 * (max(xs) - min(xs)) / med if len(xs) > 1 else None)
    (bm, bs), (nm, ns) = side(base), side(new)
    change = 100.0 * (nm - bm) / bm
    spreads = [s for s in (bs, ns) if s is not None]
    inside = None if len(spreads) < 2 else abs(change) <= max(spreads)
    return {"base": bm, "new": nm, "base_spread": bs, "new_spread": ns, "change": change, "inside": inside}


def pct(x):
    return "unknown" if x is None else f"{x:.3f}%"


class AB:
    def __init__(self, root, base, runs):
        self.root, self.base, self.runs = root, base, runs
        self.dir = root / "target" / "ab"
        self.tree = self.dir / "base"

    def say(self, message):
        print(message, flush=True)
        with open(self.dir / "report.txt", "a", encoding="utf-8") as f:
            f.write(message + "\n")

    def drop_tree(self):
        listed = common.git(self.root, "worktree", "list", "--porcelain")
        if f"worktree {self.tree}\n" in listed or self.tree.exists():
            subprocess.run(["git", "worktree", "remove", "--force", str(self.tree)], cwd=self.root,
                           capture_output=True)
            if self.tree.exists():
                shutil.rmtree(self.tree)
        common.git(self.root, "worktree", "prune")

    def build(self, side, tree, env):
        out = self.dir / f"build-{side}.txt"
        code = common.run_logged(BUILD, tree, out, env=env)
        if code != 0:
            raise RuntimeError(f"the {side} build failed (exit {code}); see {out}")
        exes = executables(out.read_text(encoding="utf-8", errors="replace"))
        missing = [b for b in ("perf", "census") if b not in exes]
        if missing:
            raise RuntimeError(f"the {side} build reported no binary for {', '.join(missing)}; see {out}")
        return exes

    def run(self):
        self.dir.mkdir(parents=True, exist_ok=True)
        (self.dir / "report.txt").write_text("", encoding="utf-8")
        rev = common.git(self.root, "rev-parse", "--verify", f"{self.base}^{{commit}}").strip()
        self.say("base: " + common.git(self.root, "log", "-1", "--format=%h %s", rev).strip())
        self.say("new:  the working tree at " + common.git(self.root, "log", "-1", "--format=%h %s").strip()
                 + (" (dirty)" if common.git(self.root, "status", "--porcelain", "--untracked-files=no") else ""))
        stat = common.git(self.root, "diff", "--stat", rev, "--", "crates").rstrip()
        self.say(stat if stat else "WARNING: no difference under crates/ -- both sides are the same code")
        self.drop_tree()
        try:
            common.git(self.root, "worktree", "add", "--detach", str(self.tree), rev)
            env = dict(os.environ, CARGO_TARGET_DIR=str(self.dir / "base-target"))
            sides = {"base": (self.tree, self.build("base", self.tree, env)),
                     "new": (self.root, self.build("new", self.root, None))}
            counts = {(s, t): [] for s in sides for _, t in TESTS}
            reals = {(s, t): [] for s in sides for _, t in TESTS}
            for i in range(self.runs):
                order = ("base", "new") if i % 2 == 0 else ("new", "base")
                for binary, test in TESTS:
                    for side in order:
                        tree, exes = sides[side]
                        busy = self.cpu()
                        out = self.dir / f"{side}-{test}-{i + 1}.txt"
                        code = common.run_logged(["/usr/bin/time", "-l", exes[binary], test, "--ignored", "--exact",
                                                  "--test-threads=1", "--nocapture"],
                                                 tree / "crates" / "nacre-ops", out)
                        ins, real, why = read_run(out.read_text(encoding="utf-8", errors="replace"), code, test)
                        note = f"  CPU busy: {busy}" if busy else ""
                        if why:
                            self.say(f"run {i + 1} {side:4} {test}: does not count -- {why} ({out}){note}")
                            continue
                        counts[side, test].append(ins)
                        reals[side, test].append(real)
                        self.say(f"run {i + 1} {side:4} {test}: {ins:,} instructions, {real:.2f}s{note}")
            return self.table(counts, reals)
        finally:
            self.drop_tree()

    def cpu(self):
        out = subprocess.run(TOP, capture_output=True, text=True).stdout
        try:
            return ", ".join(f"{n} {p}%" for n, p in common.cpu_check(out))
        except ValueError as e:
            return f"unread ({e})"

    def table(self, counts, reals):
        ok = True
        self.say("")
        for _, test in TESTS:
            b, n = counts["base", test], counts["new", test]
            if not b or not n:
                missing = " and ".join(side for side, c in (("base", b), ("new", n)) if not c)
                self.say(f"{test}: no count on {missing} -- nothing to compare")
                ok = False
                continue
            s = summary(b, n)
            inside = {None: "", True: "  inside the spread", False: "  OUTSIDE the spread"}[s["inside"]]
            self.say(f"{test}\n  base {s['base']:,.0f} (spread {pct(s['base_spread'])})"
                     f"   new {s['new']:,.0f} (spread {pct(s['new_spread'])})"
                     f"   change {s['change']:+.3f}%{inside}"
                     f"\n  real: base {statistics.median(reals['base', test]):.2f}s"
                     f"   new {statistics.median(reals['new', test]):.2f}s (a rough check)")
        return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--base", required=True, help="the commit to compare the working tree against")
    ap.add_argument("--runs", type=int, default=1)
    args = ap.parse_args()
    if args.runs < 1:
        common.die("ab.py: --runs is at least 1")
    root = Path(common.git(Path.cwd(), "rev-parse", "--show-toplevel").strip())
    common.raise_on_signals()
    try:
        ok = AB(root, args.base, args.runs).run()
    except common.Interrupted as e:
        common.die(f"ab.py: stopped by {e}; the base worktree is removed", 1)
    except (RuntimeError, subprocess.CalledProcessError) as e:
        common.die(f"ab.py: {e}", 1)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
