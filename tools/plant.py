#!/usr/bin/env python3
"""Plant a violation, run the tests, read what went red, and put the tree back.

A plant is read only when four things are shown: it went in, it was measured, which tests went red,
and the tree came back. By hand each fails without a word: a substitution that matches nothing, a
build that fails so no test runs, a run of zero tests, an expected test that never ran read as one
that stayed green, a `git checkout` that takes uncommitted work with the plant.

The spec is a JSON file (write it with an editor, not a shell quote):
    [{"name": "drop-the-guard",
      "edits": [{"file": "crates/x/src/a.rs", "old": "if bad {", "new": "if false {"}],
      "expect": ["the_guard_refuses_bad"],
      "command": ["cargo", "test", "-p", "x"]}]
`old` must occur exactly once in its file. `command` defaults to `cargo test --workspace
--no-fail-fast`; it runs from the repository root with stderr in the same file, and must print one
line per test (no `-q`, `--format` or `--nocapture`; a Python suite runs with `-v`). An expected
name matches a test's full name or its last `::`- or `.`-separated part, and must match one test.

Per plant, `target/plant/<name>/` holds the journal (while the plant is in), the run's output and
the verdict:
    bites            every expected test went red, and nothing else did
    misses / also    expected tests that stayed green / other tests that went red
    unmeasured       not applied, did not compile, the planted crate was not rebuilt, no test ran,
                     or an expected test did not run (or was ignored)
Before writing, the journal holds each file's bytes as found and as planted, and a snapshot of the
proptest regression files and `Cargo.lock`, which a run may write. On the way back a file that no
longer holds the planted bytes -- someone edited it meanwhile -- is kept in `drift/` before the
original is written, and the plant fails; then the diff and the untracked list must equal the
snapshot's, or the plant fails naming the paths. A signal (a timed-out call) restores first; a
`kill -9` leaves the journal, and the next run refuses until `--restore <name>` has put it back.

Usage, from anywhere in the repository; a workspace run is minutes, so in the background:
    python3 tools/plant.py SPEC.json
    python3 tools/plant.py --restore NAME
Exit 0 only when every plant bites and came back clean.
"""
import argparse
import json
import os
import re
import shutil
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402

DEFAULT = ["cargo", "test", "--workspace", "--no-fail-fast"]
BAD_FLAGS = ("-q", "--quiet", "--format", "--nocapture")
NAME = re.compile(r"[a-z0-9][a-z0-9-]*")
SKIP_DIRS = {".git", "target", "node_modules"}

CARGO_TEST = re.compile(r"^test (.+?) \.\.\. (ok|FAILED|ignored)\b", re.M)
CARGO_TOTAL = re.compile(r"^test result: \w+\. (\d+) passed; (\d+) failed", re.M)
COMPILE_FAILED = re.compile(r"^error: could not compile", re.M)
# A test build names the crates it rebuilt `Compiling`; a rustdoc build, `Documenting` and `Checking`.
COMPILING = re.compile(r"^\s*(?:Compiling|Documenting|Checking) (\S+) v", re.M)
UNIT_HEAD = re.compile(r"^(\w+) \(([\w.]+)\)(.*)$")
UNIT_STATUS = re.compile(r"\.\.\. (ok|FAIL|ERROR|skipped|expected failure|unexpected success)")
UNIT_TOTAL = re.compile(r"^Ran (\d+) tests?\b", re.M)
UNIT_RED = re.compile(r"^(?:FAIL|ERROR): (\w+) \(([\w.]+)\)", re.M)


class SpecError(Exception):
    pass


def unit_name(method, where):
    """A unittest test's full name: 3.11 on prints `(mod.Cls.method)`, 3.9 and 3.10 `(mod.Cls)`."""
    return where if where.endswith("." + method) else f"{where}.{method}"


def load_spec(path):
    try:
        plants = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError) as e:
        raise SpecError(f"cannot read the spec: {e}") from None
    if not isinstance(plants, list) or not plants:
        raise SpecError("the spec is a non-empty list of plants")
    names = set()
    for p in plants:
        name = p.get("name", "")
        if not NAME.fullmatch(name) or name in names:
            raise SpecError(f"a plant needs a distinct name of [a-z0-9-]: {name!r}")
        names.add(name)
        if not p.get("edits") or not p.get("expect"):
            raise SpecError(f"{name}: needs edits and expect")
        for e in p["edits"]:
            if not all(isinstance(e.get(k), str) for k in ("file", "old", "new")):
                raise SpecError(f"{name}: an edit needs file, old and new")
            if e["old"] == e["new"]:
                raise SpecError(f"{name}: an edit whose new equals its old plants nothing")
        cmd = p.setdefault("command", DEFAULT)
        if not isinstance(cmd, list) or not cmd or not all(isinstance(a, str) for a in cmd):
            raise SpecError(f"{name}: command is a non-empty list of strings")
        bad = [a for a in p["command"] if a in BAD_FLAGS or a.startswith("--format")]
        if bad:
            raise SpecError(f"{name}: {' '.join(bad)} changes the per-test lines this reads")
    return plants


# ---- reading a run ----

class Run:
    """What a run's output says: per test `(binary, name, status)`, how many ran, and why not."""

    def __init__(self, text, planted_crates=()):
        self.records, self.total, self.unmeasured = [], 0, None
        if COMPILE_FAILED.search(text):
            self.unmeasured = "did not compile"
            return
        built = set(COMPILING.findall(text))
        missing = sorted(c for c in planted_crates if c not in built)
        if missing:
            self.unmeasured = f"not rebuilt: {', '.join(missing)}"
            return
        self.read_cargo(text)
        self.read_unittest(text)
        if self.total == 0:
            self.unmeasured = "no test ran"
        elif not self.records:
            self.unmeasured = "no per-test lines (a Python suite needs -v)"

    def read_cargo(self, text):
        binary = ""
        for line in text.splitlines():
            if line.lstrip().startswith(("Running ", "Doc-tests ")):
                binary = line.strip()
                continue
            m = CARGO_TEST.match(line)
            if m:
                status = {"ok": "ok", "FAILED": "red", "ignored": "ignored"}[m.group(2)]
                self.records.append((binary, m.group(1), status))
        self.total += sum(int(a) + int(b) for a, b in CARGO_TOTAL.findall(text))

    def read_unittest(self, text):
        totals = UNIT_TOTAL.findall(text)
        if not totals:
            return
        self.total += sum(int(n) for n in totals)
        lines = text.splitlines()
        seen = {}
        for i, line in enumerate(lines):
            m = UNIT_HEAD.match(line)
            if not m:
                continue
            status = UNIT_STATUS.search(m.group(3)) or (
                UNIT_STATUS.search(lines[i + 1]) if i + 1 < len(lines) else None)
            if status:
                seen[unit_name(m.group(1), m.group(2))] = {"ok": "ok", "FAIL": "red", "ERROR": "red", "unexpected success": "red"}.get(
                    status.group(1), "ignored")
        for method, where in UNIT_RED.findall(text):
            seen[unit_name(method, where)] = "red"
        self.records.extend(("python", full, status) for full, status in seen.items())


def matches(name, expect):
    return name == expect or name.endswith("::" + expect) or name.endswith("." + expect)


def verdict(run, expect):
    """`(word, detail)`; word is bites, misses, also, misses+also, unmeasured or fail."""
    if run.unmeasured:
        return "unmeasured", run.unmeasured
    hit, notes, misses = set(), [], []
    for e in expect:
        found = [r for r in run.records if matches(r[1], e)]
        if not found:
            return "unmeasured", f"expected test did not run: {e}"
        if len(found) > 1:
            return "fail", f"{e} names {len(found)} tests: " + "; ".join(f"{b} {n}" for b, n, _ in found)
        binary, name, status = found[0]
        hit.add(found[0])
        if status == "ignored":
            return "unmeasured", f"expected test was ignored: {name}"
        if status == "ok":
            misses.append(name)
    also = sorted(r[1] for r in run.records if r[2] == "red" and r not in hit)
    words = (["misses"] if misses else []) + (["also"] if also else [])
    if not words:
        return "bites", f"{len(expect)} expected red, {run.total} ran"
    if misses:
        notes.append("stayed green: " + ", ".join(misses))
    if also:
        notes.append("also red: " + ", ".join(also))
    return "+".join(words), "; ".join(notes)


# ---- the tree ----

def guarded_paths(root):
    """Files a run may write that the plant must put back: proptest regressions and Cargo.lock."""
    out = []
    for dirpath, dirs, names in os.walk(root):
        dirs[:] = [d for d in dirs if d not in SKIP_DIRS]
        rel_dir = Path(dirpath).relative_to(root)
        in_regressions = "proptest-regressions" in rel_dir.parts
        for n in names:
            if in_regressions or n.endswith(".proptest-regressions") or (n == "Cargo.lock" and rel_dir == Path(".")):
                out.append(str(rel_dir / n))
    return sorted(out)


def tree_state(root):
    return {
        "diff": common.git(root, "diff", "--binary", "HEAD", binary=True).decode("utf-8", "surrogateescape"),
        "status": common.git(root, "status", "--porcelain", "--untracked-files=all"),
    }


def crate_of(root, rel):
    """The package a planted `.rs` file under `crates/<dir>/` builds into, or None."""
    parts = Path(rel).parts
    if len(parts) < 3 or parts[0] != "crates" or not rel.endswith(".rs"):
        return None
    manifest = root / "crates" / parts[1] / "Cargo.toml"
    m = re.search(r'^name\s*=\s*"([^"]+)"', manifest.read_text(encoding="utf-8"), re.M) if manifest.exists() else None
    return m.group(1) if m else None


class Journal:
    """`target/plant/<name>/`: `journal.json` is written before the tree changes and removed last."""

    def __init__(self, root, name):
        self.root, self.name = root, name
        self.dir = root / "target" / "plant" / name
        self.path = self.dir / "journal.json"

    def write(self, files, guarded, state):
        if self.dir.exists():
            shutil.rmtree(self.dir)
        (self.dir / "blobs").mkdir(parents=True)
        entries = []
        for i, (rel, before, after) in enumerate(files):
            (self.dir / "blobs" / f"{i}.before").write_bytes(before)
            (self.dir / "blobs" / f"{i}.after").write_bytes(after)
            entries.append(rel)
        kept = {}
        for i, rel in enumerate(guarded):
            (self.dir / "blobs" / f"g{i}").write_bytes((self.root / rel).read_bytes())
            kept[rel] = f"g{i}"
        tmp = self.path.with_suffix(".tmp")
        tmp.write_text(json.dumps({"files": entries, "guarded": kept, "state": state}), encoding="utf-8")
        os.replace(tmp, self.path)

    def restore(self):
        """Put the tree back; returns the problems found (empty when it came back clean)."""
        data = json.loads(self.path.read_text(encoding="utf-8"))
        problems = []
        for i, rel in enumerate(data["files"]):
            target = self.root / rel
            before = (self.dir / "blobs" / f"{i}.before").read_bytes()
            after = (self.dir / "blobs" / f"{i}.after").read_bytes()
            now = target.read_bytes() if target.exists() else None
            if now not in (after, before):
                drift = self.dir / "drift"
                drift.mkdir(exist_ok=True)
                if now is not None:
                    (drift / rel.replace("/", "__")).write_bytes(now)
                problems.append(f"{rel} changed during the run; its bytes are in {drift}")
            target.write_bytes(before)
        kept = data["guarded"]
        for rel in sorted(set(kept) | set(guarded_paths(self.root))):
            path = self.root / rel
            if rel in kept:
                blob = (self.dir / "blobs" / kept[rel]).read_bytes()
                if not path.exists() or path.read_bytes() != blob:
                    path.write_bytes(blob)
            else:
                path.unlink()
                # A regressions folder the run made goes too; git shows no empty folder.
                for d in path.parents:
                    if "proptest-regressions" not in d.relative_to(self.root).parts:
                        break
                    try:
                        d.rmdir()
                    except OSError:
                        break
        state = tree_state(self.root)
        if state != data["state"]:
            old = set(data["state"]["status"].splitlines())
            new = set(state["status"].splitlines())
            changed = sorted(old ^ new) or ["(the diff of a file already changed before the plant)"]
            problems.append("the tree differs from before the plant: " + "; ".join(changed))
        self.path.unlink()
        return problems


def unfinished(root):
    return sorted(p.parent.name for p in (root / "target" / "plant").glob("*/journal.json"))


def plant(root, p, echo=print):
    j = Journal(root, p["name"])
    files = {}
    for e in p["edits"]:
        rel = e["file"]
        if rel not in files:
            path = root / rel
            if not path.is_file():
                return "unmeasured", f"not applied: no file {rel}"
            files[rel] = [path.read_bytes()]
            files[rel].append(files[rel][0])
        text = files[rel][1].decode("utf-8")
        n = text.count(e["old"])
        if n != 1:
            return "unmeasured", f"not applied: `old` occurs {n} times in {rel}"
        files[rel][1] = text.replace(e["old"], e["new"]).encode("utf-8")
    state = tree_state(root)
    j.write([(rel, b, a) for rel, (b, a) in files.items()], guarded_paths(root), state)
    try:
        for rel, (_, after) in files.items():
            (root / rel).write_bytes(after)
        echo(common.git(root, "diff", "--stat", "--", *files).rstrip())
        out = j.dir / "run.txt"
        command, env = common.calm(p["command"])
        common.run_logged(command, root, out, env)
        crates = {c for c in (crate_of(root, rel) for rel in files) if c}
        word, detail = verdict(Run(out.read_text(encoding="utf-8", errors="replace"), crates), p["expect"])
    except BaseException:
        problems = j.restore()
        if problems:
            print("plant.py: taking the plant out found " + " / ".join(problems), file=sys.stderr, flush=True)
        raise
    problems = j.restore()
    if problems:
        return "fail", detail + " -- but " + " / ".join(problems)
    return word, detail


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("spec", nargs="?")
    ap.add_argument("--restore", metavar="NAME")
    args = ap.parse_args()
    root = Path(common.git(Path.cwd(), "rev-parse", "--show-toplevel").strip())
    common.raise_on_signals()
    if args.restore:
        j = Journal(root, args.restore)
        if not j.path.exists():
            common.die(f"plant.py: no journal for {args.restore}")
        problems = j.restore()
        print("restored" + ("" if not problems else ": " + " / ".join(problems)))
        sys.exit(1 if problems else 0)
    if not args.spec:
        common.die("plant.py: give a spec, or --restore NAME")
    left = unfinished(root)
    if left:
        common.die(f"plant.py: a plant is still in the tree -- run `python3 tools/plant.py --restore {left[0]}` first")
    try:
        plants = load_spec(args.spec)
    except SpecError as e:
        common.die(f"plant.py: {e}")
    all_bite = True
    try:
        for p in plants:
            word, detail = plant(root, p)
            line = f"{p['name']}: {word} -- {detail}"
            print(line, flush=True)
            (root / "target" / "plant" / p["name"]).mkdir(parents=True, exist_ok=True)
            (root / "target" / "plant" / p["name"] / "verdict.txt").write_text(line + "\n", encoding="utf-8")
            all_bite &= word == "bites"
    except common.Interrupted as e:
        print(f"plant.py: stopped by {e}; the tree is restored", file=sys.stderr)
        sys.exit(1)
    sys.exit(0 if all_bite else 1)


if __name__ == "__main__":
    main()
