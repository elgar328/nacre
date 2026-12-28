#!/usr/bin/env python3
"""A check that passed on exactly this content is not run again.

The gate and the pre-commit hook run some of the same lines, so a commit of what the gate has just
passed would run the whole suite twice. Each line that passes is written to
`target/gate/passed.txt` with what it passed on: the git tree of the whole working tree -- every
tracked file and every untracked one git does not ignore -- and the compiler. The hook asks for the
tree it is about to commit. A byte of difference, a file left out of the commit, another compiler or
a cleaned `target/` is another key, and the line runs.

A line is recorded only where the tree is the same before and after it: an edit made while it ran
leaves nobody knowing which content passed. What the key does not hold is the environment (`RUSTFLAGS`,
`~/.cargo/config.toml`).

    python3 tools/passed.py '<gate line>' '<command>'
runs the command under `/bin/sh -c` on part of the machine (`common.calm`), unless the line -- as the
gate block states it, without its comment -- has passed on the staged tree. Exits with the command's
code.
"""
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402


MOVED = "a file changed while it ran: this pass is not recorded"


def record(root):
    return Path(root) / "target" / "gate" / "passed.txt"


def compiler(root):
    out = subprocess.run(["rustc", "-vV"], cwd=root, check=True, capture_output=True).stdout
    return hashlib.sha1(out).hexdigest()[:10]


def staged_tree(root):
    return common.git(root, "write-tree").strip()


def work_tree(root):
    """The tree the working tree would commit as, staged or not, through an index of its own."""
    index = Path(root) / common.git(root, "rev-parse", "--git-path", "index").strip()
    with tempfile.TemporaryDirectory() as tmp:
        own = Path(tmp) / "index"
        if index.exists():
            shutil.copy2(index, own)  # what it knows of unchanged files saves reading them
        env = {**os.environ, "GIT_INDEX_FILE": str(own)}
        subprocess.run(["git", "add", "-A", "."], cwd=root, check=True, capture_output=True, env=env)
        out = subprocess.run(["git", "write-tree"], cwd=root, check=True, capture_output=True, env=env)
    return out.stdout.decode().strip()


def has(root, tree, line):
    path = record(root)
    entry = f"{tree}\t{compiler(root)}\t{line}"
    return path.exists() and entry in path.read_text(encoding="utf-8").splitlines()


def note(root, tree, line):
    """Record that `line`, begun on `tree`, has passed. False when the content is no longer `tree`."""
    if work_tree(root) != tree:
        return False
    path = record(root)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "a", encoding="utf-8") as f:
        f.write(f"{tree}\t{compiler(root)}\t{line}\n")
    return True


def run(root, line, command):
    if has(root, staged_tree(root), line):
        print(f"+{command}   # passed on this content already", flush=True)
        return 0
    print(f"+{command}", flush=True)
    before = work_tree(root)
    argv, env = common.calm(command)
    code = subprocess.run(argv, cwd=root, env=env).returncode
    if code == 0 and not note(root, before, line):
        print(f"   {MOVED}", flush=True)
    return code


def main():
    if len(sys.argv) != 3:
        common.die("usage: passed.py '<gate line>' '<command>'")
    root = Path(common.git(".", "rev-parse", "--show-toplevel").strip())
    sys.exit(run(root, *sys.argv[1:]))


if __name__ == "__main__":
    main()
