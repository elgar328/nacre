"""Pieces the gate runner, the plant wrapper and the A/B script share.

* `cpu_check` reads the gate's `top` line the way overview's perf paragraph says to: the second
  sample, and a process other than `top` over one core (100%) is a busy machine.
* `run_logged` runs a command with its output in a file, in its own process group, so an interrupt
  can end the whole tree (cargo, rustc, the test binary) and not only the first process.
* `raise_on_signals` turns SIGTERM, SIGHUP and SIGINT into `Interrupted`, so a tool's cleanup
  runs when it is killed: a `finally` does not run on SIGTERM's default action, and a timed-out
  shell call ends its command with SIGTERM.
"""
import os
import signal
import subprocess
import sys

SIGNALS = (signal.SIGTERM, signal.SIGHUP, signal.SIGINT)


class Interrupted(Exception):
    """A signal arrived; the cleanup is running."""


def raise_on_signals():
    def handler(signum, _frame):
        # A second signal must not cut the cleanup this one starts.
        for s in SIGNALS:
            signal.signal(s, signal.SIG_IGN)
        raise Interrupted(signal.Signals(signum).name)

    for s in SIGNALS:
        signal.signal(s, handler)


def run_logged(cmd, cwd, out_path, env=None):
    """Run `cmd` (a string runs under `/bin/sh -c`) with stdout and stderr in `out_path`.

    Returns the exit code. On any exception -- `Interrupted` above all -- the child's process group
    is ended before the exception goes on.
    """
    shell = isinstance(cmd, str)
    with open(out_path, "wb") as out:
        proc = subprocess.Popen(
            ["/bin/sh", "-c", cmd] if shell else cmd,
            cwd=cwd,
            stdout=out,
            stderr=subprocess.STDOUT,
            stdin=subprocess.DEVNULL,
            env=env,
            start_new_session=True,
        )
        try:
            return proc.wait()
        except BaseException:
            end_group(proc)
            raise


def end_group(proc):
    for sig, wait in ((signal.SIGTERM, 10), (signal.SIGKILL, None)):
        try:
            os.killpg(proc.pid, sig)
        except ProcessLookupError:
            return
        try:
            proc.wait(timeout=wait)
            return
        except subprocess.TimeoutExpired:
            continue


def cpu_check(text):
    """The processes over one core in the last sample of `top -l 2 ... -stats command,cpu`.

    Returns `[(command, percent)]`, empty on a quiet machine. A sample that cannot be read raises
    `ValueError` -- an unread sample is not a quiet one.
    """
    samples = text.split("Processes:")
    if len(samples) < 3:
        raise ValueError("fewer than two samples in the top output")
    lines = samples[-1].splitlines()
    try:
        start = next(i for i, l in enumerate(lines) if l.split()[:2] == ["COMMAND", "%CPU"])
    except StopIteration:
        raise ValueError("no COMMAND %CPU header in the last sample") from None
    busy, rows = [], 0
    for line in lines[start + 1:]:
        if not line.strip():
            continue
        # The command column is cut to 16 characters and may hold spaces: the percent is the
        # last field.
        name, _, cpu = line.rstrip().rpartition(" ")
        try:
            percent = float(cpu)
        except ValueError:
            raise ValueError(f"no percent at the end of {line!r}") from None
        rows += 1
        name = name.strip()
        if name != "top" and percent > 100.0:
            busy.append((name, percent))
    if rows == 0:
        raise ValueError("no process rows in the last sample")
    return busy


def git(root, *args, binary=False):
    out = subprocess.run(["git", *args], cwd=root, check=True, capture_output=True).stdout
    return out if binary else out.decode()


def die(message, code=2):
    print(message, file=sys.stderr)
    sys.exit(code)
