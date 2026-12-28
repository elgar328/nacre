"""Pieces the gate runner, the plant wrapper and the A/B script share.

* `cpu_check` reads the gate's `top` line the way overview's perf paragraph says to: the second
  sample, and a process other than `top` over one core (100%) is a busy machine.
* `run_logged` runs a command with its output in a file, in its own process group, so an interrupt
  can end the whole tree (cargo, rustc, the test binary) and not only the first process.
* `calm` makes a command leave part of the machine to its user: it goes behind every ordinary
  process, and its threads leave four cores.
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


def calm(cmd, env=None, cores=None, pool=True):
    """`cmd` at a lower priority and on about `cores - 4` cores: the arguments and environment to run.

    Cargo's jobs take the whole share. A suite's test threads mostly wait on rayon's pool, so two
    numbers that add up to the share leave much of it idle: on 14 cores the library tests of
    nacre-ops used 5.0 cores for 115 s at 3 + 7 threads, 8.5 for 68 s at 6 + 8, 9.6 for 62 s
    at 8 + 8, and 10.8 for 58 s at 10 + 10. Four fifths of the share each is the one that fills
    the share and stays inside it.
    A build without rayon has no `pool`, and its test threads take the whole share.

    A number the caller's environment already sets stays. The priority is the child's: a process
    cannot raise its own again, and the caller may have a timed line to run after this one.
    """
    share = max(1, (cores or os.cpu_count() or 1) - 4)
    env = dict(os.environ if env is None else env)
    env.setdefault("CARGO_BUILD_JOBS", str(share))
    env.setdefault("RUST_TEST_THREADS", str(max(1, share * 4 // 5) if pool else share))
    env.setdefault("RAYON_NUM_THREADS", str(max(1, share * 4 // 5)))
    return ["nice", "-n", "10", *(["/bin/sh", "-c", cmd] if isinstance(cmd, str) else cmd)], env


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
