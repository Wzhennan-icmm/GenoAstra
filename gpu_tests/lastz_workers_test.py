#!/usr/bin/env python3
"""Run python3 gpu_tests/lastz_workers_test.py [BUILD_DIR] after building lastz-mt."""
from pathlib import Path
import re
import signal
import subprocess
import sys
import tempfile


# Two workers start together. One stays busy while the other either fails or
# makes the executable unavailable to the next job. No real alignment needed.
FAKE = """#!/usr/bin/env python3
from pathlib import Path
import signal
import time

mode = Path("mode").read_text()
if mode == "ok":
    raise SystemExit(0)
try:
    Path("busy").mkdir()
except FileExistsError:
    while not Path("ready").exists():
        time.sleep(0.01)
    if mode == "spawn":
        Path(__file__).rename("unavailable")
        raise SystemExit(0)
    raise SystemExit(42)

def stop(*_):
    Path("cancelled").touch()
    raise SystemExit(0)

signal.signal(signal.SIGTERM, stop)
Path("ready").touch()
time.sleep(6)
"""


def run(binary, mode="ok", verbose=False, autoreap=False):
    with tempfile.TemporaryDirectory(prefix="lastz-workers-") as tmp:
        work = Path(tmp)
        worker = work / "fake-lastz"
        worker.write_text(FAKE)
        worker.chmod(0o700)
        (work / "mode").write_text(mode)
        (work / "t.fa").write_text(">t\nACGT\n")
        (work / "q.fa").write_text(">q1\nACGT\n>q2\nTCGA\n")
        args = [binary, "--lastz=" + str(worker), "-t", "2", "--mt-exact",
                "t.fa", "q.fa", "--format=paf"]
        if verbose:
            args.append("--mt-verbose")
        # The kernel reaps exited children and waitpid must report ECHILD.
        setup = (lambda: signal.signal(signal.SIGCHLD, signal.SIG_IGN)) if autoreap else None
        p = subprocess.run(args, cwd=work, text=True, capture_output=True,
                           preexec_fn=setup, timeout=12)
        if mode != "ok":
            assert (work / "cancelled").exists(), p.stderr
        return p


def main(binary):
    p = run(binary)
    assert p.returncode == 0 and "pid=" not in p.stderr, p.stderr
    p = run(binary, verbose=True)
    assert p.returncode == 0, p.stderr
    started = re.findall(r"job (\d+)/4 T0 Q[01] strand=[+-] pid=(\d+) started", p.stderr)
    finished = re.findall(r"job (\d+)/4 T0 Q[01] strand=[+-] pid=(\d+) finished status=0 elapsed_ms=\d+", p.stderr)
    assert len(started) == 4 and sorted(started) == sorted(finished), p.stderr
    # Linux preserves ignored SIGCHLD across exec. Darwin may reset it.
    if sys.platform.startswith("linux"):
        p = run(binary, autoreap=True)
        assert p.returncode != 0 and "waitpid failed" in p.stderr, p.stderr
    p = run(binary, mode="spawn")
    assert p.returncode != 0 and "can't execute" in p.stderr, p.stderr
    p = run(binary, mode="exit")
    assert p.returncode != 0 and "exit status 42" in p.stderr, p.stderr
    print("LASTZ worker diagnostics, wait errors and cancellation passed")


if __name__ == "__main__":
    main((Path(sys.argv[1] if len(sys.argv) > 1 else ".") / "lastz-mt").resolve())
