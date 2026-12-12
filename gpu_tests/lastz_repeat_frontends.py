#!/usr/bin/env python3
"""LASTZ repeat filter wiring in the GUI, multi-engine workflow and run cache."""
import argparse
import json
import os
from pathlib import Path
import random
import runpy
import subprocess
import tempfile
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[1]


def gui_options(work, fa):
    gui = runpy.run_path(str(ROOT / "scripts/mumsyn-gui.py"))
    env = SimpleNamespace(cpus=1, cuda=False, engines=["lastz", "minimap2"],
                          tools={x: x for x in ["nucmer", "delta-filter", "mumsyn"]},
                          workdir=str(work))
    for engine in ("lastz", "minimap2"):
        for checked in (True, False):
            p = dict(aligner=engine, aligners=[engine], ref=fa[0], qry=fa[1],
                     genomes=[{"path": x} for x in fa], lastz_repeat=checked)
            for key in ("build_pair", "build_multi"):
                argv = gui[key](p, env)["steps"][0]["argv"]
                enabled = engine == "lastz" and checked
                assert ("--lastz-repeat" in argv) == enabled, argv
                if enabled:
                    assert argv[argv.index("--lastz-repeat") + 1] == "auto"
    print("ok   pair and multi GUI option routing", flush=True)


def workflows(build, work, fa):
    env = dict(os.environ, PATH=str(build) + os.pathsep + os.environ["PATH"],
               MUMMER_LASTZ=str(build / "mummer-lastz"))
    inputs = ["A=" + fa[0], "B=" + fa[1]]
    common = ["--formats", "svg", "--filter", "none", "-t", "1"]
    def run(*cmd, fail=False):
        p = subprocess.run(cmd, cwd=work, env=env, text=True, timeout=90,
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if (p.returncode <= 0 if fail else p.returncode != 0):
            raise AssertionError((cmd, p.returncode, p.stderr[-1800:]))
        return p.stderr

    multi = [str(build / "nucmer"), "--multi", "-p", "mix",
             "--aligner", "lastz,minimap2", "--lastz-repeat", "auto"]
    run(*multi, *common, *inputs)
    for engine in ("lastz", "minimap2"):
        folder = work / "mix" / engine
        key = (folder / "pairs/A__B.delta.cmd").read_text()
        log = (folder / "pairs/A__B.log").read_text()
        assert ("--lastz-repeat auto" in key) == (engine == "lastz")
        assert ("removed_positions=" in log) == (engine == "lastz")
    print("ok   multi-engine nucmer dispatch and diagnostic logging", flush=True)

    entry = [str(build / "genoastra"), "run", "-o", "one", "--aligner", "lastz"]
    pair = work / "one/pairs/A__B.delta"
    for mode in ("off", "auto", "0.95"):
        args = entry + ["--lastz-repeat", mode] + common + inputs
        run(*args)
        key = Path(str(pair) + ".cmd").read_text()
        assert ("--lastz-repeat " + mode in key) if mode != "off" else "--lastz-repeat" not in key
        state = json.loads((work / "one/mumsyn.json").read_text())
        assert state["run"].get("lastz_repeat", "off") == mode
        stamp = pair.stat().st_mtime_ns
        run(*args)
        assert pair.stat().st_mtime_ns == stamp
    print("ok   CLI, method metadata, mode-specific cache keys and reuse", flush=True)
    for engine, mode in [("minimap2", "auto"), ("lastz", "nan"), ("lastz", "1")]:
        assert "--lastz-repeat" in run(str(build / "genoastra"), "run", "-o", "invalid",
                                      "--aligner", engine, "--lastz-repeat", mode, *inputs, fail=True)
    print("ok   CLI rejects incompatible and invalid arguments")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("build", nargs="?", type=Path, default=Path.cwd())
    p.add_argument("--gui-only", action="store_true")
    args = p.parse_args()
    rng = random.Random(8421)
    seq = "".join(rng.choice("ACGT") for _ in range(24000))
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        fa = []
        for i in range(2):
            file = work / ("genome%d.fa" % i)
            file.write_bytes((">chr1\n" + seq + "\n").encode())
            fa.append(str(file))
        gui_options(work, fa)
        if not args.gui_only:
            workflows(args.build.resolve(), work, fa)


if __name__ == "__main__":
    main()
