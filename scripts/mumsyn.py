#!/usr/bin/env python3
"""mumsyn: many-to-many whole genome alignment and JCVI-like synteny plots.

    mumsyn run  -o OUT [options] GENOME1.fa GENOME2.fa [GENOME3.fa ...]
    mumsyn run  -o OUT [options] --genome-dir DIR      (all the FASTA files of DIR)
    nucmer --multi [nucmer options] GENOME1.fa GENOME2.fa ...   (same, from nucmer)
    mumsyn plot -o OUT [display options]        (re-draw from existing results)
    mumsyn unique -o OUT [--gff DIR] [--repeats DIR]   (genome-specific sequence)
    mumsyn dotplot X.delta|X.paf ... | -o OUT [dot plot options]   (dot plots)

All the pairs of genomes are aligned with nucmer (any of its engines: mummer,
with --gpu, minimap2, winnowmap2 or lastz), the alignments are filtered with
delta-filter, chained into synteny blocks, and drawn as
  * a karyotype plot (chromosome tracks linked by synteny ribbons, as
    jcvi.graphics.karyotype),
  * a dot plot per pair (as jcvi.graphics.dotplot),
  * an overview matrix of the syntenic coverage of every pair,
in SVG (and PNG / PDF when rsvg-convert or cairosvg is available), with an
HTML report. JCVI input files (bed, .simple, seqids, layout) are written too,
to redraw the karyotype with JCVI itself.

With --loci N, random orthologous loci are taken from the alignments, aligned
with MAFFT and analysed with one or more phylogenetic methods (--tree-methods):
concatenation + IQ-TREE, one gene tree per locus + ASTRAL, gene and site
concordance factors (IQ-TREE), and BPP (multispecies coalescent: species tree
A01, divergence times and population sizes A00).

With several alignment methods, their results are compared (mumsyn diff):
positions sampled on each genome are aligned or not, mapped to the same place
or not by each method (block bootstrap confidence intervals and tests), the
synteny blocks, breakpoints and inversions, and the BUSCO genes (McNemar,
Cochran Q).

With --unique, --gff or --repeats (mumsyn unique), the genome-specific
sequence of each genome is found from its alignments with the others: bases
aligned with all, some or none of the other genomes, novel sequence (similar
to nothing in the other genomes), genes classified as core, non-syntenic copies,
dispensable, de novo candidates (syntenic, unannotated elsewhere), specific
with a protein homolog elsewhere (miniprot) or genome-specific, repeat
families specific to a genome or expanded, and de novo repeat families of the
novel sequence.

With --busco-lineage (or --busco-results), BUSCO is run on every genome after
the alignments and its genes are located in the synteny blocks: for each pair,
the BUSCOs single-copy in both genomes are collinear (same block, consistent
position), elsewhere, in a block on one side only, or outside synteny; the
core syntenic BUSCOs are single-copy in every genome and collinear in every
pair.

Pure Python 3 (standard library only).
"""

import argparse
import array
import bisect
import concurrent.futures
import glob
import gzip
import hashlib
import html
import json
import math
import operator
import os
import platform
import queue
import random
import re
import shlex
import shutil
import struct
import subprocess
import sys
import tempfile
import threading
import time
import urllib.parse
import zlib
from collections import Counter, defaultdict

VERSION = "@VERSION@"
if VERSION.startswith("@"):
    _configure = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "configure.ac")
    if os.path.isfile(_configure):
        with open(_configure, encoding="utf-8") as _src:
            _match = re.search(r"AC_INIT\(\[[^\]]+\],\s*\[([^\]]+)\]", _src.read())
        if _match:
            VERSION = _match.group(1)
BIN_DIR = "@BIN_DIR@"
LIB_DIR = "@LIB_DIR@"

# ---------------------------------------------------------------------------
# Colors (validated categorical palette, light surface #fcfcfb)
# ---------------------------------------------------------------------------
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK2 = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"
CHROM_FILL = "#d6d5ce"
CHROM_STROKE = "#a8a79f"
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
FORWARD = SERIES[0]   # collinear (same orientation)
REVERSE = SERIES[1]   # inverted
OTHER = "#b5b4ad"      # chromosomes past the palette's categorical slots
# Karyotype only. The first two swatches also appear in mumsyn_gui.html.
# In label mode the next two denote different labels (+ and -). In chrom
# mode all swatches identify first-track chromosomes, in display order.
RIBBON_PALETTES = {
    "classic": tuple(SERIES),
    "estuary": ("#628CB1", "#D58A42", "#488F86", "#AD5266", "#7968A3", "#AC9742",
                "#365979", "#B47C9A", "#8FA96B", "#96BDD1", "#955B41", "#45515E"),
    "meadow": ("#479887", "#E59B57", "#607FAC", "#AE526B", "#9CAC53", "#82669B",
               "#277060", "#BB7345", "#89B8C5", "#584B78", "#A29266", "#394E62"),
    "dusk": ("#8978B8", "#D3A135", "#4D92A1", "#BE5866", "#5364A1", "#9EAF69",
             "#684879", "#DB895C", "#5B7F6D", "#C390B6", "#8CAFD4", "#484456"),
    "clay": ("#C57965", "#38869C", "#8D8850", "#775795", "#D39D46", "#448172",
             "#9D4D56", "#5876B1", "#9BB479", "#A78370", "#D698AE", "#4E536A"),
    "accessible": ("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9",
                   "#595959", "#C7B42C", "#5B458F", "#89421B", "#68B8A7", "#263F54"),
}
SEQ_RAMP = ["#cde2fb", "#b7d3f6", "#9ec5f4", "#86b6ef", "#6da7ec", "#5598e7", "#3987e5",
            "#2a78d6", "#256abf", "#1c5cab", "#184f95", "#104281", "#0d366b"]
FONT = "system-ui, -apple-system, 'Segoe UI', Helvetica, Arial, sans-serif"


def log(msg):
    sys.stderr.write("mumsyn: %s\n" % msg)
    sys.stderr.flush()


def die(msg):
    log("error: " + msg)
    sys.exit(1)


# ---------------------------------------------------------------------------
# Tools
# ---------------------------------------------------------------------------
def find_tool(name):
    cands = []
    if not BIN_DIR.startswith("@"):
        cands.append(os.path.join(BIN_DIR, name))
    here = os.path.dirname(os.path.abspath(__file__))
    cands.append(os.path.join(here, name))
    for c in cands:
        if os.path.isfile(c) and os.access(c, os.X_OK):
            return c
    w = shutil.which(name)
    if w:
        return w
    die("'%s' not found (looked in %s and the PATH)" % (name, ", ".join(cands)))


def svg_converter():
    if shutil.which("rsvg-convert"):
        return "rsvg"
    try:
        import cairosvg  # noqa: F401
        return "cairosvg"
    except Exception:
        return None


def convert_svg(svg, fmt, conv):
    out = svg[:-4] + "." + fmt
    try:
        if conv == "rsvg":
            args = ["rsvg-convert", "-f", fmt, "-o", out]
            if fmt == "png":
                args[1:1] = ["-z", "2"]
            subprocess.run(args + [svg], check=True, stderr=subprocess.PIPE)
        elif conv == "cairosvg":
            import cairosvg
            if fmt == "png":
                cairosvg.svg2png(url=svg, write_to=out, scale=2)
            else:
                cairosvg.svg2pdf(url=svg, write_to=out)
        else:
            return None
    except Exception as e:  # conversion is optional
        log("warning: conversion of %s to %s failed: %s" % (svg, fmt, e))
        return None
    return out


# ---------------------------------------------------------------------------
# Run records: what ran, on which inputs (SHA-256), with which programs, on
# which machine, for how long (wall time on a monotonic clock), with how much
# CPU time and memory (peak of the process, sampled peak of its whole process
# tree, GPU memory of the tree) and with which exit status
# ---------------------------------------------------------------------------
def utc_now():
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def sha256_file(path, block=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(block)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def file_record(path, known=None):
    """{path, bytes, mtime_ns, ctime_ns, sha256} of an input file. The checksum of known (an earlier record of the
    same file) is reused when its size, modification time and status change time are the same (the last one cannot be
    set back: a file rewritten with the same size and modification time gets a new checksum)."""
    st = os.stat(path)
    mns = getattr(st, "st_mtime_ns", int(st.st_mtime * 1e9))
    cns = getattr(st, "st_ctime_ns", int(st.st_ctime * 1e9))
    rec = {"path": os.path.abspath(path), "bytes": st.st_size, "mtime_ns": mns, "ctime_ns": cns}
    if known and known.get("bytes") == st.st_size and known.get("mtime_ns") == mns and \
            known.get("ctime_ns") == cns and known.get("sha256"):
        rec["sha256"] = known["sha256"]
    else:
        rec["sha256"] = sha256_file(path)
    return rec


try:
    _PAGE = os.sysconf("SC_PAGE_SIZE")
except (AttributeError, ValueError, OSError):
    _PAGE = 4096
_CHILDREN_FILES = None


def _proc_children(pid):
    """child processes of pid (Linux: /proc/PID/task/TID/children, else a scan of the parents in /proc)"""
    global _CHILDREN_FILES
    if _CHILDREN_FILES is None:
        _CHILDREN_FILES = os.path.isfile("/proc/self/task/%d/children" % os.getpid())
    kids = []
    if _CHILDREN_FILES:
        try:
            for tid in os.listdir("/proc/%d/task" % pid):
                try:
                    with open("/proc/%d/task/%s/children" % (pid, tid)) as f:
                        kids += [int(x) for x in f.read().split()]
                except (OSError, ValueError):
                    pass
        except OSError:
            pass
        return kids
    for d in os.listdir("/proc"):
        if d.isdigit():
            try:
                with open("/proc/%s/stat" % d) as f:
                    if int(f.read().rsplit(")", 1)[1].split()[1]) == pid:
                        kids.append(int(d))
            except (OSError, ValueError, IndexError):
                pass
    return kids


def _proc_tree(pid):
    seen, todo = [], [pid]
    while todo and len(seen) < 10000:
        p = todo.pop()
        seen.append(p)
        todo.extend(_proc_children(p))
    return seen


def _proc_mem(pid):
    """(resident memory, its peak) of a process in bytes (Linux: VmRSS and VmHWM of /proc/PID/status)"""
    rss = hwm = 0
    try:
        with open("/proc/%d/status" % pid) as f:
            for line in f:
                if line.startswith("VmRSS:"):
                    rss = int(line.split()[1]) * 1024
                elif line.startswith("VmHWM:"):
                    hwm = int(line.split()[1]) * 1024
    except (OSError, ValueError, IndexError):
        pass
    return rss, hwm


class TreeSampler(threading.Thread):
    """sampled peaks of the resident memory of a process and its descendants (Linux): of their sum (peak), and of
    the largest one (hwm: the peak each process reached, VmHWM, even between two samples); with gpu the peak GPU
    memory used by them on each device (nvidia-smi, once a second)"""

    def __init__(self, pid, gpu=False):
        threading.Thread.__init__(self, daemon=True)
        self.pid, self.peak, self.hwm, self.samples, self.gpu_peak = pid, 0, 0, 0, {}
        self.halt = threading.Event()
        self.smi = shutil.which("nvidia-smi") if gpu else None
        self.start()

    def run(self):
        t0, last_gpu = time.monotonic(), -1e9
        while not self.halt.is_set():
            pids = _proc_tree(self.pid)
            mem = [_proc_mem(p) for p in pids]
            if any(m[1] for m in mem):
                self.peak = max(self.peak, sum(m[0] for m in mem))
                self.hwm = max([self.hwm] + [m[1] for m in mem])
                self.samples += 1
            now = time.monotonic()
            if self.smi and now - last_gpu >= 1.0:
                last_gpu = now
                self.sample_gpu(set(pids))
            self.halt.wait(0.05 if now - t0 < 2 else 0.5)    # every 50 ms for 2 s, then every 0.5 s

    def sample_gpu(self, pids):
        try:
            out = subprocess.run([self.smi, "--query-compute-apps=gpu_uuid,pid,used_memory",
                                  "--format=csv,noheader,nounits"], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                                 universal_newlines=True, timeout=20).stdout
        except (OSError, subprocess.SubprocessError):
            return
        use = defaultdict(int)
        for line in out.splitlines():
            f = [x.strip() for x in line.split(",")]
            if len(f) >= 3 and f[1].isdigit() and int(f[1]) in pids and f[2].isdigit():
                use[f[0]] += int(f[2])
        for k, v in use.items():
            self.gpu_peak[k] = max(self.gpu_peak.get(k, 0), v)

    def finish(self):
        self.halt.set()
        self.join(10)
        return self


def run_tracked(cmd, step, stdout=None, stderr=None, gpu=False, on_start=None, **kw):
    """subprocess.run with a run record -> (exit status, {step, cmd, start, wall_s, user_s, sys_s, max_rss_mb,
    tree_rss_mb, gpu_mib, exit}). wall_s: monotonic clock; user_s, sys_s: CPU time of the process and of the
    descendants it waited for; max_rss_mb: the largest peak resident memory of one of them (VmHWM, Linux; ru_maxrss on
    macOS); tree_rss_mb: sampled peak of their sum (Linux); gpu_mib: sampled peak per GPU (with gpu, nvidia-smi).
    Processes that end before the first sample (a few ms) have no memory figures. on_start(Popen): called once the
    process is started (to stop it from another thread)."""
    start = utc_now()
    parent_hwm = _proc_mem(os.getpid())[1] if os.path.isdir("/proc/self") else 0
    t0 = time.monotonic()
    p = subprocess.Popen(cmd, stdout=stdout, stderr=stderr, **kw)
    sampler = TreeSampler(p.pid, gpu) if os.path.isdir("/proc/%d" % p.pid) else None
    if on_start:
        on_start(p)
    ru = None
    try:
        if hasattr(os, "wait4"):
            while True:
                try:
                    _, status, ru = os.wait4(p.pid, 0)
                    p.returncode = -os.WTERMSIG(status) if os.WIFSIGNALED(status) else os.WEXITSTATUS(status)
                    break
                except InterruptedError:
                    continue
                except ChildProcessError:            # reaped by a poll() of another thread
                    ru = None
                    p.wait()
                    break
        else:
            p.wait()
    except BaseException:
        p.kill()
        if sampler:
            sampler.finish()
        raise
    wall = time.monotonic() - t0
    if sampler:
        sampler.finish()
    rec = {"step": step, "cmd": [str(c) for c in cmd], "start": start, "wall_s": round(wall, 3), "exit": p.returncode}
    if ru is not None:
        rec.update(user_s=round(ru.ru_utime, 3), sys_s=round(ru.ru_stime, 3))
    peak = None
    if ru is not None:
        if not sys.platform.startswith("linux"):
            peak = ru.ru_maxrss                                   # macOS: bytes
        elif ru.ru_maxrss * 1024 > parent_hwm * 1.02 + 1048576:
            # Linux: the peak of the child (or of its largest descendant) is reported at least as large as the peak
            # of this process when it started the child (the memory before the exec): above that, it is the child's
            peak = ru.ru_maxrss * 1024
    if sampler and sampler.samples:
        if peak is None and wall >= 0.2:                          # otherwise one early sample: unknown
            peak = sampler.hwm
        if peak is not None:
            rec["tree_rss_mb"] = round(max(sampler.peak, peak) / 1048576.0, 1)   # the sum is at least the largest
        if sampler.gpu_peak:
            rec["gpu_mib"] = dict(sampler.gpu_peak)
    if peak is not None:
        rec["max_rss_mb"] = round(peak / 1048576.0, 1)
    return p.returncode, rec


def host_info():
    """the machine: system, processor, memory, Python"""
    info = {"system": platform.platform(), "machine": platform.machine(), "python": platform.python_version(),
            "cpus": os.cpu_count(), "hostname": platform.node()}
    if "microsoft" in platform.release().lower():
        info["wsl"] = True
    try:
        with open("/proc/cpuinfo") as f:
            for line in f:
                if line.startswith("model name"):
                    info["cpu"] = line.split(":", 1)[1].strip()
                    break
        with open("/proc/meminfo") as f:
            for line in f:
                if line.startswith("MemTotal:"):
                    info["memory_gb"] = round(int(line.split()[1]) / 1048576.0, 1)
                    break
    except OSError:
        pass
    if sys.platform == "darwin":
        for key, name in (("cpu", "machdep.cpu.brand_string"), ("memory_gb", "hw.memsize")):
            try:
                v = subprocess.run(["sysctl", "-n", name], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                                   universal_newlines=True, timeout=10).stdout.strip()
                info[key] = round(int(v) / 1073741824.0, 1) if key == "memory_gb" else v
            except (OSError, ValueError, subprocess.SubprocessError):
                pass
    return info


def tools_info():
    """the programs: nucmer (version, compiler, engines, CUDA build), its GPUs, LASTZ, delta-filter"""
    res = {}

    def out_of(cmd):
        try:
            return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True,
                                  timeout=120).stdout
        except (OSError, subprocess.SubprocessError):
            return ""
    nuc = shutil.which("nucmer") if BIN_DIR.startswith("@") else os.path.join(BIN_DIR, "nucmer")
    here = os.path.join(os.path.dirname(os.path.abspath(__file__)), "nucmer")
    if os.path.isfile(here) and os.access(here, os.X_OK):
        nuc = here
    if nuc and os.path.isfile(nuc):
        d = {"path": nuc}
        for line in out_of([nuc, "--features"]).splitlines():
            k, _, v = line.partition(":")
            if v:
                d[k.strip()] = v.strip()
        res["nucmer"] = d
        gi = parse_gpu_info(out_of([nuc, "--gpu-info"]))
        res["gpu"] = {"cuda": gi["cuda"], "runtime": gi["runtime"], "driver": gi["driver"], "wsl": gi["wsl"],
                      "devices": [dict((k, x.get(k)) for k in ("id", "name", "cc", "memory_mib")) for x in gi["devices"]]}
        if gi.get("error"):
            res["gpu"]["error"] = gi["error"]
    for name in ("mummer-lastz", "delta-filter"):
        p = os.path.join(os.path.dirname(nuc), name) if nuc else None
        if not (p and os.path.isfile(p)):
            p = shutil.which(name)
        if p:
            res[name] = {"path": p}
            if name == "mummer-lastz":
                res[name]["version"] = (out_of([p, "--version"]).strip().splitlines() or [""])[0]
    return res


class RunManifest(object):
    """OUT/run_manifest.json: one entry per mumsyn command run in OUT (the last 50): command, inputs and their
    checksums, programs, machine, stages (monotonic wall time), status. OUT/run_steps.tsv: every program run of
    the alignment of the pairs (from the PAIR.run.json files)."""

    def __init__(self, out, command, inputs=None, options=None):
        self.out, self.t0 = out, time.monotonic()
        self.path = os.path.join(out, "run_manifest.json")
        self.entry = {"command": command, "argv": [str(a) for a in sys.argv], "cwd": os.getcwd(), "start": utc_now(),
                      "mumsyn": VERSION, "host": host_info(), "tools": tools_info(), "inputs": inputs or [],
                      "options": options or {}, "stages": [], "status": "running"}
        self.write()

    def stage(self, name):
        man = self

        class _Stage(object):
            def __enter__(self):
                self.t, self.s = time.monotonic(), utc_now()
                return self

            def __exit__(self, typ, val, tb):
                man.entry["stages"].append({"stage": name, "start": self.s, "wall_s": round(time.monotonic() - self.t, 3),
                                            "ok": typ is None})
                man.write()
                return False
        return _Stage()

    def write(self):
        old = read_json(self.path) if os.path.isfile(self.path) else None
        runs = (old or {}).get("runs", []) if isinstance(old, dict) else []
        runs = [r for r in runs if r.get("start") != self.entry["start"] or r.get("argv") != self.entry["argv"]]
        runs = (runs + [self.entry])[-50:]
        tmp = self.path + ".tmp%d" % os.getpid()
        with open(tmp, "w") as f:
            json.dump({"format": 1, "runs": runs}, f, indent=1)
        os.replace(tmp, self.path)

    def step(self, rec):
        """a program run directly by this command (run_tracked record)"""
        self.entry.setdefault("steps", []).append(rec)
        self.write()

    def finish(self, status, dirs=()):
        self.entry.update(status=status, end=utc_now(), wall_s=round(time.monotonic() - self.t0, 3))
        self.write()
        write_run_steps(self.out, dirs, self.entry.get("steps"), status)


def known_files(out):
    """file records of earlier runs in the result directory OUT (its mumsyn.json files and run manifest):
    {path: record}, so that the checksums of unchanged files are not computed again"""
    res = {}
    for p in [os.path.join(out, "mumsyn.json")] + glob.glob(os.path.join(out, "*", "mumsyn.json")):
        d = read_json(p)
        for g in d.get("genomes", []) if isinstance(d, dict) else []:
            f = g.get("file") if isinstance(g, dict) else None
            if isinstance(f, dict) and f.get("path") and f.get("sha256"):
                res[f["path"]] = f
    m = read_json(os.path.join(out, "run_manifest.json"))
    for r in m.get("runs", []) if isinstance(m, dict) else []:
        for f in r.get("inputs", []):
            if isinstance(f, dict) and f.get("path") and f.get("sha256"):
                res.setdefault(f["path"], f)
    return res


def run_options(args):
    """the options of a command, as JSON values"""
    res = {}
    for k, v in sorted(vars(args).items()):
        if k in ("func", "genomes", "genome_list", "genome_dir"):
            continue
        if v is None or isinstance(v, (bool, int, float, str)):
            res[k] = v
        elif isinstance(v, (list, tuple)) and all(isinstance(x, (bool, int, float, str)) for x in v):
            res[k] = list(v)
    return res


STEP_COLS = ("method", "pair", "step", "status", "start", "wall_s", "user_s", "sys_s", "max_rss_mb", "tree_rss_mb",
             "gpu_mib", "exit")


def write_run_steps(out, dirs, steps=None, status=""):
    """OUT/run_steps.tsv from the PAIR.run.json files of the result directories [(method or "", directory)] and
    the programs run directly (steps)"""
    rows = []

    def row(m, pair, s, st):
        g = s.get("gpu_mib")
        rows.append([m, pair, s.get("step"), st, s.get("start"), s.get("wall_s"), s.get("user_s"), s.get("sys_s"),
                     s.get("max_rss_mb"), s.get("tree_rss_mb"),
                     ";".join("%s=%d" % kv for kv in sorted(g.items())) if g else None, s.get("exit")])
    for m, d in dirs:
        for p in sorted(glob.glob(os.path.join(d, "pairs", "*.run.json"))):
            r = read_json(p) or {}
            for s in r.get("steps", []):
                row(m, "%s-%s" % tuple(r.get("pair", ["?", "?"])), s, r.get("status", ""))
    for s in steps or []:
        row("", "", s, status)
    if not rows:
        return
    with open(os.path.join(out, "run_steps.tsv"), "w") as f:
        f.write("#" + "\t".join(STEP_COLS) + "\n")
        for r in rows:
            f.write("\t".join("-" if v is None or v == "" else str(v) for v in r) + "\n")


# ---------------------------------------------------------------------------
# Genomes
# ---------------------------------------------------------------------------
def open_text(path):
    with open(path, "rb") as f:
        magic = f.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt")
    return open(path, "rt")


def index_fasta(path):
    seqs = []
    name, n = None, 0
    with open_text(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    seqs.append([name, n])
                h = line[1:].strip()
                name = h.split()[0] if h else "seq%d" % (len(seqs) + 1)
                n = 0
            else:
                n += len(line.strip())
    if name is not None:
        seqs.append([name, n])
    if not seqs:
        die("no sequence in '%s'" % path)
    return seqs


def genome_label(path):
    b = os.path.basename(path)
    b = re.sub(r"\.gz$", "", b)
    b = re.sub(r"\.(fa|fasta|fna|fas|fsa|seq|ffn|mfa|dna)$", "", b, flags=re.I)
    b = re.sub(r"[^A-Za-z0-9_.-]", "_", b)
    return b or "genome"


FASTA_RE = re.compile(r"\.(fa|fasta|fna|fas|fsa|mfa|seq|dna)(\.gz)?$", re.I)


def parse_genome_args(items, sheet, dirs=None):
    gl = []
    for d in dirs or []:
        if not os.path.isdir(d):
            die("--genome-dir: '%s' is not a directory" % d)
        files = sorted(f for f in os.listdir(d) if FASTA_RE.search(f) and os.path.isfile(os.path.join(d, f)))
        if not files:
            die("--genome-dir: no FASTA file (.fa .fasta .fna .fas .fsa, optionally .gz) in '%s'" % d)
        for f in files:
            gl.append((genome_label(f), os.path.join(d, f)))
    if sheet:
        with open(sheet) as f:
            for line in f:
                line = line.rstrip("\n")
                if not line.strip() or line.startswith("#"):
                    continue
                parts = line.split("\t") if "\t" in line else line.split()
                if len(parts) == 1:
                    gl.append((genome_label(parts[0]), parts[0]))
                else:
                    gl.append((parts[0], parts[1]))
    for it in items:
        if "=" in it and not os.path.exists(it):
            lab, p = it.split("=", 1)
            gl.append((lab, p))
        else:
            gl.append((genome_label(it), it))
    seen = {}
    res = []
    for lab, p in gl:
        lab = re.sub(r"[^A-Za-z0-9_.-]", "_", lab)
        if lab in seen:
            seen[lab] += 1
            lab = "%s_%d" % (lab, seen[lab])
        else:
            seen[lab] = 1
        if not os.path.isfile(p):
            die("genome file '%s' not found" % p)
        res.append({"name": lab, "path": os.path.abspath(p)})
    return res


# ---------------------------------------------------------------------------
# Alignment of the pairs
# ---------------------------------------------------------------------------
def pair_prefix(out, a, b):
    return os.path.join(out, "pairs", "%s__%s" % (a, b))


def filter_cmd(cfg, delta):
    fcmd = [cfg["delta_filter"]]
    if cfg["filter"] != "none":
        fcmd.append("-" + cfg["filter"])
    if cfg["min_identity"] > 0:
        fcmd += ["-i", str(cfg["min_identity"])]
    if cfg["min_aln_len"] > 0:
        fcmd += ["-l", str(cfg["min_aln_len"])]
    fcmd.append(delta)
    return fcmd


def run_filter(cfg, delta, fdelta, lf, steps=None):
    fcmd = filter_cmd(cfg, delta)
    lf.write("# " + " ".join(fcmd) + " > " + fdelta + "\n")
    lf.flush()
    with open(fdelta + ".tmp", "w") as fo:
        rc, rec = run_tracked(fcmd, "delta-filter", stdout=fo, stderr=lf)
    if steps is not None:
        steps.append(rec)
    if rc != 0:
        return rc
    os.replace(fdelta + ".tmp", fdelta)
    with open(fdelta + ".cmd", "w") as f:
        f.write(" ".join(fcmd[1:]) + "\n")
    return 0


def nucmer_cmd(cfg, ga, gb, pre, gpu_dev):
    """nucmer command of a pair for the method of cfg (engine + collinearity
    module, with the options of that engine only)"""
    cmd = [cfg["nucmer"], "--aligner", cfg["aligner"], "-t", str(cfg["threads"]), "-p", pre]
    if cfg["aligner"] == "mummer":
        if cfg.get("chain") and cfg["chain"] != "mgaps":
            cmd += ["--chain", cfg["chain"]]
        if cfg["gpu"]:
            cmd += ["--gpu"]
            if gpu_dev is not None:
                cmd += ["--gpu-devices", str(gpu_dev)]
        if (cfg.get("index") or {}).get(ga["name"]):
            cmd += ["--load", cfg["index"][ga["name"]]]       # the suffix array of the reference, built once
        cmd += cfg.get("nucmer_args", [])
    else:
        if cfg.get("preset"):
            cmd += ["--preset", cfg["preset"]]
        if cfg.get("engine_opts"):
            cmd += ["--engine-opts", cfg["engine_opts"]]
        if cfg["aligner"] == "lastz" and cfg.get("lastz_repeat"):
            cmd += ["--lastz-repeat", cfg["lastz_repeat"]]
        if cfg.get("tmpdir") and cfg["aligner"] == "lastz":
            cmd += ["--tmpdir", cfg["tmpdir"]]
        cmd += cfg.get("alt_args", [])
    cmd += [ga.get("aln_path", ga["path"]), gb.get("aln_path", gb["path"])]
    return cmd


def pair_inputs_key(ga, gb):
    """the checksums of the two genomes, part of the key of an alignment"""
    fa, fb = ga.get("file") or {}, gb.get("file") or {}
    if fa.get("sha256") and fb.get("sha256"):
        return "inputs sha256:%s sha256:%s" % (fa["sha256"], fb["sha256"])
    return None


def write_pair_record(pre, rec):
    rec["written"] = utc_now()
    with open(pre + ".run.json.tmp", "w") as f:
        json.dump(rec, f, indent=1)
    os.replace(pre + ".run.json.tmp", pre + ".run.json")


def run_pair(cfg, ga, gb, devices):
    """Align a pair (nucmer + delta-filter). The alignment of a previous run is reused if its nucmer command and
    the checksums of the two genomes are the same (only the filter is re-run if its options changed). The programs
    run are recorded in PAIR.run.json (run_tracked)."""
    pre = pair_prefix(cfg["out"], ga["name"], gb["name"])
    delta, fdelta, logf = pre + ".delta", pre + ".filter.delta", pre + ".log"
    pair = [ga["name"], gb["name"]]
    kc = nucmer_cmd(cfg, ga, gb, pre, None)[1:]
    if "--load" in kc:                          # a loaded index gives the same alignments as a built one
        li = kc.index("--load")
        kc = kc[:li] + kc[li + 2:]
    ti = kc.index("-t")
    key0 = " ".join(kc[:ti] + kc[ti + 2:])     # the number of threads does not change the result
    ikey = pair_inputs_key(ga, gb)
    key = key0 + (" # " + ikey if ikey else "")
    old_key = open(delta + ".cmd").read().strip() if os.path.isfile(delta + ".cmd") else None
    inputs = [ga.get("file"), gb.get("file")]
    reuse = False
    if not cfg["force"] and old_key is not None and os.path.isfile(delta):
        if old_key == key:
            reuse = True
        elif ikey and old_key == key0:
            # alignment of an earlier version (no checksums in its key): reused if the genomes are older than it
            dm = os.path.getmtime(delta)
            if all(os.path.getmtime(g["path"]) <= dm for g in (ga, gb)):
                reuse = True
                with open(delta + ".cmd", "w") as f:
                    f.write(key + "\n")
    if reuse:
        rec = read_json(pre + ".run.json") if os.path.isfile(pre + ".run.json") else None
        if not isinstance(rec, dict):
            rec = {"pair": pair, "method": cfg["method"], "status": "reused", "inputs": inputs, "steps": []}
        fkey = " ".join(filter_cmd(cfg, delta)[1:])
        if os.path.isfile(fdelta + ".cmd") and open(fdelta + ".cmd").read().strip() == fkey:
            if not os.path.isfile(pre + ".run.json"):
                write_pair_record(pre, rec)
            return {"pair": pair, "status": "cached", "seconds": 0}
        steps = []
        with open(logf, "a") as lf:
            rc = run_filter(cfg, delta, fdelta, lf, steps)
        rec["steps"] = [s for s in rec.get("steps", []) if s.get("step") != "delta-filter"] + steps
        rec["status"] = "re-filtered"
        write_pair_record(pre, rec)
        if rc != 0:
            return {"pair": pair, "status": "failed", "error": "delta-filter failed (see %s)" % logf}
        return {"pair": pair, "status": "re-filtered", "seconds": 0}
    t0 = time.monotonic()
    steps = []
    rec = {"pair": pair, "method": cfg["method"], "status": "running", "inputs": inputs, "steps": steps}
    slot = devices.get() if devices is not None else None
    dev, cpus = slot if isinstance(slot, tuple) else (slot, None)
    try:
        cmd = nucmer_cmd(cfg, ga, gb, pre, dev)
        if cpus:
            cmd = ["taskset", "-c", cpus] + cmd      # the CPUs next to the GPU of this job (--pin-cpus, --cpu-sets)
        with open(logf, "w") as lf:
            lf.write("# " + " ".join(cmd) + "\n")
            lf.flush()
            rc, srec = run_tracked(cmd, "nucmer", stdout=lf, stderr=lf, gpu=cfg["gpu"])
            steps.append(srec)
    finally:
        if devices is not None:
            devices.put(slot)
    if rc != 0:
        rec["status"] = "failed"
        write_pair_record(pre, rec)
        return {"pair": pair, "status": "failed", "error": "nucmer exit status %d (see %s)" % (rc, logf)}
    with open(delta + ".cmd", "w") as f:
        f.write(key + "\n")
    with open(pre + ".time", "w") as f:
        f.write("%.1f\n" % steps[0]["wall_s"])
    with open(logf, "a") as lf:
        rc = run_filter(cfg, delta, fdelta, lf, steps)
    rec["status"] = "done" if rc == 0 else "failed"
    write_pair_record(pre, rec)
    if rc != 0:
        return {"pair": pair, "status": "failed", "error": "delta-filter failed (see %s)" % logf}
    return {"pair": pair, "status": "done", "seconds": round(time.monotonic() - t0, 1)}


# ---------------------------------------------------------------------------
# Alignments and synteny blocks
# ---------------------------------------------------------------------------
class Aln(object):
    __slots__ = ("r", "q", "rs", "re", "qs", "qe", "strand", "idy", "rlen", "qlen")

    def __init__(self, r, q, rs, re_, qs, qe, strand, idy):
        self.r, self.q, self.rs, self.re, self.qs, self.qe = r, q, rs, re_, qs, qe
        self.strand, self.idy = strand, idy
        self.rlen = re_ - rs + 1
        self.qlen = qe - qs + 1


def parse_delta(path):
    """Alignments of a delta file: 1-based inclusive coordinates, query
    coordinates on the forward strand (qs <= qe) and the strand."""
    alns = []
    r = q = None
    with open(path) as f:
        f.readline()
        f.readline()
        for line in f:
            if line.startswith(">"):
                p = line[1:].split()
                r, q = p[0], p[1]
                continue
            p = line.split()
            if len(p) != 7:
                continue
            s1, e1, s2, e2, err = int(p[0]), int(p[1]), int(p[2]), int(p[3]), int(p[4])
            strand = "+" if s2 <= e2 else "-"
            qs, qe = (s2, e2) if strand == "+" else (e2, s2)
            ln = max(e1 - s1 + 1, qe - qs + 1)
            idy = 100.0 * (1.0 - float(err) / ln) if ln > 0 else 0.0
            alns.append(Aln(r, q, min(s1, e1), max(s1, e1), qs, qe, strand, idy))
    return alns


def build_blocks(alns, max_gap, min_block, min_alns=1, lookback=60):
    """Chain the collinear alignments of each (ref seq, query seq, strand)
    into synteny blocks (dynamic programming: aligned length minus a gap
    cost, consecutive alignments at most max_gap apart in both genomes)."""
    groups = defaultdict(list)
    for a in alns:
        groups[(a.r, a.q, a.strand)].append(a)
    blocks = []
    for (r, q, strand), L in groups.items():
        L.sort(key=lambda a: (a.rs, a.re))
        n = len(L)
        score = [0.0] * n
        prev = [-1] * n
        for i in range(n):
            ai = L[i]
            best, bp = float(min(ai.rlen, ai.qlen)), -1
            for j in range(i - 1, max(-1, i - lookback - 1), -1):
                aj = L[j]
                dr = ai.rs - aj.re
                if dr > max_gap:
                    if ai.rs - aj.rs > max_gap + 10 * max_gap:
                        break
                    continue
                dq = (ai.qs - aj.qe) if strand == "+" else (aj.qs - ai.qe)
                ov = 0.5 * min(ai.rlen, aj.rlen, ai.qlen, aj.qlen)
                if dr < -ov or dq < -ov or dq > max_gap:
                    continue
                # no going backwards in the query
                if strand == "+" and ai.qe <= aj.qe:
                    continue
                if strand == "-" and ai.qs >= aj.qs:
                    continue
                gain = min(ai.rlen, ai.qlen) - 0.05 * abs(dr - dq) - 0.01 * max(dr, dq, 0)
                s = score[j] + gain
                if s > best:
                    best, bp = s, j
            score[i], prev[i] = best, bp
        used = [False] * n
        for i in sorted(range(n), key=lambda k: -score[k]):
            if used[i]:
                continue
            chain = []
            k = i
            while k >= 0 and not used[k]:
                used[k] = True
                chain.append(L[k])
                k = prev[k]
            if len(chain) < min_alns:
                continue
            rs = min(a.rs for a in chain)
            re_ = max(a.re for a in chain)
            qs = min(a.qs for a in chain)
            qe = max(a.qe for a in chain)
            if re_ - rs + 1 < min_block or qe - qs + 1 < min_block:
                continue
            al = sum(a.rlen for a in chain)
            idy = sum(a.idy * a.rlen for a in chain) / al if al else 0.0
            blocks.append({"r": r, "rs": rs, "re": re_, "q": q, "qs": qs, "qe": qe, "strand": strand,
                           "n": len(chain), "aligned": al, "idy": round(idy, 2), "_alns": chain})
    blocks.sort(key=lambda b: (b["r"], b["rs"]))
    return blocks


def union_len(intervals):
    tot = 0
    cur_s = cur_e = None
    for s, e in sorted(intervals):
        if cur_e is None or s > cur_e + 1:
            if cur_e is not None:
                tot += cur_e - cur_s + 1
            cur_s, cur_e = s, e
        elif e > cur_e:
            cur_e = e
    if cur_e is not None:
        tot += cur_e - cur_s + 1
    return tot


def coverage(items, key_seq, key_s, key_e, keep=None):
    by = defaultdict(list)
    for it in items:
        sq = key_seq(it)
        if keep is None or sq in keep:
            by[sq].append((key_s(it), key_e(it)))
    return sum(union_len(v) for v in by.values())


def auto_block_params(len_a, len_b):
    g = min(len_a, len_b)
    max_gap = int(min(1000000, max(20000, g * 0.002)))
    min_block = int(min(200000, max(5000, g * 0.0005)))
    return max_gap, min_block


def block_breakpoints(blocks, tol=1000):
    """the breakpoints between synteny blocks, on each genome (on: A, the reference, or B): the alignments of the
    blocks in their order along that genome, a breakpoint where one block gives way to another (a block nested in a
    larger one, as a small inversion, gives two); left: last base of the alignment before, right: first base of the
    alignment after (the breakpoint lies in between: width right - left - 1 bases not placed, negative when they
    overlap); where the two alignments are on the other genome (the base facing the breakpoint, the strand); type:
    translocation (another sequence), inversion (the other strand), transposition (same sequence and strand, out of
    order by more than tol), inversion or insertion (in order, but with other blocks between them on the other
    genome: inversion when one of those is on the other strand), duplication (the two alignments overlap by more
    than tol: a segment aligned to two places). Collinear neighbours (a gap with nothing else aligned in it) are not
    breakpoints."""
    res = []
    # the alignments of the blocks along each genome: what lies between two neighbours on the other genome
    along = {}
    for side in ("A", "B"):
        by = defaultdict(list)
        for k, bl in enumerate(blocks):
            for a in bl.get("_alns") or []:
                by[a.r if side == "A" else a.q].append((a.rs, a.re, k, bl["strand"]) if side == "A" else
                                                       (a.qs, a.qe, k, bl["strand"]))
        for L in by.values():
            L.sort()
        along[side] = dict((sq, ([t[0] for t in L], L, max(t[1] - t[0] for t in L))) for sq, L in by.items())

    def between(side, sq, lo, hi, ks):
        """strands of the blocks (other than ks) aligned inside (lo + tol, hi - tol) of a sequence"""
        if hi - lo <= 2 * tol or sq not in along[side]:
            return set()
        starts, L, mx = along[side][sq]
        out = set()
        for t in L[bisect.bisect_left(starts, lo + tol - mx):bisect.bisect_right(starts, hi - tol)]:
            if t[2] not in ks and t[1] > lo + tol and t[0] < hi - tol:
                out.add(t[3])
        return out
    for on in ("A", "B"):
        segs = []
        for k, bl in enumerate(blocks):
            for a in bl.get("_alns") or []:
                segs.append((a.r, a.rs, a.re, k, a) if on == "A" else (a.q, a.qs, a.qe, k, a))
        segs.sort(key=lambda t: (t[0], t[1], t[2]))
        for (s1, _, _, k1, x), (s2, _, _, k2, y) in zip(segs, segs[1:]):
            if s1 != s2 or k1 == k2:
                continue
            bx, by = blocks[k1], blocks[k2]
            if on == "A":
                left, right = x.re, y.rs
                xo = (x.q, x.qe if x.strand == "+" else x.qs, bx["strand"])
                yo = (y.q, y.qs if y.strand == "+" else y.qe, by["strand"])
            else:
                left, right = x.qe, y.qs
                xo = (x.r, x.re if x.strand == "+" else x.rs, bx["strand"])
                yo = (y.r, y.rs if y.strand == "+" else y.re, by["strand"])
            if right - left - 1 < -tol:
                typ = "duplication"              # the segment is in both blocks: aligned to two places
            elif xo[0] != yo[0]:
                typ = "translocation"
            elif xo[2] != yo[2]:
                typ = "inversion"
            elif (yo[1] - xo[1] if xo[2] == "+" else xo[1] - yo[1]) < -tol:
                typ = "transposition"
            else:
                mid = between("B" if on == "A" else "A", xo[0], min(xo[1], yo[1]), max(xo[1], yo[1]), (k1, k2))
                if not mid:
                    continue
                typ = "inversion" if any(x2 != xo[2] for x2 in mid) else "insertion"
            res.append({"on": on, "seq": s1, "left": left, "right": right, "width": right - left - 1, "type": typ,
                        "l_seq": xo[0], "l_pos": xo[1], "l_strand": xo[2], "r_seq": yo[0], "r_pos": yo[1],
                        "r_strand": yo[2], "l_bp": bx["aligned"], "r_bp": by["aligned"]})
    return res


def write_breakpoints(path, bps, a, b):
    with open(path, "w") as f:
        f.write("#on\tseq\tleft\tright\twidth\ttype\tleft_block_seq\tleft_block_pos\tleft_block_strand\t"
                "right_block_seq\tright_block_pos\tright_block_strand\tleft_block_bp\tright_block_bp\n")
        for x in bps:
            f.write("%s\t%s\t%d\t%d\t%d\t%s\t%s\t%d\t%s\t%s\t%d\t%s\t%d\t%d\n" % (
                a if x["on"] == "A" else b, x["seq"], x["left"], x["right"], x["width"], x["type"], x["l_seq"],
                x["l_pos"], x["l_strand"], x["r_seq"], x["r_pos"], x["r_strand"], x["l_bp"], x["r_bp"]))


def eval_breakpoints(bps, truth, tol=1000):
    """breakpoint intervals on A (block_breakpoints) against true breakpoints [(seq, p)] (p: first base after the
    breakpoint): found (p within an interval widened by tol), the width of the interval found, the distance of p
    to the interval (0 inside)"""
    by = defaultdict(list)
    for x in bps:
        if x["on"] == "A":
            lo, hi = (x["left"] + 1, x["right"]) if x["right"] > x["left"] else (x["right"], x["left"] + 1)
            by[x["seq"]].append((lo, hi, x))
    rows = []
    for s, p in truth:
        best = None
        for lo, hi, x in by.get(s, []):
            d = 0 if lo <= p <= hi else min(abs(p - lo), abs(p - hi))
            if best is None or d < best[0]:
                best = (d, hi - lo, x)
        if best is not None and best[0] <= tol:
            rows.append({"seq": s, "pos": p, "found": True, "distance": best[0], "width": best[2]["width"],
                         "type": best[2]["type"]})
        else:
            rows.append({"seq": s, "pos": p, "found": False, "distance": best[0] if best else None, "width": None,
                         "type": None})
    return rows


def sim_true_breakpoints(d):
    """the breakpoints of the rearrangements of a simulated pair on A: [(seq, first base after the breakpoint)]"""
    res = []
    with open(os.path.join(d, "events.tsv")) as f:
        for line in f:
            if line.startswith("#"):
                continue
            t = line.rstrip("\n").split("\t")
            if t[0] == "inversion":
                res += [(t[1], int(t[2])), (t[3], int(t[4]) + 1)]
            elif t[0] == "translocation":
                res += [(t[1], int(t[2])), (t[3], int(t[4]))]
    return res


# ---------------------------------------------------------------------------
# Display selection of the chromosomes
# ---------------------------------------------------------------------------
def select_chroms(g, args):
    seqs = g["seqs"]
    if args.chroms and g["name"] in args.chroms:
        want = args.chroms[g["name"]]
        lens = dict((n, l) for n, l in seqs)
        sel = [n for n in want if n in lens]
        missing = [n for n in want if n not in lens]
        if missing:
            log("warning: %s: unknown sequences %s" % (g["name"], ", ".join(missing[:5])))
        return sel
    longest = max(l for _, l in seqs)
    min_len = max(args.min_chrom_len, int(args.min_chrom_frac * longest))
    cand = [(n, l) for n, l in seqs if l >= min_len]
    if len(cand) > args.max_chroms:
        keep = set(n for n, _ in sorted(cand, key=lambda x: -x[1])[:args.max_chroms])
        cand = [(n, l) for n, l in cand if n in keep]
    names = [n for n, _ in cand]
    if args.sort_chroms == "length":
        lens = dict(cand)
        names.sort(key=lambda n: -lens[n])
    elif args.sort_chroms == "name":
        def nat(s):
            return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", s)]
        names.sort(key=nat)
    return names


# ---------------------------------------------------------------------------
# SVG helpers
# ---------------------------------------------------------------------------
def esc(s):
    return html.escape(str(s), quote=True)


def fmt_bp(x):
    x = float(x)
    if x >= 1e9:
        return "%.2f Gb" % (x / 1e9)
    if x >= 1e6:
        return "%.2f Mb" % (x / 1e6)
    if x >= 1e3:
        return "%.1f kb" % (x / 1e3)
    return "%d bp" % x


def text_w(s, size):
    return 0.58 * size * len(str(s))


class SVG(object):
    def __init__(self, w, h, title):
        self.w, self.h = w, h
        self.parts = []
        self.title = title

    def add(self, s):
        self.parts.append(s)

    def text(self, x, y, s, size=12, anchor="start", color=INK2, weight="normal", rotate=None, extra=""):
        tr = ' transform="rotate(%g %.1f %.1f)"' % (rotate, x, y) if rotate else ""
        self.add('<text x="%.1f" y="%.1f" font-size="%g" text-anchor="%s" fill="%s" font-weight="%s"%s%s>%s</text>'
                 % (x, y, size, anchor, color, weight, tr, extra, esc(s)))

    def save(self, path):
        with open(path, "w", encoding="utf-8", newline="\n") as f:
            f.write('<?xml version="1.0" encoding="UTF-8"?>\n')
            f.write('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" '
                    'font-family="%s">\n' % (self.w, self.h, self.w, self.h, esc(FONT)))
            f.write("<title>%s</title>\n" % esc(self.title))
            f.write('<rect width="100%%" height="100%%" fill="%s"/>\n' % SURFACE)
            f.write("\n".join(self.parts))
            f.write("\n</svg>\n")


def legend(svg, x, y, items, size=12):
    """items: (color, label); swatches 12x12 with 4px radius ends"""
    cx = x
    for color, lab in items:
        svg.add('<rect x="%.1f" y="%.1f" width="12" height="12" rx="3" fill="%s"/>' % (cx, y - 10, color))
        svg.text(cx + 17, y, lab, size=size, color=INK2)
        cx += 17 + text_w(lab, size) + 22
    return cx


# ---------------------------------------------------------------------------
# Plot model: genomes, chromosomes (order, orientation), blocks of the pairs
# ---------------------------------------------------------------------------
class Track(object):
    def __init__(self, g, chroms):
        self.g = g
        self.name = g["name"]
        self.lens = dict((n, l) for n, l in g["seqs"])
        self.chroms = list(chroms)
        self.flip = set()
        self.x0 = {}
        self.scale = 1.0

    def total(self):
        return sum(self.lens[c] for c in self.chroms)

    def layout(self, x_left, width, gap, scale=None):
        avail = width - gap * max(0, len(self.chroms) - 1)
        self.scale = scale if scale is not None else (avail / float(max(1, self.total())))
        x = x_left
        for c in self.chroms:
            self.x0[c] = x
            x += self.lens[c] * self.scale + gap
        self.x_right = x - gap

    def x(self, c, pos):
        if c not in self.x0:
            return None
        if c in self.flip:
            return self.x0[c] + (self.lens[c] - pos) * self.scale
        return self.x0[c] + pos * self.scale


def oriented_blocks(results, a, b):
    """Blocks between genomes a and b, with a as the reference side"""
    key = "%s__%s" % (a, b)
    if key in results:
        return results[key]["blocks"]
    key = "%s__%s" % (b, a)
    if key in results:
        res = []
        for bl in results[key]["blocks"]:
            res.append({"r": bl["q"], "rs": bl["qs"], "re": bl["qe"], "q": bl["r"], "qs": bl["rs"], "qe": bl["re"],
                        "strand": bl["strand"], "n": bl["n"], "aligned": bl["aligned"], "idy": bl["idy"]})
        return res
    return None


def auto_orient_order(tracks, results, args):
    for k in range(1, len(tracks)):
        top, bot = tracks[k - 1], tracks[k]
        bl = oriented_blocks(results, top.name, bot.name)
        if bl is None:
            continue
        if args.reorder == "auto":
            # order the chromosomes of the lower track by the position of their
            # synteny with the upper track
            pos = defaultdict(float)
            wsum = defaultdict(float)
            topidx = dict((c, i) for i, c in enumerate(top.chroms))
            for b in bl:
                if b["r"] not in topidx or b["q"] not in bot.lens:
                    continue
                w = float(b["aligned"])
                gx = topidx[b["r"]] + (b["rs"] + b["re"]) / 2.0 / top.lens[b["r"]]
                if b["r"] in top.flip:
                    gx = topidx[b["r"]] + 1.0 - (b["rs"] + b["re"]) / 2.0 / top.lens[b["r"]]
                pos[b["q"]] += w * gx
                wsum[b["q"]] += w
            orig = dict((c, i) for i, c in enumerate(bot.chroms))
            bot.chroms.sort(key=lambda c: (0, pos[c] / wsum[c]) if wsum[c] > 0 else (1, orig[c]))
        if args.orient == "auto":
            fw = defaultdict(int)
            rv = defaultdict(int)
            for b in bl:
                if b["r"] not in top.lens or b["q"] not in bot.lens:
                    continue
                same = (b["strand"] == "+") != (b["r"] in top.flip)
                if same:
                    fw[b["q"]] += b["aligned"]
                else:
                    rv[b["q"]] += b["aligned"]
            for c in bot.chroms:
                if rv[c] > fw[c]:
                    bot.flip.add(c)


def chrom_colors(track, palette=SERIES):
    cols = {}
    for i, c in enumerate(track.chroms):
        cols[c] = palette[i] if i < len(palette) else OTHER
    return cols


def ribbon_label(seq):
    """Group chr01, chromosome_1 and 1 for display only. Keep other IDs literal."""
    m = re.fullmatch(r"(?:chr(?:omosome)?[_.-]?)?0*([0-9]+)", seq, re.I)
    return m.group(1) if m else seq


# ---------------------------------------------------------------------------
# Karyotype plot
# ---------------------------------------------------------------------------
def plot_karyotype(path, tracks, results, args):
    palette = RIBBON_PALETTES[getattr(args, "ribbon_palette", "classic")]
    n = len(tracks)
    W = args.width
    left = max(110, max(text_w(t.name, 14) for t in tracks) + 30)
    right = 40
    top_margin = 70
    track_gap = args.track_gap
    bar_h = 18
    H = int(top_margin + (n - 1) * track_gap + bar_h + 80)
    svg = SVG(W, H, "Synteny karyotype: " + " / ".join(t.name for t in tracks))
    gap = args.chrom_gap
    pw = W - left - right
    common = None
    if args.same_scale:
        common = min((pw - gap * max(0, len(t.chroms) - 1)) / float(max(1, t.total())) for t in tracks)
    for t in tracks:
        t.layout(left, pw, gap, common)
    ys = [top_margin + k * track_gap for k in range(n)]

    svg.text(left, 30, args.title or "Synteny between %d genomes" % n, size=17, color=INK, weight="600")
    if args.color_by == "strand":
        legend(svg, left, 54, [(palette[0], "collinear"), (palette[1], "inverted")])
    elif args.color_by == "label":
        legend(svg, left, 54, zip(palette, ("same label (+)", "same label (-)",
                                            "different labels (+)", "different labels (-)")))
    else:
        svg.text(left, 54, "ribbons colored by the chromosomes of %s (%d colors, then gray), followed through the tracks; "
                 "inverted blocks outlined" % (tracks[0].name, len(palette)), size=12, color=INK2)

    # Ribbons. With --color-by chrom, the chromosomes of the first track are
    # painted and the colors are propagated down the tracks through the
    # synteny blocks (each block takes the color painted over most of its
    # upper side, and paints its lower side).
    highlight = set(args.highlight or [])
    svg.add('<g id="ribbons">')
    n_ribbons = 0
    paint = defaultdict(list)  # chromosome of the current upper track -> [(start, end, color)]
    for c, col in chrom_colors(tracks[0], palette).items():
        paint[c].append((1, tracks[0].lens[c], col))

    def painted(c, s, e):
        cov = defaultdict(int)
        for ps, pe, col in paint.get(c, []):
            o = min(e, pe) - max(s, ps) + 1
            if o > 0:
                cov[col] += o
        return max(cov.items(), key=lambda kv: kv[1])[0] if cov else OTHER

    for k in range(n - 1):
        A, B = tracks[k], tracks[k + 1]
        bl = oriented_blocks(results, A.name, B.name)
        next_paint = defaultdict(list)
        if bl is None:
            paint = next_paint
            continue
        yt = ys[k] + bar_h + 1
        yb = ys[k + 1] - 1
        ym = (yt + yb) / 2.0
        items = []
        for b in bl:
            xa1, xa2 = A.x(b["r"], b["rs"] - 1), A.x(b["r"], b["re"])
            if xa1 is None or B.x(b["q"], 0) is None:
                continue
            if b["strand"] == "+":
                p1, p2 = B.x(b["q"], b["qs"] - 1), B.x(b["q"], b["qe"])
            else:
                p1, p2 = B.x(b["q"], b["qe"]), B.x(b["q"], b["qs"] - 1)
            inverted = (xa2 - xa1) * (p2 - p1) < 0
            items.append((inverted, b, xa1, xa2, p1, p2))
        # collinear first, inverted on top
        items.sort(key=lambda it: (it[0], -it[1]["aligned"]))
        for inverted, b, xa1, xa2, p1, p2 in items:
            if args.color_by == "chrom":
                color = painted(b["r"], b["rs"], b["re"])
                next_paint[b["q"]].append((b["qs"], b["qe"], color))
            elif args.color_by == "label":
                different = ribbon_label(b["r"]) != ribbon_label(b["q"])
                color = palette[2 * different + inverted]
            else:
                color = palette[1] if inverted else palette[0]
            hl = (not highlight) or (b["r"] in highlight) or (b["q"] in highlight)
            op = args.ribbon_opacity if hl else 0.12
            if highlight and not hl:
                color = OTHER
            # minimum visible width
            if abs(xa2 - xa1) < 0.6:
                xa2 = xa1 + (0.6 if xa2 >= xa1 else -0.6)
            if abs(p2 - p1) < 0.6:
                p2 = p1 + (0.6 if p2 >= p1 else -0.6)
            d = ("M%.1f,%.1f C%.1f,%.1f %.1f,%.1f %.1f,%.1f L%.1f,%.1f C%.1f,%.1f %.1f,%.1f %.1f,%.1f Z"
                 % (xa1, yt, xa1, ym, p1, ym, p1, yb, p2, yb, p2, ym, xa2, ym, xa2, yt))
            stroke = ""
            if args.color_by == "chrom" and inverted:
                stroke = ' stroke="%s" stroke-width="0.8"' % INK2
            tip = ("%s %s:%s-%s ↔ %s %s:%s-%s (%s), %s aligned in %d alignments, %.1f%% identity"
                   % (A.name, b["r"], fmt_bp(b["rs"]), fmt_bp(b["re"]), B.name, b["q"], fmt_bp(b["qs"]),
                      fmt_bp(b["qe"]), "inverted" if inverted else "collinear", fmt_bp(b["aligned"]), b["n"],
                      b["idy"]))
            svg.add('<path d="%s" fill="%s" fill-opacity="%.2f"%s><title>%s</title></path>'
                    % (d, color, op, stroke, esc(tip)))
            n_ribbons += 1
        paint = next_paint
    svg.add("</g>")

    # Chromosome tracks: labels inside the bars when they fit, else rotated
    # outside the first / last track (tooltips everywhere)
    for k, t in enumerate(tracks):
        y = ys[k]
        svg.text(left - 16, y + bar_h - 3, t.name, size=14, anchor="end", color=INK, weight="600")
        svg.text(left - 16, y + bar_h + 12, fmt_bp(t.total()), size=10, anchor="end", color=MUTED)
        for c in t.chroms:
            x0 = t.x0[c]
            w = max(1.0, t.lens[c] * t.scale)
            flipped = c in t.flip
            tip = "%s %s: %s%s" % (t.name, c, fmt_bp(t.lens[c]), " (shown reverse complemented)" if flipped else "")
            svg.add('<rect x="%.1f" y="%.1f" width="%.1f" height="%d" rx="%g" fill="%s" stroke="%s" '
                    'stroke-width="0.8"><title>%s</title></rect>'
                    % (x0, y, w, bar_h, min(4, w / 2), CHROM_FILL, CHROM_STROKE, esc(tip)))
            lab = c + ("\u2032" if flipped else "")
            if text_w(lab, 10) <= w - 6:
                svg.text(x0 + w / 2, y + bar_h / 2.0 + 3.6, lab, size=10, anchor="middle", color=INK,
                         extra=' pointer-events="none"')
            elif k == 0:
                svg.text(x0 + w / 2 + 3, y - 4, lab, size=9, anchor="start", color=INK2, rotate=-60)
            elif k == n - 1:
                svg.text(x0 + w / 2 - 3, y + bar_h + 6, lab, size=9, anchor="end", color=INK2, rotate=-60)
    if args.same_scale and tracks:
        t = tracks[-1]
        unit = nice_unit(t.total())
        sb = unit * t.scale
        sx, sy = W - right - sb, H - 16
        svg.add('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1.5"/>'
                % (sx, sy, sx + sb, sy, MUTED))
        svg.text(sx - 6, sy + 4, fmt_bp(unit), size=10, anchor="end", color=MUTED)
    if any(t.flip for t in tracks):
        svg.text(left, H - 12, "\u2032 sequence shown reverse complemented", size=10, color=MUTED)
    svg.save(path)
    return n_ribbons


def nice_unit(total):
    target = total / 10.0
    p = 10 ** int(math.floor(math.log10(max(1, target))))
    for m in (1, 2, 5, 10):
        if m * p >= target:
            return m * p
    return 10 * p


# ---------------------------------------------------------------------------
# Dot plot
# ---------------------------------------------------------------------------
# identity: lightness (light = low, dark = high), strand as drawn: hue. Same
# OKLab lightness at each step of the two ramps; light ends still visible on
# the surface
DOT_FWD_RAMP = SEQ_RAMP[4:]
DOT_REV_RAMP = ["#fb7744", "#eb6834", "#da5821", "#c94908", "#b34008", "#9e3705", "#892e01", "#752602", "#611e00"]
DOT_NOVEL, DOT_PRIVATE = INK2, OTHER   # private regions along the axes (lightness, not hue: strand colors)


def natural_key(s):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", s)]


class DotAxis(object):
    """Sequences (or regions of sequences) of a genome along one axis of a dot
    plot, in order, some shown reverse complemented. Coordinates are in edge
    space: base p (1-based) spans [p - 1, p]."""

    def __init__(self, name, items, lens=None):
        self.name = name
        self.items = [(s, int(a), int(b), bool(f)) for s, a, b, f in items]   # (seq, start, end, flip)
        self.lens = lens or {}
        self.at = {}
        x = 0
        for seq, s, e, fl in self.items:
            self.at[seq] = (s, e, x, fl)
            x += e - s + 1
        self.total = max(1, x)

    def whole(self, seq):
        s, e, _, _ = self.at[seq]
        return s == 1 and (seq not in self.lens or e >= self.lens[seq])

    def coord(self, seq, c):
        """axis coordinate (bp from the origin) of edge coordinate c of seq"""
        s, e, x, fl = self.at[seq]
        return x + (e - c if fl else c - (s - 1))

    def span(self, seq, lo, hi):
        """axis interval of the edge interval [lo, hi] of seq, clipped; None if outside"""
        r = self.at.get(seq)
        if r is None:
            return None
        s, e = r[0], r[1]
        lo, hi = max(lo, s - 1), min(hi, e)
        if lo >= hi:
            return None
        a, b = self.coord(seq, lo), self.coord(seq, hi)
        return (a, b) if a <= b else (b, a)

    def label(self, seq):
        s, e, _, fl = self.at[seq]
        txt = seq if self.whole(seq) else "%s:%s-%s" % (seq, fmt_pos(s), fmt_pos(e))
        return txt + (" (-)" if fl else "")


def fmt_pos(p):
    """compact position: 1500000 -> 1.5M"""
    for d, u in ((1e9, "G"), (1e6, "M"), (1e3, "k")):
        if p >= d and p % (d / 100) == 0:
            return ("%.2f" % (p / d)).rstrip("0").rstrip(".") + u
    return "%d" % p


def parse_pos(s):
    s = s.strip().replace("_", "")
    m = re.match(r"^(\d+(?:\.\d+)?)([kKmMgG]?)[bB]?$", s)
    if not m:
        raise ValueError(s)
    return int(round(float(m.group(1)) * {"": 1, "k": 1e3, "m": 1e6, "g": 1e9}[m.group(2).lower()]))


def parse_regions(spec, lens, what):
    """'chr1,chr2:1-5M,chr3:2000000-' -> [(seq, start, end)] for the sequences
    of a genome (lens); a sequence name containing ':' is taken as is"""
    res = []
    for it in [x.strip() for x in spec.split(",") if x.strip()]:
        if it in lens:
            res.append((it, 1, lens[it]))
            continue
        if ":" not in it:
            die("%s: sequence '%s' not found (%s%s)" % (what, it, ", ".join(list(lens)[:8]),
                                                      ", ..." if len(lens) > 8 else ""))
        seq, rg = it.rsplit(":", 1)
        if seq not in lens:
            die("%s: sequence '%s' not found (%s%s)" % (what, seq, ", ".join(list(lens)[:8]),
                                                      ", ..." if len(lens) > 8 else ""))
        try:
            a, b = rg.split("-", 1)
            s = parse_pos(a) if a.strip() else 1
            e = parse_pos(b) if b.strip() else lens[seq]
        except ValueError:
            die("%s: bad region '%s' (SEQ, SEQ:START-END, SEQ:START-, SEQ:-END; positions as 1500000 or 1.5M)"
                % (what, it))
        s, e = max(1, s), min(lens[seq], e)
        if s >= e:
            die("%s: empty region '%s' (sequence length %d)" % (what, it, lens[seq]))
        res.append((seq, s, e))
    return res


def dot_map(a, X, Y, swap=False):
    """End points of an alignment in the axis coordinates of a dot plot,
    clipped to the regions shown: (x0, y0, x1, y1), or None. swap: the
    query along X (and the reference along Y)"""
    if a.strand == "+":
        q0, q1 = a.qs - 1, a.qe
    else:
        q0, q1 = a.qe, a.qs - 1
    if swap:
        sx, sy, x0, x1, y0, y1 = a.q, a.r, q0, q1, a.rs - 1, a.re
    else:
        sx, sy, x0, x1, y0, y1 = a.r, a.q, a.rs - 1, a.re, q0, q1
    ix, iy = X.at.get(sx), Y.at.get(sy)
    if ix is None or iy is None:
        return None
    t0, t1 = 0.0, 1.0
    for u0, u1, it in ((x0, x1, ix), (y0, y1, iy)):
        lo, hi = it[0] - 1, it[1]
        if lo <= min(u0, u1) and max(u0, u1) <= hi:
            continue
        d = float(u1 - u0)
        if d == 0:
            return None
        ta, tb = (lo - u0) / d, (hi - u0) / d
        if ta > tb:
            ta, tb = tb, ta
        t0, t1 = max(t0, ta), min(t1, tb)
        if t0 >= t1:
            return None
    if t0 > 0 or t1 < 1:
        x0, x1 = x0 + t0 * (x1 - x0), x0 + t1 * (x1 - x0)
        y0, y1 = y0 + t0 * (y1 - y0), y0 + t1 * (y1 - y0)
    return X.coord(sx, x0), Y.coord(sy, y0), X.coord(sx, x1), Y.coord(sy, y1)


def dot_layout(X, Y, alns, swap=False):
    """Order and orient the sequences of Y after their alignments with X:
    by the weighted median position of their alignments along X, reverse
    complemented when most of their aligned bases are on the reverse strand
    of the X sequence as shown. Sequences without alignments go last."""
    pos = defaultdict(list)
    orient = defaultdict(float)
    for a in alns:
        sx, sy = (a.q, a.r) if swap else (a.r, a.q)
        if sx not in X.at or sy not in Y.at:
            continue
        if swap:
            ab = X.span(sx, a.qs - 1, a.qe)
        else:
            ab = X.span(sx, a.rs - 1, a.re)
        if ab is None:
            continue
        w = float(a.rlen)
        pos[sy].append(((ab[0] + ab[1]) / 2.0, w))
        same = (a.strand == "+") != X.at[sx][3]
        orient[sy] += w if same else -w
    order = []
    for k, (seq, s, e, fl) in enumerate(Y.items):
        L = sorted(pos.get(seq, []))
        if L:
            half, acc, med = sum(w for _, w in L) / 2.0, 0.0, L[-1][0]
            for p, w in L:
                acc += w
                if acc >= half:
                    med = p
                    break
            order.append((0, med, k, (seq, s, e, orient[seq] < 0)))
        else:
            order.append((1, 0, k, (seq, s, e, fl)))
    order.sort()
    return DotAxis(Y.name, [t[3] for t in order], Y.lens)


def restrict_axis(X, Y, alns, opts, swap=False, free="y"):
    """Zoom on one genome only: keep the sequences of the other (free) axis
    that have alignments in the regions shown"""
    segs = dot_segments(alns, X, Y, opts, swap)
    if free == "y":
        keep = set((a.r if swap else a.q) for _, _, _, _, a in segs)
        items = [it for it in Y.items if it[0] in keep]
        return X, DotAxis(Y.name, items, Y.lens) if items else Y
    keep = set((a.q if swap else a.r) for _, _, _, _, a in segs)
    items = [it for it in X.items if it[0] in keep]
    return DotAxis(X.name, items, X.lens) if items else X, Y


def axis_ticks(lo, hi, px):
    """tick positions (edge coordinates) in [lo, hi] for an item px pixels long"""
    n = max(2, int(px / 110))
    span = hi - lo
    if span <= 0:
        return []
    raw = span / float(n)
    p10 = 10 ** math.floor(math.log10(raw))
    step = next(m * p10 for m in (1, 2, 2.5, 5, 10) if m * p10 >= raw)
    t = math.ceil(lo / step) * step
    res = []
    while t <= hi + 1e-9:
        res.append(t)
        t += step
    return res


def tick_label(v, unit):
    d = {"Mb": 1e6, "kb": 1e3, "bp": 1}[unit]
    return ("%.3f" % (v / d)).rstrip("0").rstrip(".")


def dot_identity_range(idys):
    """color range of the identities: [lo, hi] around the 5th and 99th
    percentiles (weighted by length): a few windows over indels do not
    stretch it"""
    if not idys:
        return 90.0, 100.0
    idys = sorted(idys)
    tot = sum(w for _, w in idys)
    acc, lo, hi = 0.0, idys[0][0], idys[-1][0]
    for v, w in idys:
        acc += w
        if acc >= 0.05 * tot:
            lo = v
            break
    acc = 0.0
    for v, w in idys:
        acc += w
        if acc >= 0.99 * tot:
            hi = v
            break
    lo, hi = math.floor(lo), min(100.0, math.ceil(hi))
    if hi - lo < 2:
        lo = max(0.0, hi - 2)
    return float(lo), float(hi)


def dot_segments(alns, X, Y, opts, swap=False):
    """alignments kept by the filters, mapped: [(x0, y0, x1, y1, aln)]"""
    res = []
    min_len, min_idy = getattr(opts, "dot_min_len", 0) or 0, getattr(opts, "dot_min_idy", 0) or 0
    for a in alns:
        if a.rlen < min_len or a.idy < min_idy:
            continue
        m = dot_map(a, X, Y, swap)
        if m:
            res.append(m + (a,))
    return res


def load_seqs(path, names):
    """{name: upper case sequence} of some sequences of a FASTA file"""
    res = {}
    for nm, sq in stream_fasta(path):
        if nm in names:
            res[nm] = sq.upper()
            if len(res) == len(names):
                break
    return res


def local_identity(dalns, seqs_r, seqs_q, window):
    """Alignments (DeltaAln) split in windows of about `window` bp of the
    reference, the identity of each window computed from the sequences
    (mismatches and indel bases / aligned columns): [Aln]"""
    np_ = _np
    cache = {}

    def seq_of(seqs, name, rc=False):
        k = (id(seqs), name, rc)
        if k not in cache:
            sq = seqs.get(name)
            if sq is not None and rc:
                sq = sq.translate(COMP)[::-1]
            if sq is not None and np_ is not None:
                sq = np_.frombuffer(sq.encode("ascii", "replace"), dtype=np_.uint8)
            cache[k] = sq
        return cache[k]

    def mism(a, b):
        if np_ is not None:
            return int(np_.count_nonzero(a != b))
        return sum(map(operator.ne, a, b))
    out = []
    for d in dalns:
        rev = d.reverse()
        R, Q = seq_of(seqs_r, d.r), seq_of(seqs_q, d.q, rev)
        strand = "-" if rev else "+"
        if R is None or Q is None:
            out.append(Aln(d.r, d.q, d.s1, d.e1, min(d.s2, d.e2), max(d.s2, d.e2), strand, round(d.idy, 2)))
            continue
        lq = len(Q)
        span = d.e1 - d.s1 + 1
        nch = max(1, int(round(span / float(window))))
        step = span / float(nch)
        bounds = [d.s1 + int(round(k * step)) for k in range(nch)] + [d.e1 + 1]
        cols, err = [0] * nch, [0] * nch
        chunk = lambda pos: min(nch - 1, max(0, bisect.bisect_right(bounds, pos) - 1))
        pr = pq = None
        for rs, qo, ln in zip(d.rseg, d.qseg, d.lens):
            if pr is not None:
                gap = max(0, rs - pr) + max(0, qo - pq)          # bases of the reference and query gaps
                if gap:
                    k = chunk(rs)
                    cols[k] += gap
                    err[k] += gap
            pr, pq = rs + ln, qo + ln
            a = rs
            while a < rs + ln:
                k = chunk(a)
                b = min(rs + ln, max(a + 1, bounds[k + 1]))
                n = b - a
                o = qo + (a - rs)
                q0 = (lq - d.s2 + o) if rev else (d.s2 - 1 + o)
                if a - 1 + n <= len(R) and q0 >= 0 and q0 + n <= lq:
                    err[k] += mism(R[a - 1:a - 1 + n], Q[q0:q0 + n])
                    cols[k] += n
                a = b
        for k in range(nch):
            ca, cb = bounds[k], bounds[k + 1] - 1
            if cb < ca:
                continue
            q1, q2 = d.ref_to_qry(ca), d.ref_to_qry(cb)
            idy = 100.0 * (1.0 - err[k] / float(cols[k])) if cols[k] else d.idy
            out.append(Aln(d.r, d.q, ca, cb, min(q1, q2), max(q1, q2), strand, round(idy, 2)))
    return out


DOT_AUTO_LOCAL_MAX = 500000000     # --dot-identity auto: windows when both genomes shown are smaller


def dot_local(opts, delta, ref_fa, qry_fa, X, Y, swap=False):
    """local identity windows of the alignments of a dot plot, from the
    sequences: (chunks, window), or (None, None) for the identity of the
    whole alignments"""
    mode = getattr(opts, "dot_identity", "auto")
    if mode == "alignment" or not delta or not os.path.isfile(delta):
        return None, None
    if not (ref_fa and qry_fa and os.path.isfile(ref_fa) and os.path.isfile(qry_fa)):
        if mode == "local":
            log("warning: --dot-identity local: FASTA files not found (%s, %s): identity of the whole alignments"
                % (ref_fa, qry_fa))
        return None, None
    if mode == "auto" and X.total + Y.total > DOT_AUTO_LOCAL_MAX:
        log("dot plot %s vs %s: identity of the whole alignments (large genomes; --dot-identity local for the "
            "identity in windows)" % (X.name, Y.name))
        return None, None
    min_len, min_idy = getattr(opts, "dot_min_len", 0) or 0, getattr(opts, "dot_min_idy", 0) or 0
    on = (lambda d: d.q in X.at and d.r in Y.at) if swap else (lambda d: d.r in X.at and d.q in Y.at)
    dalns = [d for d in parse_delta_full(delta) if d.e1 - d.s1 + 1 >= min_len and d.idy >= min_idy and on(d)]
    if not dalns:
        return None, None
    window = getattr(opts, "dot_window", 0) or max(100, int(X.total / (opts.dot_size / 3.0)))
    names_r, names_q = set(d.r for d in dalns), set(d.q for d in dalns)
    if os.path.abspath(ref_fa) == os.path.abspath(qry_fa):
        seqs_r = seqs_q = load_seqs(ref_fa, names_r | names_q)
    else:
        seqs_r, seqs_q = load_seqs(ref_fa, names_r), load_seqs(qry_fa, names_q)
    return local_identity(dalns, seqs_r, seqs_q, window), window


def dot_color_index(idy, lo, hi):
    t = min(1.0, max(0.0, (idy - lo) / (hi - lo))) if hi > lo else 1.0
    return int(round(t * (len(DOT_FWD_RAMP) - 1)))


def dot_colorf(mode, lo, hi):
    """color of a mapped alignment: identity mode = hue for the strand as
    drawn (blue forward, orange reverse), lightness for the identity"""
    if mode == "strand":
        return lambda x0, y0, x1, y1, a: FORWARD if (x1 - x0) * (y1 - y0) >= 0 else REVERSE

    def f(x0, y0, x1, y1, a):
        ramp = DOT_FWD_RAMP if (x1 - x0) * (y1 - y0) >= 0 else DOT_REV_RAMP
        return ramp[dot_color_index(a.idy, lo, hi)]
    return f


def identity_legend_text(lo, hi, window=None):
    return "identity %s%% (light) to %s%% (dark)%s" % (fmt_idy(lo), fmt_idy(hi),
                                                      ", %s windows" % fmt_bp(window) if window else "")


def identity_legend(svg, x, y, lo, hi, size=11, window=None):
    """forward ramp, reverse ramp, identity range; returns the end x"""
    for lab, ramp in (("forward", DOT_FWD_RAMP), ("reverse", DOT_REV_RAMP)):
        svg.text(x, y, lab, size=size, color=INK2)
        x += text_w(lab, size) + 6
        for c in ramp:
            svg.add('<rect x="%.1f" y="%.1f" width="9" height="11" fill="%s"/>' % (x, y - 9.5, c))
            x += 9
        x += 14
    txt = identity_legend_text(lo, hi, window)
    svg.text(x, y, txt, size=size, color=MUTED)
    return x + text_w(txt, size)


def identity_legend_width(lo, hi, size=11, window=None):
    return (text_w("forward", size) + text_w("reverse", size) + 2 * (6 + 9 * 9 + 14) +
            text_w(identity_legend_text(lo, hi, window), size))


def fmt_idy(v):
    return ("%.1f" % v).rstrip("0").rstrip(".")


DOT_DRAW_ORDER = [FORWARD, REVERSE] + [c for pair in zip(DOT_FWD_RAMP, DOT_REV_RAMP) for c in pair]


def draw_segments(svg, segs, px, py, colorf, lw):
    """segments grouped by color (low identity first, inversions over
    collinear), duplicates at half-pixel resolution dropped"""
    by = defaultdict(set)
    for x0, y0, x1, y1, a in segs:
        by[colorf(x0, y0, x1, y1, a)].add((round(px(x0) * 2), round(py(y0) * 2), round(px(x1) * 2), round(py(y1) * 2)))
    rank = dict((c, k) for k, c in enumerate(DOT_DRAW_ORDER))
    for color in sorted(by, key=lambda c: (rank.get(c, -1), c)):
        d = ["M%g %gL%g %g" % (u0 / 2.0, v0 / 2.0, u1 / 2.0, v1 / 2.0) for u0, v0, u1, v1 in sorted(by[color])]
        svg.add('<g stroke="%s" stroke-width="%.2f" stroke-linecap="round" fill="none" pointer-events="none">'
                % (color, lw))
        for i in range(0, len(d), 2000):
            svg.add('<path d="%s"/>' % "".join(d[i:i + 2000]))
        svg.add("</g>")
    return sum(len(v) for v in by.values())


def weighted_median(vals):
    """vals: [(value, weight)]"""
    vals = sorted(vals)
    half, acc = sum(w for _, w in vals) / 2.0, 0.0
    for v, w in vals:
        acc += w
        if acc >= half:
            return v
    return vals[-1][0] if vals else 0.0


def covered(iv):
    """total length of the union of [a, b] intervals"""
    tot, cur_a, cur_b = 0.0, None, None
    for a, b in sorted(iv):
        if cur_b is None or a > cur_b:
            if cur_b is not None:
                tot += cur_b - cur_a
            cur_a, cur_b = a, b
        else:
            cur_b = max(cur_b, b)
    if cur_b is not None:
        tot += cur_b - cur_a
    return tot


def dot_summary(X, Y, segs):
    """alignments drawn, bases of each axis covered, identity (mean and
    median weighted by the alignment length)"""
    bp = sum(s[4].rlen for s in segs)
    cx = covered([(min(s[0], s[2]), max(s[0], s[2])) for s in segs])
    cy = covered([(min(s[1], s[3]), max(s[1], s[3])) for s in segs])
    return {"n": len(segs), "bp": bp, "cov_x": cx, "cov_y": cy,
            "mean": sum(s[4].idy * s[4].rlen for s in segs) / bp if bp else 0.0,
            "median": weighted_median([(s[4].idy, s[4].rlen) for s in segs]) if segs else 0.0}


def aln_tip(a, X, Y, swap):
    """tooltip of one alignment"""
    xr, yr = ((a.q, a.qs, a.qe), (a.r, a.rs, a.re)) if swap else ((a.r, a.rs, a.re), (a.q, a.qs, a.qe))
    return "%s %s:%s-%s / %s %s:%s-%s, %s strand, %s, %.2f%% identity" % (
        X.name, xr[0], "{:,}".format(xr[1]), "{:,}".format(xr[2]), Y.name, yr[0], "{:,}".format(yr[1]),
        "{:,}".format(yr[2]), "same" if a.strand == "+" else "opposite", fmt_bp(a.rlen), a.idy)


DOT_NOFILTER = argparse.Namespace(dot_min_len=0, dot_min_idy=0)


def draw_dotplot(path, X, Y, alns, opts, title=None, note=None, blocks=None, tracks=None, swap=False, local=None,
                 window=None):
    """Dot plot of the alignments between the genomes of axes X (horizontal)
    and Y (vertical), with an identity panel under it (identity of each
    alignment along X, distribution at the right). opts: dot_size, dot_line,
    dot_aspect, dot_color (identity / strand), dot_min_len, dot_min_idy,
    dot_panel (identity / none), dot_hover (alignments with a tooltip).
    blocks: synteny blocks to outline; tracks: {"x": [(seq, start, end,
    novel fraction)], "y": [...]} private regions along the axes. Returns
    the number of alignments drawn. local: the alignments split in windows
    with their own identity (local_identity), drawn instead of the whole
    alignments (colors, identity panel)."""
    size = opts.dot_size
    segs = dot_segments(alns, X, Y, opts, swap)
    dsegs = dot_segments(local, X, Y, DOT_NOFILTER, swap) if local is not None else segs
    mode = getattr(opts, "dot_color", "identity")
    lo, hi = dot_identity_range([(s[4].idy, s[4].rlen) for s in dsegs])
    colorf = dot_colorf(mode, lo, hi)
    panel = getattr(opts, "dot_panel", "identity") == "identity" and bool(dsegs)
    st = dot_summary(X, Y, segs)
    nx, ny = len(X.items), len(Y.items)
    xt, yt = nx <= 4, ny <= 4                     # position ticks when few sequences
    maxe = lambda A: max(e for _, _, e, _ in A.items)
    unit_x = "Mb" if maxe(X) >= 2e6 else ("kb" if maxe(X) >= 2e3 else "bp")
    unit_y = "Mb" if maxe(Y) >= 2e6 else ("kb" if maxe(Y) >= 2e3 else "bp")
    rug = 14 if tracks else 0
    lab_y = max([text_w(Y.label(s), 10) for s, _, _, _ in Y.items] + [20])
    tick_w = 34
    left = int(rug + tick_w + 10 + 16 + 30) if yt else int(min(200, max(lab_y + 16, 48) + rug + 30))
    top = 96
    pw = size
    ph = int(size * max(0.35, min(2.5, Y.total / float(X.total)))) if opts.dot_aspect else size
    PH, pgap, hist_w = (120, 16, 84) if panel else (0, 0, 0)
    rot = [text_w(X.label(sq), 10) for sq, s, e, _ in X.items
           if (e - s + 1) * pw / float(X.total) >= 8 and text_w(X.label(sq), 10) >= (e - s + 1) * pw / float(X.total) - 2]
    bottom = int(rug + pgap + PH + (16 if xt else 0) + (min(130, max(rot) * 0.87 + 8) if rot else 14) + 22 + 30)
    right = 30 + (hist_w + 18 if panel else 0)
    ttl = title or "%s vs %s" % (X.name, Y.name)
    if note is None:
        note = "%d alignment%s%s · %s: %s aligned (%.1f%%) · %s: %s aligned (%.1f%%) · alignment identity: " \
               "mean %.2f%%, median %.2f%%" % (
            st["n"], "" if st["n"] == 1 else "s",
            (" >= %s" % fmt_bp(opts.dot_min_len)) if getattr(opts, "dot_min_len", 0) else "",
            X.name, fmt_bp(st["cov_x"]), 100.0 * st["cov_x"] / X.total, Y.name, fmt_bp(st["cov_y"]),
            100.0 * st["cov_y"] / Y.total, st["mean"], st["median"])
    leg_w = identity_legend_width(lo, hi, window=window) if mode != "strand" else 200
    if tracks:
        leg_w += 30 + text_w("private regions:", 11) + 8 + 2 * 29 + text_w("novel", 11) + \
            text_w("similar sequence elsewhere", 11)
    W = max(left + pw + right, int(left + text_w(note, 11) + 30), int(left + leg_w + 30))
    H = top + ph + bottom
    svg = SVG(W, H, ttl)
    sxp, syp = pw / float(X.total), ph / float(Y.total)
    px = lambda v: left + v * sxp
    py = lambda v: top + ph - v * syp
    svg.text(left, 26, ttl, size=16, color=INK, weight="600")
    svg.text(left, 48, note, size=11, color=MUTED)
    if mode != "strand":
        lx = identity_legend(svg, left, 74, lo, hi, window=window) + 26
    else:
        lx = legend(svg, left, 74, [(FORWARD, "forward"), (REVERSE, "reverse")], size=11)
    if tracks:
        svg.text(lx, 74, "private regions:", size=11, color=MUTED)
        legend(svg, lx + text_w("private regions:", 11) + 8, 74,
               [(DOT_NOVEL, "novel"), (DOT_PRIVATE, "similar sequence elsewhere")], size=11)
    svg.add('<rect x="%d" y="%d" width="%d" height="%d" fill="none" stroke="%s" stroke-width="1"/>'
            % (left, top, pw, ph, AXIS))
    for seq, s, e, fl in X.items[1:]:
        g = px(X.at[seq][2])
        svg.add('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="%s" stroke-width="1"/>' % (g, top, g, top + ph, GRID))
    for seq, s, e, fl in Y.items[1:]:
        g = py(Y.at[seq][2])
        svg.add('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="%s" stroke-width="1"/>' % (left, g, left + pw, g, GRID))
    # hover: one cell per pair of sequences with alignments
    cell = defaultdict(lambda: [0, 0, 0.0])
    for x0, y0, x1, y1, a in segs:
        cc = cell[(a.q, a.r) if swap else (a.r, a.q)]
        cc[0] += 1
        cc[1] += a.rlen
        cc[2] += a.idy * a.rlen
    svg.add('<g fill="#000000" fill-opacity="0" pointer-events="all">')
    for (ca, cb), (n, bp, wi) in sorted(cell.items()):
        sa, sb = X.at[ca], Y.at[cb]
        svg.add('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f"><title>%s %s × %s %s: %d alignment%s, %s, '
                '%.2f%% identity</title></rect>'
                % (px(sa[2]), py(sb[2] + sb[1] - sb[0] + 1), (sa[1] - sa[0] + 1) * sxp, (sb[1] - sb[0] + 1) * syp,
                   esc(X.name), esc(X.label(ca)), esc(Y.name), esc(Y.label(cb)), n, "" if n == 1 else "s", fmt_bp(bp),
                   wi / bp if bp else 0))
    svg.add("</g>")
    # synteny blocks
    if blocks:
        svg.add('<g fill="%s" fill-opacity="0.07" stroke="%s" stroke-width="1" stroke-dasharray="3 2" '
                'pointer-events="none">' % (INK2, MUTED))
        for b in blocks:
            if swap:
                u, v = X.span(b["q"], b["qs"] - 1, b["qe"]), Y.span(b["r"], b["rs"] - 1, b["re"])
            else:
                u, v = X.span(b["r"], b["rs"] - 1, b["re"]), Y.span(b["q"], b["qs"] - 1, b["qe"])
            if u and v:
                svg.add('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f"/>'
                        % (px(u[0]), py(v[1]), max(1.0, (u[1] - u[0]) * sxp), max(1.0, (v[1] - v[0]) * syp)))
        svg.add("</g>")
    # alignments (or their windows), then a tooltip for each of the longest ones
    draw_segments(svg, dsegs, px, py, colorf, opts.dot_line)
    nh = getattr(opts, "dot_hover", 2000)
    if nh and segs:
        svg.add('<g stroke="#000000" stroke-opacity="0" stroke-width="7" fill="none" pointer-events="stroke">')
        for x0, y0, x1, y1, a in sorted(segs, key=lambda t: -t[4].rlen)[:nh]:
            svg.add('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f"><title>%s</title></line>'
                    % (px(x0), py(y0), px(x1), py(y1), esc(aln_tip(a, X, Y, swap))))
        svg.add("</g>")
    # private regions along the axes
    if tracks:
        for (seq, s, e, nf) in tracks.get("x", ()):
            u = X.span(seq, s - 1, e)
            if u:
                svg.add('<rect x="%.1f" y="%d" width="%.2f" height="6" fill="%s"><title>%s %s:%d-%d (%s, private%s)'
                        '</title></rect>' % (px(u[0]), top + ph + 4, max(0.8, (u[1] - u[0]) * sxp),
                                             DOT_NOVEL if nf >= 0.5 else DOT_PRIVATE, esc(X.name), esc(seq),
                                             s, e, fmt_bp(e - s + 1), ", novel" if nf >= 0.5 else ""))
        for (seq, s, e, nf) in tracks.get("y", ()):
            v = Y.span(seq, s - 1, e)
            if v:
                svg.add('<rect x="%d" y="%.1f" width="6" height="%.2f" fill="%s"><title>%s %s:%d-%d (%s, private%s)'
                        '</title></rect>' % (left - 10, py(v[1]), max(0.8, (v[1] - v[0]) * syp),
                                             DOT_NOVEL if nf >= 0.5 else DOT_PRIVATE, esc(Y.name), esc(seq),
                                             s, e, fmt_bp(e - s + 1), ", novel" if nf >= 0.5 else ""))
    # identity panel: identity of each alignment along X, distribution at the right
    if panel:
        y0 = top + ph + rug + pgap
        plo = max(0.0, math.floor(min(lo, st["median"]) - 0.5))
        phi = min(100.0, math.ceil(max(hi, st["median"]) + 0.5))
        if phi - plo < 2:
            plo = max(0.0, phi - 2)
        iy = lambda v: y0 + PH - (min(phi, max(plo, v)) - plo) / (phi - plo) * PH
        svg.add('<rect x="%d" y="%d" width="%d" height="%d" fill="none" stroke="%s"/>' % (left, y0, pw, PH, AXIS))
        for t in axis_ticks(plo, phi, 440):
            yy = iy(t)
            if y0 < yy < y0 + PH:
                svg.add('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="%s" stroke-width="0.6"/>'
                        % (left, yy, left + pw, yy, GRID))
            svg.add('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="%s"/>' % (left - 4, yy, left, yy, AXIS))
            svg.text(left - 6, yy + 3, fmt_idy(t), size=9, anchor="end", color=MUTED)
        svg.text(left - 34, y0 + PH / 2.0, "identity (%)", size=10, anchor="middle", color=INK2, rotate=-90)
        svg.text(left, y0 - 4, "identity in %s windows along %s" % (fmt_bp(window), X.name) if window else
                 "identity of each alignment along %s" % X.name, size=9, color=MUTED)
        for seq, s, e, fl in X.items[1:]:
            g = px(X.at[seq][2])
            svg.add('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="%s" stroke-width="1"/>'
                    % (g, y0, g, y0 + PH, GRID))
        by = defaultdict(set)
        for x0, y_0, x1, y_1, a in dsegs:
            u0, u1 = sorted((px(x0), px(x1)))
            by[colorf(x0, y_0, x1, y_1, a)].add((round(u0 * 2), round(max(u1, u0 + 0.6) * 2), round(iy(a.idy) * 2)))
        rank = dict((c, k) for k, c in enumerate(DOT_DRAW_ORDER))
        for color in sorted(by, key=lambda c: (rank.get(c, -1), c)):
            d = ["M%g %gH%g" % (u0 / 2.0, v / 2.0, u1 / 2.0) for u0, u1, v in sorted(by[color])]
            svg.add('<g stroke="%s" stroke-width="2.4" fill="none" pointer-events="none">' % color)
            for i in range(0, len(d), 2000):
                svg.add('<path d="%s"/>' % "".join(d[i:i + 2000]))
            svg.add("</g>")
        med = weighted_median([(t[4].idy, t[4].rlen) for t in dsegs])
        ym = iy(med)
        svg.add('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="%s" stroke-width="1" stroke-dasharray="4 3"/>'
                % (left, ym, left + pw + 10 + hist_w, ym, INK2))
        # distribution of the identity (aligned bp)
        hx = left + pw + 10
        nb = max(8, int(PH / 4))
        bins = [0.0] * nb
        for s in dsegs:
            k = int((min(phi, max(plo, s[4].idy)) - plo) / (phi - plo) * nb)
            bins[min(nb - 1, k)] += s[4].rlen
        mb = max(bins) or 1.0
        bh = PH / float(nb)
        svg.add('<g fill="%s">' % CHROM_STROKE)
        for k, v in enumerate(bins):
            if v:
                svg.add('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f"><title>identity %s-%s%%: %s aligned'
                        '</title></rect>' % (hx, y0 + PH - (k + 1) * bh + 0.4, max(0.8, v / mb * hist_w),
                                             max(0.6, bh - 0.8), fmt_idy(plo + k * (phi - plo) / nb),
                                             fmt_idy(plo + (k + 1) * (phi - plo) / nb), fmt_bp(v)))
        svg.add("</g>")
        svg.add('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="%s"/>' % (hx, y0, hx, y0 + PH, AXIS))
        svg.text(hx, y0 - 4, "aligned bp", size=9, color=MUTED)
        svg.text(hx, y0 + PH + 13, "median %s%%" % fmt_idy(med), size=9, color=INK2)
        under = sum(1 for t in dsegs if t[4].idy < plo)
        if under:
            svg.text(left + pw, y0 - 4, "%d %s below %s%% drawn on the bottom edge" % (
                under, "windows" if window else "alignments", fmt_idy(plo)), size=9, anchor="end", color=MUTED)
    # x axis: ticks, then the sequence names
    yb = top + ph + rug + (pgap + PH if panel else 0)
    last = -1e9
    for seq, s, e, fl in X.items:
        x0 = px(X.at[seq][2])
        w = (e - s + 1) * sxp
        if xt:
            for xx, t in sorted((px(X.coord(seq, t)), t) for t in axis_ticks(s - 1, e, w)):
                if xx - last < 34:
                    continue
                last = xx
                svg.add('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="%s"/>' % (xx, yb, xx, yb + 4, AXIS))
                svg.text(xx, yb + 14, tick_label(t, unit_x), size=9, anchor="middle", color=MUTED)
        lab = X.label(seq)
        cy = yb + (16 if xt else 0) + 16
        if w >= 8:
            if text_w(lab, 10) < w - 2:
                svg.text(x0 + w / 2.0, cy, lab, size=10, anchor="middle")
            else:
                svg.text(x0 + w / 2.0 + 3, cy - 6, lab, size=10, anchor="end", rotate=-60)
    # y axis
    xl = left - rug
    last = 1e9
    for seq, s, e, fl in Y.items:
        y1 = py(Y.at[seq][2])
        h = (e - s + 1) * syp
        if yt:
            for yy, t in sorted(((py(Y.coord(seq, t)), t) for t in axis_ticks(s - 1, e, h)), reverse=True):
                if last - yy < 14:
                    continue
                last = yy
                svg.add('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="%s"/>' % (xl - 4, yy, xl, yy, AXIS))
                svg.text(xl - 6, yy + 3, tick_label(t, unit_y), size=9, anchor="end", color=MUTED)
            if h >= 30:
                svg.text(xl - tick_w - 12, y1 - h / 2.0, Y.label(seq), size=10, anchor="middle", rotate=-90)
        elif h >= 9:
            svg.text(xl - 6, y1 - h / 2.0 + 3.5, Y.label(seq), size=10, anchor="end")
    svg.text(left + pw / 2.0, H - 14, "%s (%s%s)" % (X.name, fmt_bp(X.total), ", positions in %s" % unit_x if xt else ""),
             size=13, anchor="middle", color=INK)
    svg.text(16, top + ph / 2.0, "%s (%s%s)" % (Y.name, fmt_bp(Y.total), ", positions in %s" % unit_y if yt else ""),
             size=13, anchor="middle", color=INK, rotate=-90)
    svg.save(path)
    return len(segs)


def draw_dot_grid(path, axes, pair_alns, opts, title="All-vs-all dot plots"):
    """Lower triangle of dot plots: genome i (row) against genome j < i
    (column). pair_alns: {(ref, query): alignments}"""
    n = len(axes)
    P = max(110, min(240, int(960 / max(1, n - 1))))
    gap = 12
    lab = max(text_w(ax.name, 12) for ax in axes) + 10
    left, top = int(lab + 26), 76
    W = left + (n - 1) * (P + gap) + 20
    H = top + (n - 1) * (P + gap) + 36
    by_id = getattr(opts, "dot_color", "identity") != "strand"
    panels = []
    for i in range(1, n):
        for j in range(i):
            X, Y = axes[j], axes[i]
            if (X.name, Y.name) in pair_alns:
                alns, swap = pair_alns[(X.name, Y.name)], False
            elif (Y.name, X.name) in pair_alns:
                alns, swap = pair_alns[(Y.name, X.name)], True
            else:
                alns, swap = None, False
            panels.append((i, j, X, Y, dot_segments(alns, X, Y, opts, swap) if alns is not None else None))
    lo = hi = None
    if by_id:
        lo, hi = dot_identity_range([(s[4].idy, s[4].rlen) for p in panels if p[4] for s in p[4]])
    W = max(W, int(text_w(title, 16)) + 60, 420, int(identity_legend_width(lo, hi) + 40) if by_id else 0)
    svg = SVG(W, H, title)
    svg.text(20, 26, title, size=16, color=INK, weight="600")
    if by_id:
        identity_legend(svg, 20, 52, lo, hi)
    else:
        legend(svg, 20, 52, [(FORWARD, "forward"), (REVERSE, "reverse")], size=11)
    for i, j, X, Y, segs in panels:
        x0, y0 = left + j * (P + gap), top + (i - 1) * (P + gap)
        sxp, syp = P / float(X.total), P / float(Y.total)
        px = lambda v, x0=x0, sxp=sxp: x0 + v * sxp
        py = lambda v, y0=y0, syp=syp: y0 + P - v * syp
        if segs is None:
            svg.add('<rect x="%d" y="%d" width="%d" height="%d" fill="none" stroke="%s" stroke-dasharray="3 3"/>'
                    % (x0, y0, P, P, GRID))
            svg.text(x0 + P / 2.0, y0 + P / 2.0 + 4, "not aligned", size=10, anchor="middle", color=MUTED)
            continue
        bp = sum(s[4].rlen for s in segs)
        svg.add('<rect x="%d" y="%d" width="%d" height="%d" fill="%s" fill-opacity="0" stroke="%s" '
                'pointer-events="all"><title>%s (x) vs %s (y): %d alignments, %s, %.1f%% identity</title></rect>'
                % (x0, y0, P, P, SURFACE, AXIS, esc(X.name), esc(Y.name), len(segs), fmt_bp(bp),
                   sum(s[4].idy * s[4].rlen for s in segs) / bp if bp else 0))
        for seq, s, e, fl in X.items[1:]:
            g = px(X.at[seq][2])
            svg.add('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="%s" stroke-width="0.6"/>' % (g, y0, g, y0 + P, GRID))
        for seq, s, e, fl in Y.items[1:]:
            g = py(Y.at[seq][2])
            svg.add('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="%s" stroke-width="0.6"/>' % (x0, g, x0 + P, g, GRID))
        draw_segments(svg, segs, px, py, dot_colorf("identity" if by_id else "strand", lo, hi),
                      max(0.8, opts.dot_line * 0.75))
    for i in range(1, n):
        svg.text(left - 10, top + (i - 1) * (P + gap) + P / 2.0 + 4, axes[i].name, size=12, anchor="end", color=INK2)
    for j in range(n - 1):
        svg.text(left + j * (P + gap) + P / 2.0, top + (n - 1) * (P + gap) + 12, axes[j].name, size=12,
                 anchor="middle", color=INK2)
    svg.save(path)


DOT_HTML_MAX_ALNS = int(os.environ.get("MUMSYN_DOT_HTML_MAX_ALNS") or 300000)   # alignments held by a page (tests: fewer)
DOT_HTML_MAX_WINDOWS = 800000
DOT_HTML = """<!DOCTYPE html>
<html lang="zh"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<style>
body{margin:0;font-family:system-ui,-apple-system,"Segoe UI","PingFang SC","Microsoft YaHei",Helvetica,Arial,sans-serif;background:#fcfcfb;color:#0b0b0b}
.bar{display:flex;flex-wrap:wrap;gap:8px 10px;align-items:center;padding:10px 12px 8px;font-size:12px;color:#52514e;position:sticky;top:0;background:#fcfcfb;z-index:5;border-bottom:1px solid #e1e0d9}
.bar button,.bar select,.bar input{font:inherit;padding:4px 8px;border:1px solid #c3c2b7;background:#fff;border-radius:6px;color:#0b0b0b}
.bar input[type=checkbox]{padding:0;margin:0 3px 0 0;vertical-align:-2px}
.bar button{cursor:pointer}.bar button:hover{background:#f1f0ec}.bar button:disabled{opacity:.5}
.bar button.on{background:#0b0b0b;color:#fff;border-color:#0b0b0b}
.bar .seg{display:inline-flex}.bar .seg button{border-radius:0;margin-left:-1px}
.bar .seg button:first-child{border-radius:6px 0 0 6px;margin-left:0}.bar .seg button:last-child{border-radius:0 6px 6px 0}
.bar .exp{background:#2a78d6;color:#fff;border-color:#2a78d6}.bar .exp:hover{background:#256abf}
.bar #seqs.on{background:#e8f1fc;color:#184f95;border-color:#86b6ef}
#status{font-size:11px;color:#898781;padding:5px 12px 0}
.main{display:flex;flex-wrap:wrap;align-items:flex-start;gap:12px;padding:0 12px}
.cvwrap{position:relative;flex:none}
#cv{display:block}
#mini{position:absolute;display:none;cursor:move;box-shadow:0 1px 6px rgba(0,0,0,.18);border-radius:3px}
#side{flex:1 1 380px;max-width:640px;min-width:300px;margin-top:6px;border:1px solid #e1e0d9;border-radius:10px;background:#fff;font-size:12.5px;line-height:1.5;
  position:sticky;top:64px;max-height:calc(100vh - 80px);overflow:auto}
#side[hidden]{display:none}
.shead{display:flex;align-items:center;justify-content:space-between;padding:10px 14px;border-bottom:1px solid #e1e0d9;position:sticky;top:0;background:#fff;z-index:1}
.shead b{font-size:14px}
.shead button{border:0;background:none;font-size:16px;cursor:pointer;color:#52514e}
#sidebody{padding:8px 14px 14px}
#side button{font:inherit;padding:3px 9px;border:1px solid #c3c2b7;background:#fff;border-radius:6px;cursor:pointer;margin:2px 6px 2px 0}
#side button:hover{background:#f1f0ec}
.rg{margin:6px 0 8px}.rgh{color:#52514e;font-weight:600}
.loc{font-family:ui-monospace,"SF Mono",Menlo,Consolas,monospace;font-size:12px}
.muted{color:#898781}.err{color:#b42318}
.sum{margin:8px 0}
.acts{display:flex;flex-wrap:wrap;align-items:center;margin:6px 0}
.acts b{font-weight:600;margin-right:4px}
.opt{display:block;margin:2px 0 8px;color:#52514e}
.src{margin:12px 0 4px;padding-top:10px;border-top:1px solid #e1e0d9;color:#52514e}
.tbl{max-height:260px;overflow:auto;border:1px solid #e1e0d9;border-radius:6px;margin:8px 0}
.tbl table{border-collapse:collapse;width:100%;font-size:11.5px}
.tbl th,.tbl td{padding:3px 6px;text-align:left;white-space:nowrap;border-bottom:1px solid #f1f0ec}
.tbl th{position:sticky;top:0;background:#f7f7f5;font-weight:600}
.tbl td.num,.tbl th.num{text-align:right;font-variant-numeric:tabular-nums}
.tbl tbody tr{cursor:pointer}.tbl tbody tr:hover{background:#f1f6fd}
#out textarea{width:100%;box-sizing:border-box;white-space:pre;overflow:auto;font-family:ui-monospace,"SF Mono",Menlo,Consolas,monospace;font-size:11.5px;border:1px solid #c3c2b7;border-radius:6px;padding:6px}
pre.bal{font-family:ui-monospace,"SF Mono",Menlo,Consolas,monospace;font-size:11.5px;line-height:1.35;background:#f7f7f5;border:1px solid #e1e0d9;border-radius:6px;padding:8px;overflow:auto;max-height:420px;margin:6px 0}
pre.bal .mm{background:#fbd5c4;color:#892e01}pre.bal .gp{background:#e1e0d9;color:#52514e}
#tip{position:fixed;pointer-events:none;background:rgba(20,20,20,.92);color:#fff;font-size:12px;line-height:1.45;padding:6px 9px;border-radius:6px;display:none;max-width:470px;z-index:10}
#flash{position:fixed;left:50%;bottom:24px;transform:translateX(-50%);background:#0b0b0b;color:#fff;padding:6px 14px;border-radius:6px;font-size:12.5px;display:none;z-index:20}
dialog{border:1px solid #c3c2b7;border-radius:10px;padding:16px 18px;max-width:560px;font-size:13px;line-height:1.5}
dialog::backdrop{background:rgba(0,0,0,.35)}
dialog:not([open]){display:none}
dialog.nodlg[open]{display:block;position:fixed;z-index:30;left:50%;top:60px;transform:translateX(-50%);background:#fff;box-shadow:0 10px 40px rgba(0,0,0,.35)}
dialog h3{margin:0 0 6px;font-size:15px}
.frow{margin:10px 0;padding:8px 10px;border:1px solid #e1e0d9;border-radius:8px}
.frow b{display:block}.frow input{margin:6px 0 2px}
.help{color:#898781;font-size:11.5px;line-height:1.6;padding:6px 12px 18px;max-width:1200px}
</style></head><body>
<div class="bar">
 <span class="seg">
  <button id="tzoom" class="on" title="按键 Z">框选放大</button><button id="tsel" title="按键 S">框选区域</button><button id="tpan" title="按键 P">平移</button>
 </span>
 <button id="zin" title="按键 +">放大</button>
 <button id="zout" title="按键 -">缩小</button>
 <label>缩放 <select id="zax"><option value="">两个轴</option><option value="x">只横轴</option><option value="y">只纵轴</option></select></label>
 <button id="back" title="Backspace">后退</button>
 <button id="reset" title="按键 0">重置</button>
 <label>横轴 <input id="gox" placeholder="chr1:1-5M" size="15"></label>
 <label>纵轴 <input id="goy" placeholder="chr3" size="15"></label>
 <button id="go">前往</button>
 <label>颜色 <select id="color"><option value="identity">identity</option><option value="strand">方向</option></select></label>
 <label>最短比对 <input id="minlen" type="number" min="0" step="1000" value="0" style="width:84px"> bp</label>
 <label>最低 identity <input id="minidy" type="number" min="0" max="100" step="0.5" value="0" style="width:58px"> %</label>
 <label>线宽 <input id="lw" type="number" min="0.2" max="8" step="0.2" value="__LW__" style="width:52px"></label>
 <label><input id="panel" type="checkbox">identity 面板</label>
 <label><input id="tracks" type="checkbox">独有区段</label>
 <label><input id="blocks" type="checkbox">共线性块</label>
 <span style="flex:1"></span>
 <button id="seqs">序列…</button>
 <button id="pdf" class="exp" title="当前视图的矢量 PDF">导出 PDF</button>
 <button id="svg" class="exp" title="当前视图的矢量 SVG">SVG</button>
 <button id="png" class="exp" title="当前视图的 PNG，4 倍分辨率">PNG ×4</button>
 <button id="sesssave" title="视图、筛选和选中的比对，存为 JSON">保存会话</button>
 <button id="sessload">载入会话</button><input type="file" id="sessfile" accept=".json,application/json" hidden>
</div>
<div id="status"></div>
<div class="main">
 <div class="cvwrap"><canvas id="cv"></canvas><canvas id="mini" title="全图"></canvas></div>
 <aside id="side" hidden>
  <div class="shead"><b id="sidetitle"></b><button id="sideclose" title="关闭（Esc）">✕</button></div>
  <div id="sidebody"></div>
 </aside>
</div>
<div class="help">滚轮缩放（Shift 只缩放横轴，Alt 只缩放纵轴），Shift+拖动平移，双击缩小，单击比对查看详情。按键：Z / S / P 切换拖动方式，0 重置，Backspace 后退，Esc 关闭侧栏。</div>
<div id="tip"></div>
<div id="flash"></div>
<dialog id="seqdlg">
 <h3>FASTA 文件</h3>
 <div>选择比对时使用的 FASTA 文件（可为 .gz），文件不会上传。</div>
 <div class="frow"><b id="sdxn"></b><span id="sdxf" class="muted"></span><br><input type="file" id="fx"><div id="sdxs" class="muted"></div></div>
 <div class="frow"><b id="sdyn"></b><span id="sdyf" class="muted"></span><br><input type="file" id="fy"><div id="sdys" class="muted"></div></div>
 <div style="text-align:right"><button id="seqclose">完成</button></div>
</dialog>
<script type="application/json" id="dotdata">__DOT_DATA__</script>
<script>
__DOT_JS__
</script>
</body></html>
"""


def dot_view_js():
    """the viewer of the interactive dot plots (scripts/dotplot_view.js,
    installed in the GenoAstra library directory)"""
    cands = []
    if not LIB_DIR.startswith("@"):
        cands.append(os.path.join(LIB_DIR, "dotplot_view.js"))
    here = os.path.dirname(os.path.realpath(__file__))
    cands += [os.path.join(here, "dotplot_view.js"), os.path.join(here, "scripts", "dotplot_view.js"),
              os.path.join(here, "..", "lib", "genoastra", "dotplot_view.js"),
              os.path.join(here, "..", "lib", "mummer", "dotplot_view.js")]
    for c in cands:
        if os.path.isfile(c):
            with open(c, encoding="utf-8") as f:
                return f.read()
    return None


def dot_thin(segs, X, Y, budget, G=64):
    """the segments of a dot plot page holding at most budget of them (dotplot_view.js thin, over the whole plot):
    the segments of each cell of a G x G grid (their middle) and orientation by length; the longest of every cell and
    orientation first, then the second longest of every one, and so on: reverse alignments among many forward ones
    stay. segs: [(x0, y0, x1, y1, aln)] sorted by length (longest first)"""
    n = len(segs)
    if n <= budget:
        return segs
    W, H = float(X.total) or 1.0, float(Y.total) or 1.0
    groups = defaultdict(list)
    for k, (x0, y0, x1, y1, a) in enumerate(segs):
        cx = int(math.floor((x0 + 0.5 * (x1 - x0)) / W * G))
        cy = int(math.floor((y0 + 0.5 * (y1 - y0)) / H * G))
        cx, cy = min(G - 1, max(0, cx)), min(G - 1, max(0, cy))
        groups[(cy * G + cx) * 2 + (0 if (x1 - x0) * (y1 - y0) >= 0 else 1)].append(k)
    for g in groups.values():
        g.sort(key=lambda k: (-segs[k][4].rlen, k))
    at_rank = defaultdict(int)
    for g in groups.values():
        for r in range(len(g)):
            at_rank[r] += 1
    R, used = 0, 0
    while R in at_rank and used + at_rank[R] <= budget:
        used += at_rank[R]
        R += 1
    keep = set(k for g in groups.values() for k in g[:R])
    nxt = sorted((g[R] for g in groups.values() if len(g) > R), key=lambda k: (-segs[k][4].rlen, k))
    keep.update(nxt[:max(0, budget - used)])
    return [segs[k] for k in sorted(keep)]


def write_dot_html(path, X, Y, alns, opts, title=None, local=None, window=None, tracks=None, blocks=None, swap=False,
                   fastas=None, src=None, approx=None):
    """interactive dot plot: one self-contained HTML page (canvas, zoom,
    tooltips, PDF / SVG / PNG of the current view). src: the alignment file
    (delta) of alns, for the window queries of the pages served by mumsyn-gui
    when there are too many alignments for the page; approx: alignments with
    approximate positions (no base-level alignment, drawn dashed): True (all)
    or a set of id(aln)"""
    js = dot_view_js()
    if js is None:
        log("warning: dotplot_view.js not found: no interactive dot plot")
        return None
    segs = sorted(dot_segments(alns, X, Y, opts, swap), key=lambda t: -t[4].rlen)
    all_segs, total = segs, len(segs)
    if len(segs) > DOT_HTML_MAX_ALNS:
        log("%s: %d of %d alignments in the interactive dot plot, chosen by region and orientation (the pages served by "
            "mumsyn-gui show all those of a zoomed view)" % (path, DOT_HTML_MAX_ALNS, len(segs)))
        segs = dot_thin(segs, X, Y, DOT_HTML_MAX_ALNS)
    names, nid = [], {}

    def ni(n):
        if n not in nid:
            nid[n] = len(names)
            names.append(n)
        return nid[n]
    A, parent = [], defaultdict(list)
    for x0, y0, x1, y1, a in segs:
        parent[(a.r, a.q, a.strand)].append((a.rs, a.re, len(A) // 12))
        A += [int(round(x0)), int(round(y0)), int(round(x1)), int(round(y1)), int(round(a.idy * 100)), ni(a.r), a.rs,
              a.re, ni(a.q), a.qs, a.qe, 1 if a.strand == "+" else 0]
    for k in parent:
        parent[k].sort()
    Wn, dsegs = None, None
    if local is not None:
        dsegs = dot_segments(local, X, Y, DOT_NOFILTER, swap)[:DOT_HTML_MAX_WINDOWS]
        Wn = []
        for x0, y0, x1, y1, w in dsegs:
            L = parent.get((w.r, w.q, w.strand), [])
            i = bisect.bisect_right(L, (w.rs, float("inf"), 0)) - 1
            while i >= 0 and not (L[i][0] <= w.rs and w.re <= L[i][1]):
                i -= 1
            if i < 0:
                continue
            Wn += [int(round(x0)), int(round(y0)), int(round(x1)), int(round(y1)), int(round(w.idy * 100)), L[i][2],
                   w.rs, w.re, w.qs, w.qe]
    drawn = dsegs if dsegs is not None else all_segs
    lo, hi = dot_identity_range([(t[4].idy, t[4].rlen) for t in drawn])
    med = weighted_median([(t[4].idy, t[4].rlen) for t in drawn]) if drawn else 0.0
    plo = max(0.0, math.floor(min(lo, med) - 0.5))
    phi = min(100.0, math.ceil(max(hi, med) + 0.5))
    if phi - plo < 2:
        plo = max(0.0, phi - 2)
    st = dot_summary(X, Y, all_segs)
    note = "%d alignment%s%s · %s: %s aligned (%.1f%%) · %s: %s aligned (%.1f%%) · alignment identity: mean %.2f%%, " \
           "median %.2f%%" % (st["n"], "" if st["n"] == 1 else "s",
                              (" >= %s" % fmt_bp(opts.dot_min_len)) if getattr(opts, "dot_min_len", 0) else "",
                              X.name, fmt_bp(st["cov_x"]), 100.0 * st["cov_x"] / X.total, Y.name, fmt_bp(st["cov_y"]),
                              100.0 * st["cov_y"] / Y.total, st["mean"], st["median"])
    tr = None
    if tracks:
        tr = {"x": [], "y": []}
        for key, ax in (("x", X), ("y", Y)):
            for seq, s0, e0, nf in tracks.get(key, ()):
                u = ax.span(seq, s0 - 1, e0)
                if u:
                    tr[key] += [int(round(u[0])), int(round(u[1])), 1 if nf >= 0.5 else 0]
    bl = None
    if blocks:
        bl = []
        for b in blocks:
            if swap:
                u, v = X.span(b["q"], b["qs"] - 1, b["qe"]), Y.span(b["r"], b["rs"] - 1, b["re"])
            else:
                u, v = X.span(b["r"], b["rs"] - 1, b["re"]), Y.span(b["q"], b["qs"] - 1, b["qe"])
            if u and v:
                bl += [int(round(u[0])), int(round(v[0])), int(round(u[1])), int(round(v[1]))]
    ttl = title or "%s vs %s" % (X.name, Y.name)
    ap = None
    if approx is True:
        ap = True
    elif approx:
        ap = [k for k, t in enumerate(segs) if id(t[4]) in approx] or None
        if ap and len(ap) == len(segs):
            ap = True
    rel, sha = None, None
    if src and os.path.isfile(src):
        rel = os.path.relpath(os.path.abspath(src), os.path.dirname(os.path.abspath(path))).replace(os.sep, "/")
        sha = sha256_file(src)
    data = {"meta": {"title": ttl, "note": note, "total": total, "src": rel, "src_sha256": sha,
                     "min_len": getattr(opts, "dot_min_len", 0) or 0, "min_idy": getattr(opts, "dot_min_idy", 0) or 0, "lo": lo, "hi": hi, "plo": plo, "phi": phi, "median": round(med, 2),
                     "window": window or 0, "mode": getattr(opts, "dot_color", "identity"), "lw": opts.dot_line,
                     "panel": getattr(opts, "dot_panel", "identity") == "identity", "swap": bool(swap),
                     "aspect": max(0.35, min(2.5, Y.total / float(X.total))) if opts.dot_aspect else 1,
                     "file": os.path.splitext(os.path.basename(path))[0], "version": VERSION,
                     "fasta": dot_fastas(fastas),
                     "colors": {"fwd": DOT_FWD_RAMP, "rev": DOT_REV_RAMP, "forward": FORWARD, "reverse": REVERSE,
                                "novel": DOT_NOVEL, "private": DOT_PRIVATE, "surface": SURFACE, "ink": INK, "ink2": INK2,
                                "muted": MUTED, "grid": GRID, "axis": AXIS}},
            "x": {"name": X.name, "total": X.total,
                  "items": [[X.label(sq), sq, s0, e0, X.at[sq][2], 1 if fl else 0] for sq, s0, e0, fl in X.items]},
            "y": {"name": Y.name, "total": Y.total,
                  "items": [[Y.label(sq), sq, s0, e0, Y.at[sq][2], 1 if fl else 0] for sq, s0, e0, fl in Y.items]},
            "names": names, "alns": A, "windows": Wn, "tracks": tr, "blocks": bl, "approx": ap}
    payload = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
    page = DOT_HTML.replace("__TITLE__", esc(ttl)).replace("__LW__", "%g" % opts.dot_line)
    page = page.replace("__DOT_JS__", js).replace("__DOT_DATA__", payload)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(page)
    return path


def dot_fastas(fastas):
    """FASTA files of the two axes of a dot plot page (to extract sequences): absolute paths, or None"""
    res = {}
    for key, f in zip(("x", "y"), fastas or (None, None)):
        res[key] = os.path.abspath(f) if f and os.path.isfile(f) else None
    return res


def private_tracks(out, x):
    """private regions of genome x from mumsyn unique: [(seq, start, end, novel fraction)]"""
    bed = os.path.join(out, "unique", x + ".private.bed")
    res = []
    if not os.path.isfile(bed):
        return res
    with open(bed) as f:
        for line in f:
            if line.startswith("#"):
                continue
            t = line.rstrip("\n").split("\t")
            if len(t) >= 5:
                res.append((t[0], int(t[1]) + 1, int(t[2]), float(t[4])))
    return res


def track_axis(t):
    """dot plot axis of a karyotype track (its sequences, order and orientation)"""
    return DotAxis(t.name, [(c, 1, t.lens[c], c in t.flip) for c in t.chroms], t.lens)


def pipeline_dotplots(out, pdir, results, tracks_by, order, args, uniq, emit):
    """dot plot of every pair of the multi-genome mode, and the all-vs-all grid"""
    raw = getattr(args, "dot_alignments", "filtered") == "raw"
    use_tracks = uniq is not None and getattr(args, "dot_tracks", "auto") != "none"
    pair_alns = {}
    for key, r in results.items():
        a, b = r["stats"]["pair"]
        alns = r["alns"]
        if raw and os.path.isfile(pair_prefix(out, a, b) + ".delta"):
            alns = parse_delta(pair_prefix(out, a, b) + ".delta")
        pair_alns[(a, b)] = alns
        tr = None
        if use_tracks:
            tr = {"x": private_tracks(out, a), "y": private_tracks(out, b)}
            if not tr["x"] and not tr["y"]:
                tr = None
        dp = os.path.join(pdir, "dotplot_%s__%s.svg" % (a, b))
        fa = lambda t: t.g.get("aln_path") or t.g.get("path")
        base_level = (a, b) not in getattr(args, "coords_only", ())
        src = pair_prefix(out, a, b) + (".delta" if raw and os.path.isfile(pair_prefix(out, a, b) + ".delta")
                                        else ".filter.delta")
        hp = plot_dotplot(dp, tracks_by[a], tracks_by[b], alns, args, r["stats"], r["blocks"], tr,
                          src if base_level else None, (fa(tracks_by[a]), fa(tracks_by[b])), src=src,
                          approx=None if base_level else True)
        emit(dp, "dotplot", "Dot plot %s vs %s" % (a, b), {"html": hp} if hp else None)
    names = [nm for nm in order if nm in tracks_by]
    gp = os.path.join(pdir, "dotplot_grid.svg")
    if 3 <= len(names) <= 12 and len(pair_alns) >= 2 and getattr(args, "dot_grid", "auto") != "none":
        draw_dot_grid(gp, [track_axis(tracks_by[nm]) for nm in names], pair_alns, args)
        emit(gp, "dotplot_grid", "All-vs-all dot plots (%d genomes)" % len(names))
    else:
        for ext in (".svg", ".png", ".pdf"):
            if os.path.isfile(gp[:-4] + ext):
                os.remove(gp[:-4] + ext)


def plot_dotplot(path, A, B, alns, args, stats, blocks=None, tracks=None, delta=None, fastas=(None, None), src=None,
                 approx=None):
    """dot plot of a pair of the multi-genome mode (tracks A, B)"""
    X, Y = track_axis(A), track_axis(B)
    if getattr(args, "dot_layout", "none") == "auto":
        Y = dot_layout(X, Y, alns)
    local, window = dot_local(args, delta, fastas[0], fastas[1], X, Y)
    draw_dotplot(path, X, Y, alns, args, blocks=blocks if getattr(args, "dot_blocks", False) else None,
                 tracks=tracks, local=local, window=window)
    if getattr(args, "dot_html", "auto") != "none":
        return write_dot_html(path[:-4] + ".html", X, Y, alns, args, local=local, window=window, tracks=tracks,
                              blocks=blocks, fastas=fastas, src=src, approx=approx)
    return None


# ---------------------------------------------------------------------------
# Overview matrix
# ---------------------------------------------------------------------------
def plot_matrix(path, names, cov, idy, title="Syntenic coverage (%)",
                subtitle="row genome covered by synteny blocks with the column genome", tip=None):
    n = len(names)
    cellw = 64 if n <= 8 else max(36, int(520 / n))
    lab = max(text_w(x, 12) for x in names) + 20
    left = int(lab + 20)
    top = int(lab * 0.75 + 70)
    W = max(left + n * cellw + 90, int(text_w(subtitle, 11) + 40), int(text_w(title, 16) + 40))
    H = top + n * cellw + 24
    svg = SVG(W, H, title)
    svg.text(20, 26, title, size=16, color=INK, weight="600")
    svg.text(20, 46, subtitle, size=11, color=MUTED)
    for j, nm in enumerate(names):
        svg.text(left + j * cellw + cellw / 2.0 + 4, top - 8, nm, size=12, anchor="start", rotate=-45, color=INK2)
    for i, nm in enumerate(names):
        svg.text(left - 8, top + i * cellw + cellw / 2.0 + 4, nm, size=12, anchor="end", color=INK2)
        for j in range(n):
            x, y = left + j * cellw, top + i * cellw
            v = cov.get((names[i], names[j]))
            if i == j or v is None:
                svg.add('<rect x="%d" y="%d" width="%d" height="%d" fill="%s"/>' % (x + 1, y + 1, cellw - 2, cellw - 2, GRID))
                continue
            k = min(len(SEQ_RAMP) - 1, int(v / 100.0 * (len(SEQ_RAMP) - 1) + 0.5))
            col = SEQ_RAMP[k]
            tc = "#ffffff" if k >= 7 else INK
            iv = idy.get((names[i], names[j]))
            tt = tip(names[i], names[j], v) if tip else \
                "%s covered by synteny with %s: %.1f%%%s" % (names[i], names[j], v,
                                                             (", identity %.1f%%" % iv) if iv is not None else "")
            svg.add('<rect x="%d" y="%d" width="%d" height="%d" rx="3" fill="%s"><title>%s</title></rect>'
                    % (x + 1, y + 1, cellw - 2, cellw - 2, col, esc(tt)))
            if cellw >= 40:
                svg.text(x + cellw / 2.0, y + cellw / 2.0 + 4, "%.0f" % v, size=12, anchor="middle", color=tc)
    # scale
    sx0 = left + n * cellw + 30
    for k, col in enumerate(reversed(SEQ_RAMP)):
        svg.add('<rect x="%d" y="%.1f" width="14" height="%.1f" fill="%s"/>'
                % (sx0, top + k * (n * cellw) / float(len(SEQ_RAMP)), (n * cellw) / float(len(SEQ_RAMP)) + 0.5, col))
    svg.text(sx0 + 20, top + 9, "100", size=10, color=MUTED)
    svg.text(sx0 + 20, top + n * cellw, "0", size=10, color=MUTED)
    svg.save(path)


# ---------------------------------------------------------------------------
# JCVI export
# ---------------------------------------------------------------------------
def export_jcvi(outdir, tracks, results):
    jd = os.path.join(outdir, "jcvi")
    os.makedirs(jd, exist_ok=True)
    markers = dict((t.name, []) for t in tracks)
    simples = []
    for k in range(len(tracks) - 1):
        A, B = tracks[k], tracks[k + 1]
        bl = oriented_blocks(results, A.name, B.name)
        if bl is None:
            continue
        lines = []
        for i, b in enumerate(bl):
            if b["r"] not in A.x0 or b["q"] not in B.x0:
                continue
            tag = "%s_%s_%d" % (A.name, B.name, i)
            a1, a2 = tag + "_a1", tag + "_a2"
            b1, b2 = tag + "_b1", tag + "_b2"
            markers[A.name] += [(b["r"], b["rs"] - 1, a1), (b["r"], b["re"] - 1, a2)]
            markers[B.name] += [(b["q"], b["qs"] - 1, b1), (b["q"], b["qe"] - 1, b2)]
            if b["strand"] == "+":
                lines.append("%s\t%s\t%s\t%s\t%d\t+" % (a1, a2, b1, b2, max(1, b["n"])))
            else:
                lines.append("%s\t%s\t%s\t%s\t%d\t-" % (a1, a2, b2, b1, max(1, b["n"])))
        fn = "%s.%s.anchors.simple" % (A.name, B.name)
        with open(os.path.join(jd, fn), "w") as f:
            f.write("\n".join(lines) + ("\n" if lines else ""))
        simples.append((k, k + 1, fn))
    for t in tracks:
        with open(os.path.join(jd, t.name + ".bed"), "w") as f:
            for c, p, nm in sorted(markers[t.name], key=lambda m: (m[0], m[1])):
                f.write("%s\t%d\t%d\t%s\t0\t+\n" % (c, p, p + 1, nm))
    with open(os.path.join(jd, "seqids"), "w") as f:
        for t in tracks:
            f.write(",".join(t.chroms) + "\n")
    n = len(tracks)
    with open(os.path.join(jd, "layout"), "w") as f:
        f.write("# y, xstart, xend, rotation, color, label, va, bed\n")
        for k, t in enumerate(tracks):
            y = 0.9 - (0.8 * k / max(1, n - 1)) if n > 1 else 0.5
            f.write(" %.2f, .15, .95, 0, , %s, top, %s.bed\n" % (y, t.name, t.name))
        f.write("# edges\n")
        for a, b, fn in simples:
            f.write("e, %d, %d, %s\n" % (a, b, fn))
    with open(os.path.join(jd, "README.txt"), "w") as f:
        f.write("JCVI karyotype input generated by mumsyn (block end points as pseudo genes).\n"
                "Draw with:  cd %s && python -m jcvi.graphics.karyotype seqids layout\n" % jd)
    return jd


# ---------------------------------------------------------------------------
# Species tree: random orthologous loci -> MAFFT -> IQ-TREE
# ---------------------------------------------------------------------------
class DeltaAln(object):
    """Alignment of a delta file with its indels, to map positions between
    the reference and the query of the alignment."""
    __slots__ = ("r", "q", "s1", "e1", "s2", "e2", "idy", "rseg", "qseg", "lens")

    def __init__(self, r, q, s1, e1, s2, e2, err, deltas):
        self.r, self.q, self.s1, self.e1, self.s2, self.e2 = r, q, s1, e1, s2, e2
        ln = max(e1 - s1 + 1, abs(e2 - s2) + 1)
        self.idy = 100.0 * (1.0 - float(err) / ln) if ln else 0.0
        # matched runs: reference start, query offset, length. A positive
        # delta is a reference base against a gap, a negative one a query
        # base against a gap; |d| - 1 matched positions before the indel.
        rs, qs, lens = [], [], []
        rp, qo = s1, 0
        for d in deltas:
            run = abs(d) - 1
            if run > 0:
                rs.append(rp); qs.append(qo); lens.append(run)
            rp += run
            qo += run
            if d > 0:
                rp += 1
            else:
                qo += 1
        run = e1 - rp + 1
        if run > 0:
            rs.append(rp); qs.append(qo); lens.append(run)
        if not rs:
            # Keep the legacy point-lookup sentinel, but mark it as empty.
            rs, qs, lens = [s1], [0], [0]
        self.rseg, self.qseg, self.lens = rs, qs, lens

    def reverse(self):
        return self.s2 > self.e2

    def _qcoord(self, off):
        return self.s2 - off if self.s2 > self.e2 else self.s2 + off

    def ref_matched(self, x):
        """the reference position x is aligned to a query base (not to a gap)"""
        i = bisect.bisect_right(self.rseg, x) - 1
        return i >= 0 and x < self.rseg[i] + self.lens[i]

    def ref_to_qry(self, x):
        i = max(0, bisect.bisect_right(self.rseg, x) - 1)
        return self._qcoord(self.qseg[i] + max(0, min(x - self.rseg[i], self.lens[i] - 1)))

    def qry_to_ref(self, y):
        off = self.s2 - y if self.s2 > self.e2 else y - self.s2
        i = max(0, bisect.bisect_right(self.qseg, off) - 1)
        return self.rseg[i] + max(0, min(off - self.qseg[i], self.lens[i] - 1))

    def project_window(self, lo, hi, from_ref, strict=False):
        """Project inclusive endpoints *inwards* to the first and last paired
        columns of the window. The returned span keeps internal insertions."""
        if from_ref:
            source, target, name = self.rseg, self.qseg, self.q
        else:
            source, target, name = self.qseg, self.rseg, self.r
            # Query offsets always increase in the direction of the delta.
            if self.reverse():
                lo, hi = self.s2 - hi, self.s2 - lo
            else:
                lo, hi = lo - self.s2, hi - self.s2
        i = bisect.bisect_right(source, lo) - 1
        if i < 0 or source[i] + self.lens[i] <= lo:
            i += 1
        j = bisect.bisect_right(source, hi) - 1
        if i > j:
            return None
        left, right = max(lo, source[i]), min(hi, source[j] + self.lens[j] - 1)
        if left > right or (strict and (left != lo or right != hi)):
            return None
        first = target[i] + left - source[i]
        last = target[j] + right - source[j]
        if from_ref:
            first, last = self._qcoord(first), self._qcoord(last)
        return name, min(first, last), max(first, last), "-" if self.reverse() else "+", self.idy


def _strict_delta_full(path, ref_lengths, query_lengths):
    """Validate the complete nucleotide path before trusting any projection.

    A malformed or truncated second alignment must never make the first hit
    look unique. Length indices are in delta file order, even when the tree
    reference is the query. Each may be a dict or a genome's seqs list.
    """
    if delta_is_approx(os.fspath(path)):
        raise ValueError("approximate coordinates in %s; orthology requires a base-level "
                         "alignment (e.g. PAF with cg:Z from minimap2 -c)" % path)

    def lengths(index):
        if index is None:
            return None
        by_name = dict(index)
        if len(by_name) != len(index):
            raise ValueError("duplicate FASTA sequence identifier for %s" % path)
        return by_name

    def invalid(reason):
        raise ValueError("invalid delta %s:%d: %s" % (path, line_no, reason))

    expected = (lengths(ref_lengths), lengths(query_lengths))
    seen = ({}, {})
    alns = []
    with open(path, encoding="utf-8") as stream:
        line_no = 1
        if len(stream.readline().split()) < 2:
            invalid("missing reference and query file names")
        line_no = 2
        if stream.readline().strip() != "NUCMER":
            invalid("orthology requires NUCMER nucleotide alignments")
        lines = enumerate(stream, 3)
        r = None
        pending = False
        for line_no, line in lines:
            if not line.strip():
                continue
            if line.startswith(">"):
                if pending:
                    invalid("sequence header without an alignment")
                fields = line[1:].split()
                if len(fields) != 4 or not all(s.isdecimal() for s in fields[2:]):
                    invalid("expected two sequence IDs and their lengths")
                r, q = fields[:2]
                rl, ql = map(int, fields[2:])
                for side, (name, size) in enumerate(((r, rl), (q, ql))):
                    if size < 1 or seen[side].setdefault(name, size) != size:
                        invalid("invalid or inconsistent length for " + name)
                    if expected[side] is not None and expected[side].get(name) != size:
                        invalid("sequence ID or length disagrees with FASTA for " + name)
                pending = True
                continue
            fields = line.split()
            if r is None or len(fields) != 7 or not all(s.isdecimal() for s in fields):
                invalid("expected a sequence header followed by a seven-integer alignment")
            s1, e1, s2, e2, err, sim, stops = map(int, fields)
            if not (1 <= s1 <= e1 <= rl and 1 <= s2 <= ql and 1 <= e2 <= ql):
                invalid("alignment coordinates outside sequence bounds or reversed reference")
            # Positive deltas consume one extra reference base, negative
            # deltas one extra query base. Both axes must end in the same
            # number of paired columns, including on the reverse strand.
            left_r, left_q = e1 - s1 + 1, abs(e2 - s2) + 1
            deltas = []
            paired = 0
            for line_no, item in lines:
                item = item.strip()
                if item == "0":
                    break
                if not (item[1:] if item.startswith("-") else item).isdecimal():
                    invalid("expected an indel or terminating 0")
                d = int(item)
                run = abs(d) - 1
                left_r -= run + (d > 0)
                left_q -= run + (d < 0)
                if not d or left_r < 0 or left_q < 0:
                    invalid("indel outside alignment bounds")
                deltas.append(d)
                paired += run
            else:
                invalid("truncated alignment, missing terminating 0")
            if left_r != left_q or paired + left_r == 0:
                invalid("inconsistent endpoints or no paired bases")
            if max(err, sim, stops) > paired + left_r + len(deltas):
                invalid("error count exceeds alignment length")
            alns.append(DeltaAln(r, q, s1, e1, s2, e2, err, deltas))
            pending = False
        if pending or not alns:
            invalid("missing alignment records")
    return alns


def parse_delta_full(path, strict=False, ref_lengths=None, query_lengths=None):
    if strict:
        return _strict_delta_full(path, ref_lengths, query_lengths)
    alns = []
    r = q = None
    cur = None
    deltas = []
    with open(path) as f:
        f.readline()
        f.readline()
        for line in f:
            if line.startswith(">"):
                p = line[1:].split()
                r, q = p[0], p[1]
                continue
            p = line.split()
            if len(p) == 7:
                cur = [int(x) for x in p[:5]]
                deltas = []
            elif len(p) == 1 and cur is not None:
                d = int(p[0])
                if d == 0:
                    alns.append(DeltaAln(r, q, cur[0], cur[1], cur[2], cur[3], cur[4], deltas))
                    cur = None
                else:
                    deltas.append(d)
    return alns


class CoverIndex(object):
    """Alignments between the reference species R and a species X, indexed
    by their interval on R"""

    def __init__(self, alns, r_is_ref):
        self.r_is_ref = r_is_ref
        by = defaultdict(list)
        for a in alns:
            if r_is_ref:
                by[a.r].append((a.s1, a.e1, a))
            else:
                by[a.q].append((min(a.s2, a.e2), max(a.s2, a.e2), a))
        self.by = {}
        for s, L in by.items():
            L.sort(key=lambda t: t[0])
            self.by[s] = ([t[0] for t in L], L, max(t[1] - t[0] + 1 for t in L))

    def map(self, seq, ws, we, strict=False):
        """Ambiguous complete hits are never resolved by whole-block identity.
        Strict mode also requires paired bases at the two window endpoints."""
        if seq not in self.by:
            return None
        starts, L, maxlen = self.by[seq]
        i = bisect.bisect_right(starts, ws) - 1
        best = None
        while i >= 0 and starts[i] >= ws - maxlen:
            lo, hi, a = L[i]
            if hi >= we:
                if best is not None:
                    return None
                best = a
            i -= 1
        if best is None:
            return None
        return best.project_window(ws, we, self.r_is_ref, strict)


def extract_regions(path, requests, validate=False):
    """Stream a FASTA file once and return {key: sequence} for the requests
    {seq: [(start, end, key)]} (1-based, inclusive). With validate, require
    distinct FASTA identifiers and an exact-length slice for every request."""
    res = {}
    seen = set()
    reqs, idx, active, pos = [], 0, [], 0
    bufs = {}

    def finish():
        for a, b, k in active:
            res[k] = "".join(bufs.pop(k, []))
    with open_text(path) as f:
        for line in f:
            if line.startswith(">"):
                finish()
                h = line[1:].strip()
                name = h.split()[0] if h else ""
                if validate:
                    if not name or name in seen:
                        die("missing or duplicate FASTA identifier '%s' in %s" % (name, path))
                    seen.add(name)
                reqs = sorted(requests.get(name, []))
                idx, active, pos = 0, [], 0
                continue
            if idx >= len(reqs) and not active:
                continue
            s = line.strip()
            lo, hi = pos + 1, pos + len(s)
            while idx < len(reqs) and reqs[idx][0] <= hi:
                active.append(reqs[idx])
                bufs[reqs[idx][2]] = []
                idx += 1
            keep = []
            for a, b, k in active:
                x, y = max(a, lo), min(b, hi)
                if x <= y:
                    bufs[k].append(s[x - lo:y - lo + 1])
                if b <= hi:
                    res[k] = "".join(bufs.pop(k))
                else:
                    keep.append((a, b, k))
            active = keep
            pos = hi
        finish()
    if validate:
        for seq, spans in requests.items():
            for a, b, key in spans:
                if a < 1 or b < a or len(res.get(key, "")) != b - a + 1:
                    die("cannot extract the complete interval %s:%d-%d from %s; "
                        "check the FASTA and rerun the alignments" % (seq, a, b, path))
    return res


COMP = str.maketrans("ACGTRYKMBDHVNacgtrykmbdhvn", "TGCAYRMKVHDBNtgcayrmkvhdbn")


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_fasta_str(path):
    recs, name, buf = [], None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(buf)))
                name, buf = line[1:].strip().split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        recs.append((name, "".join(buf)))
    return recs


def write_fasta(path, recs, width=80):
    with open(path, "w") as f:
        for n, s in recs:
            f.write(">%s\n" % n)
            for p in range(0, len(s), width):
                f.write(s[p:p + width] + "\n")


def find_exe(given, names, what, hint="conda install -c bioconda mafft iqtree", opt="--mafft / --iqtree"):
    if given:
        if os.path.isfile(given) and os.access(given, os.X_OK):
            return given
        w = shutil.which(given)
        if w:
            return w
        die("%s: '%s' not found" % (what, given))
    for n in names:
        w = shutil.which(n)
        if w:
            return w
    die("%s not found in the PATH (%s). Install it, e.g. %s, or give its path (%s)"
        % (what, " / ".join(names), hint, opt))


def iqtree_version(exe):
    """(major, minor, patch), version text"""
    for opt in ("--version", "-version"):
        try:
            r = subprocess.run([exe, opt], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=60)
            m = re.search(r"version\s+(\d+)\.(\d+)(?:\.(\d+))?", r.stdout.decode("utf-8", "replace"))
            if m:
                return (int(m.group(1)), int(m.group(2)), int(m.group(3) or 0)), m.group(0)
        except Exception:
            pass
    return (2, 0, 0), "version unknown"


def iqtree_major(exe):
    v, text = iqtree_version(exe)
    return v[0], text


def _write_blocks(path, a, b, blocks):
    with open(path, "w") as f:
        f.write("#%s_seq\tstart\tend\t%s_seq\tstart\tend\tstrand\talignments\taligned_bp\tidentity\n" % (a, b))
        for bl in blocks:
            f.write("%s\t%d\t%d\t%s\t%d\t%d\t%s\t%d\t%d\t%.2f\n" % (bl["r"], bl["rs"], bl["re"], bl["q"], bl["qs"],
                                                                 bl["qe"], bl["strand"], bl["n"], bl["aligned"],
                                                                 bl["idy"]))


def _orthology_module():
    """Use the same helper in a source tree, a build directory and make install."""
    import importlib.util
    base = os.path.dirname(os.path.realpath(__file__)) if LIB_DIR.startswith("@") else LIB_DIR
    path = os.path.join(base, "genoastra_orthology.py")
    if not os.path.isfile(path):
        die("missing orthology module at %s; reinstall GenoAstra" % path)
    spec = importlib.util.spec_from_file_location("genoastra_orthology", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _orthology_settings(args, names=None):
    if getattr(args, "orthology", "off") == "off":
        if (getattr(args, "orthology_fasta", None) or getattr(args, "orthology_min_loci", 1) != 1
                or getattr(args, "orthology_coverage", 80) != 80 or getattr(args, "copy_identity", 80) != 80
                or getattr(args, "flank_bp", 1000) != 1000 or getattr(args, "flank_radius", 50000) != 50000):
            die("orthology options require --orthology auto, reciprocal, synteny or flanked")
        return {}
    try:
        return _orthology_module().validate_options(args, names)
    except (OSError, ValueError) as exc:
        die(str(exc))


def _orthology_select(state, args, rdir, ref, loci, ids=None):
    genomes = {g["name"]: g for g in state["genomes"]}
    paths = {n: g["path"] for n, g in genomes.items()}
    extra = _orthology_settings(args, genomes)
    deltas, files, params, anchors = {}, {}, {}, {}
    module = _orthology_module()
    audit = getattr(args, "cmd", None) == "orthology"
    folder = rdir if audit else os.path.join(rdir, "orthology")
    os.makedirs(folder, exist_ok=True)
    # A fresh 'run' infers trees before plotting. Recompute from the verified
    # filtered delta so a stale plot cannot determine which loci enter the MSA.
    try:
        with tempfile.TemporaryDirectory(dir=folder) as tmp:
            for name in genomes:
                if name == ref:
                    continue
                a, b = (ref, name) if [ref, name] in state["pairs"] else (name, ref)
                fd = pair_prefix(args.out, a, b) + ".filter.delta"
                deltas[name] = (fd, a == ref)
                if args.orthology in ("synteny", "flanked", "auto"):
                    lengths = [sum(x[1] for x in genomes[n]["seqs"]) for n in (a, b)]
                    gap, span = auto_block_params(*lengths)
                    gap = args.block_gap or gap
                    span = args.min_block if args.min_block is not None else span
                    params[name] = dict(max_gap=gap, min_block=span, min_alignments=args.min_block_alns)
                    chain = build_blocks(parse_delta(fd), gap, span, args.min_block_alns)
                    if args.orthology == "auto":
                        anchors[name] = module.chain_support(loci, ref, name, chain, a == ref)
                    tab = os.path.join(tmp, "%d.blocks.tsv" % len(files))
                    _write_blocks(tab, a, b, chain)
                    files[name] = (tab, a == ref)
                    del chain
            log("orthology: screening %d candidates against %d assemblies (%s)" %
                (len(loci), len(paths), args.orthology))
            keep = module.select(loci, ref, paths, args, folder, deltas, files, params, extra,
                                 anchors=anchors, ids=ids)
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as exc:
        die("orthology: %s" % exc)
    log("orthology: retained %d/%d candidates" % (len(keep), len(loci)))
    return keep


def sample_loci(state, args, rdir):
    """Sample disjoint reference windows with a usable projection in every genome."""
    genomes = state["genomes"]
    names = [g["name"] for g in genomes]
    R = args.tree_ref or names[0]
    if R not in names:
        die("--tree-ref: unknown genome '%s' (%s)" % (R, ", ".join(names)))
    others = [n for n in names if n != R]
    gby = dict((g["name"], g) for g in genomes)
    L = args.locus_len
    gap = getattr(args, "locus_min_gap", 0)
    screening = getattr(args, "orthology", "off") != "off"
    strict = screening or getattr(args, "strict_loci", False)
    table = getattr(args, "candidates", None)
    if L < 1 or (not table and args.loci < 1) or gap < 0 or not 0 <= args.max_n_frac <= 1:
        die("--loci and --locus-len must be positive, --locus-min-gap nonnegative, "
            "and --max-n-frac between 0 and 1")
    # Alignments between R and every other species
    index = {}
    for X in others:
        if [R, X] in state["pairs"]:
            fd, r_is_ref = pair_prefix(args.out, R, X) + ".filter.delta", True
        elif [X, R] in state["pairs"]:
            fd, r_is_ref = pair_prefix(args.out, X, R) + ".filter.delta", False
        else:
            die("no alignment between %s and %s: the species tree needs the alignments of the reference "
                "species (--tree-ref %s) with all the others (--pairs all or ref)" % (R, X, R))
        if not os.path.isfile(fd):
            die("%s not found (failed alignment?)" % fd)
        first, second = (R, X) if r_is_ref else (X, R)
        try:
            alignments = parse_delta_full(fd, strict=screening, ref_lengths=gby[first]["seqs"],
                                          query_lengths=gby[second]["seqs"])
        except (OSError, ValueError) as exc:
            die(str(exc))
        index[X] = CoverIndex(alignments, r_is_ref)
        del alignments
    if table:
        try:
            ids, windows = _orthology_module().read_candidates(
                table, names, R, index, {n: dict(gby[n]["seqs"]) for n in names}, gap)
        except (OSError, ValueError) as exc:
            die(str(exc))
        index.clear()
        if getattr(args, "cmd", None) == "tree" and any(
                c[R][2] - c[R][1] + 1 != L for c in windows):
            die("tree --candidates requires all reference spans to match --locus-len")
        seqdata = _locus_sequences(windows, gby, names, args.max_n_frac)
        for lid, records in zip(ids, seqdata):
            if len(records) != len(names):
                die("candidate %s exceeds --max-n-frac" % lid)
        return _write_loci(state, args, rdir, names, R, list(zip(windows, seqdata)), ids)
    seqs = [(n, l) for n, l in gby[R]["seqs"] if l >= L]
    if not seqs:
        die("no sequence of %s is longer than --locus-len %d" % (R, L))
    cum = []
    acc = 0
    for n, l in seqs:
        acc += l - L + 1
        cum.append(acc)
    rng = random.Random(args.seed)
    want = args.loci
    max_attempts = 2000 + 300 * want
    batch_size = int(want * 1.5) + 20
    taken = defaultdict(list)  # (species, sequence) -> sorted inclusive intervals

    def available(name, region):
        seq, a, b = region[:3]
        intervals = taken.get((name, seq))
        if not intervals:
            return True
        j = bisect.bisect_left(intervals, (a,))
        return ((j == 0 or intervals[j - 1][1] + gap < a) and
                (j == len(intervals) or intervals[j][0] > b + gap))

    # Only validated loci reserve intervals. Rejected ambiguous sequences
    # must not block nearby usable windows. Batch reads keep peak memory
    # bounded and usually need only a single FASTA pass per species.
    attempts = candidates = 0
    tested = set()
    loci = []
    while len(loci) < want and attempts < max_attempts and len(tested) < acc:
        cands = []
        while len(cands) < batch_size and attempts < max_attempts and len(tested) < acc:
            attempts += 1
            u = rng.randrange(acc)
            if u in tested:
                continue
            tested.add(u)
            k = bisect.bisect_right(cum, u)
            seq = seqs[k][0]
            ws = u - (cum[k - 1] if k else 0) + 1
            we = ws + L - 1
            regions = {R: (seq, ws, we, "+", 100.0)}
            if not available(R, regions[R]):
                continue
            for X in others:
                m = index[X].map(seq, ws, we, strict)
                if m is None or not available(X, m):
                    break
                ln = m[2] - m[1] + 1
                if ln < 0.5 * L or ln > 2.0 * L:
                    break
                regions[X] = m
            else:
                cands.append(regions)
        if not cands:
            break
        candidates += len(cands)
        seqdata = _locus_sequences(cands, gby, names, args.max_n_frac)
        for c, recs in zip(cands, seqdata):
            if len(recs) != len(names) or not all(available(n, c[n]) for n in names):
                continue
            for n in names:
                seq, a, b = c[n][:3]
                bisect.insort(taken[(n, seq)], (a, b))
            loci.append((c, recs))
            if len(loci) == want:
                break
        batch_size = min(batch_size * 2, max(want * 2, 512))
    log("species tree: %d candidate loci of %d bp on %s (%d random positions tried, "
        "%d accepted, strict=%s, minimum gap=%d bp)" %
        (candidates, L, R, attempts, len(loci), strict, gap))
    if len(loci) < want:
        log("warning: only %d loci found out of %d after mapping, spacing and sequence filters; "
            "try a smaller --locus-len or check alignment coverage" % (len(loci), want))
    if not loci:
        die("no locus found")
    index.clear()
    ids = ["locus_%04d" % (i+1) for i in range(len(loci))]
    return _write_loci(state, args, rdir, names, R, loci, ids)


def _locus_sequences(cands, gby, names, max_n_frac):
    seqdata = [[] for _ in cands]
    for n in names:
        req = defaultdict(list)
        for i, c in enumerate(cands):
            seq, a, b = c[n][:3]
            req[seq].append((a, b, i))
        got = extract_regions(gby[n]["path"], req, validate=True)
        for i, c in enumerate(cands):
            s = got[i].upper()
            if sum(ch not in "ACGT" for ch in s) <= max_n_frac * len(s):
                seqdata[i].append((n, revcomp(s) if c[n][3] == "-" else s))
    return seqdata


def _write_loci(state, args, rdir, names, R, loci, ids):
    keep = list(range(len(loci)))
    if getattr(args, "orthology", "off") != "off":
        keep = _orthology_select(state, args, rdir, R, loci, ids=ids)
    ldir = os.path.join(rdir, "loci")
    os.makedirs(ldir, exist_ok=True)
    with open(os.path.join(rdir, "loci.tsv"), "w") as f:
        f.write("locus\tspecies\tsequence\tstart\tend\tstrand\tlength\talignment_identity\n")
        for k in keep:
            c, recs = loci[k]
            lid = ids[k]
            write_fasta(os.path.join(ldir, lid + ".fa"), recs)
            for n in names:
                s, a, b, strand, idy = c[n]
                f.write("%s\t%s\t%s\t%d\t%d\t%s\t%d\t%.2f\n" % (lid, n, s, a, b, strand, b - a + 1, idy))
    return [ids[k] for k in keep], names, R


def run_mafft(mafft, opts, src, dst, threads):
    cmd = [mafft] + shlex.split(opts) + ["--thread", str(threads), src]
    with open(dst + ".tmp", "w") as fo, open(dst + ".log", "w") as fe:
        r = subprocess.run(cmd, stdout=fo, stderr=fe)
    if r.returncode != 0 or os.path.getsize(dst + ".tmp") == 0:
        die("MAFFT failed on %s (see %s.log): %s" % (src, dst, " ".join(cmd)))
    os.replace(dst + ".tmp", dst)
    return cmd


def checked_alignment(src, dst):
    """Require one intact, aligned record per input, independent of output order and case."""
    before = read_fasta_str(src)
    after = read_fasta_str(dst)
    expected = dict(before)
    observed = dict(after)
    if (len(expected) != len(before) or len(observed) != len(after) or
            not observed or set(expected) != set(observed)):
        die("MAFFT returned missing, duplicate or unexpected sequence names in %s" % dst)
    if len({len(s) for s in observed.values()}) != 1:
        die("MAFFT returned unequal alignment lengths in %s" % dst)
    for name, seq in after:
        raw = expected[name].upper().replace("-", "")
        if not raw or seq.upper().replace("-", "") != raw:
            die("MAFFT changed the ungapped sequence of %s in %s" % (name, dst))
    return [(n, s.upper()) for n, s in after]


def alignment_stats(recs):
    recs = [(name, seq.upper()) for name, seq in recs]
    n = len(recs[0][1]) if recs else 0
    var = gaps = pinf = complete = 0
    for j in range(n):
        col = [s[j] for _, s in recs]
        bases = [c for c in col if c in "ACGT"]
        complete += len(bases) == len(col)
        gaps += sum(1 for c in col if c == "-")
        if len(set(bases)) > 1:
            var += 1
            cnt = defaultdict(int)
            for c in bases:
                cnt[c] += 1
            if sum(1 for v in cnt.values() if v >= 2) >= 2:
                pinf += 1
    cells = n * len(recs)
    return {"length": n, "complete": complete, "variable": var, "parsimony_informative": pinf,
            "gap_pct": round(100.0 * gaps / cells, 2) if cells else 0.0}


TREE_METHODS = ["concat", "astral", "bpp", "cf"]
TREE_ALIASES = {"ml": "concat", "iqtree": "concat", "supermatrix": "concat", "aster": "astral", "astral4": "astral",
                "astral3": "astral", "gcf": "cf", "scf": "cf", "concordance": "cf"}
TREE_METHOD_NAMES = {"concat": "concatenation + IQ-TREE", "astral": "gene trees + ASTRAL", "bpp": "BPP (MSC)",
                     "cf": "gCF / sCF"}
TREE_METHOD_ZH = {"concat": "串联 + IQ-TREE（最大似然）", "astral": "基因树 + ASTRAL（溯祖汇总法）",
                  "bpp": "BPP（多物种溯祖，贝叶斯）", "cf": "基因 / 位点一致性因子"}


def resolve_tree_methods(args):
    """Phylogenetic methods applied to the random loci"""
    ms = []
    for v in (getattr(args, "tree_methods", None) or "concat").split(","):
        v = v.strip().lower()
        if not v:
            continue
        for x in (TREE_METHODS if v == "all" else [TREE_ALIASES.get(v, v)]):
            if x not in TREE_METHODS:
                die("--tree-methods: unknown method '%s' (%s or all)" % (v, ", ".join(TREE_METHODS)))
            if x not in ms:
                ms.append(x)
    if "cf" in ms and "concat" not in ms:
        ms.insert(0, "concat")  # the concordance factors are computed on the concatenation tree
    return [m for m in TREE_METHODS if m in ms]


def bpp_modes(args):
    modes = []
    for v in (getattr(args, "bpp_mode", None) or "A01,A00").split(","):
        v = v.strip().upper()
        if not v:
            continue
        if v not in ("A00", "A01"):
            die("--bpp-mode: '%s': A01 (species tree) and/or A00 (divergence times and population sizes "
                "on a fixed tree)" % v)
        modes.append(v)
    return [m for m in ("A01", "A00") if m in modes]


def read_species_map(args, names):
    """genome -> species, for BPP (several genomes of a species are its
    individuals); default: one species per genome"""
    res = dict((n, n) for n in names)
    spec = getattr(args, "species_map", None)
    if not spec:
        return res
    items = []
    if os.path.isfile(spec):
        with open(spec) as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                p = line.split("\t") if "\t" in line else line.split()
                if len(p) < 2:
                    die("--species-map %s: expected 'GENOME<TAB>SPECIES': %s" % (spec, line))
                items.append((p[0].strip(), p[1].strip()))
    else:
        for it in spec.split(","):
            if not it.strip():
                continue
            if "=" not in it:
                die("--species-map: expected a file or GENOME=SPECIES,GENOME=SPECIES,...: '%s'" % it)
            g, s = it.split("=", 1)
            items.append((g.strip(), s.strip()))
    for g, s in items:
        if g not in res:
            die("--species-map: unknown genome '%s' (%s)" % (g, ", ".join(names)))
        res[g] = re.sub(r"[^A-Za-z0-9_.-]", "_", s) or "species"
    return res


def find_astral(args):
    """ASTRAL-IV (ASTER: astral4 / astral) or ASTRAL-III (java -jar astral.jar)"""
    given = getattr(args, "astral", None)
    if given and given.lower().endswith(".jar"):
        if not os.path.isfile(given):
            die("--astral: '%s' not found" % given)
        java = shutil.which("java")
        if not java:
            die("--astral %s needs java in the PATH" % given)
        return {"cmd": [java, "-jar", os.path.abspath(given)], "kind": "astral3", "version": os.path.basename(given)}
    exe = find_exe(given, ["astral4", "astral", "wastral"], "ASTRAL",
                   hint="conda install -c bioconda aster (ASTRAL-IV, astral4), or ASTRAL-III (--astral astral.5.7.8.jar)",
                   opt="--astral")
    text = ""
    for o in ("-h", "--help"):
        try:
            r = subprocess.run([exe, o], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                               timeout=30)
            text = r.stdout.decode("utf-8", "replace")
            if text.strip():
                break
        except Exception:
            pass
    base = os.path.basename(exe).lower()
    # ASTER takes -t THREADS; for the java ASTRAL-III (and its conda wrapper
    # 'astral') -t is the annotation level, so no -t is given
    aster = bool(re.search(r"ASTER|ASTRAL-IV|CASTLES|astral4|wASTRAL", text)) or \
        base.startswith(("astral4", "wastral", "astral-pro", "astral-hybrid"))
    ver = ""
    for line in text.splitlines():
        if re.search(r"ASTRAL|ASTER", line) and re.search(r"\d+\.\d+", line):
            ver = line.strip()
            break
    return {"cmd": [exe], "kind": "aster" if aster else "astral3", "version": ver or base}


def bpp_version(exe):
    for o in ("--version", "-v"):
        try:
            r = subprocess.run([exe, o], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                               timeout=60)
            t = r.stdout.decode("utf-8", "replace")
            m = re.search(r"bpp\s*v?(\d+)\.(\d+)\.(\d+)", t, re.I) or re.search(r"\bv?(\d+)\.(\d+)\.(\d+)", t)
            if m:
                line = [x for x in t.splitlines() if m.group(0) in x]
                return (int(m.group(1)), int(m.group(2)), int(m.group(3))), (line[0].strip() if line else m.group(0))
        except Exception:
            pass
    return (0, 0, 0), "version unknown"


def load_tree_spec(spec, leaves, what):
    """Rooted binary tree from a Newick string or file, on the given leaves"""
    text = spec
    if os.path.isfile(spec):
        with open(spec) as f:
            text = f.read()
    text = text.strip().split(";")[0] + ";"
    try:
        root = parse_newick(text)
    except Exception:
        die("%s: cannot parse the tree '%s'" % (what, spec))
    got = sorted(tree_leaves(root))
    if got != sorted(leaves):
        die("%s: the tree leaves (%s) must be exactly the species (%s)" % (what, ", ".join(got), ", ".join(sorted(leaves))))
    if len(root.children) != 2:
        die("%s: BPP needs a rooted binary tree (the root has %d children)" % (what, len(root.children)))
    return binarize(root)


def tree_tools(args, names, tmethods):
    """The programs needed by the tree methods (checked before any work)"""
    if not tmethods:
        die("--tree-methods must contain at least one method")
    if args.tree_partition and (args.tree_msa != "locus" or "concat" not in tmethods):
        die("--tree-partition requires --tree-msa locus and the concat tree method")
    if args.locus_min_gap < 0 or args.locus_len < 1 or not 0 <= args.max_n_frac <= 1:
        die("check --locus-min-gap (>= 0), --locus-len (> 0) and --max-n-frac (0 to 1)")
    t = {"mafft": find_exe(args.mafft, ["mafft"], "MAFFT")}
    if any(m in tmethods for m in ("concat", "astral", "cf")):
        t["iqtree"] = find_exe(args.iqtree, ["iqtree3", "iqtree2", "iqtree"], "IQ-TREE")
    if "astral" in tmethods:
        t["astral"] = find_astral(args)
    if "bpp" in tmethods:
        t["bpp"] = find_exe(args.bpp, ["bpp"], "BPP",
                            hint="a binary of https://github.com/bpp/bpp/releases (the bioconda bpp-* packages are Bio++, not BPP)",
                            opt="--bpp")
        if not bpp_modes(args):
            die("--bpp-mode must contain A01 or A00")
        if min(args.bpp_runs, args.bpp_nsample, args.bpp_sampfreq) < 1 or min(args.bpp_loci, args.bpp_burnin) < 0:
            die("invalid BPP chain, locus or sampling counts")
        smap = read_species_map(args, names)
        if args.bpp_tree:
            load_tree_spec(args.bpp_tree, sorted(set(smap.values())), "--bpp-tree")
        if len(set(smap.values())) < 2:
            die("BPP needs at least 2 species (--species-map)")
    if (args.bpp_rate or 0) < 0 or (args.gen_time or 0) < 0:
        die("--bpp-rate and --gen-time must be positive")
    return t


def alignment_files(ldir, loci):
    return [dict((n, s.upper()) for n, s in read_fasta_str(os.path.join(ldir, l + ".aln.fa"))) for l in loci]


def need_fasta(genomes, what, hint="mumsyn import --genome NAME=FASTA"):
    """genomes of an imported result (mumsyn import) without their FASTA file"""
    miss = [g["name"] for g in genomes if not g.get("path")]
    if miss:
        die("%s needs the genome sequences: no FASTA file for %s (%s)" % (what, ", ".join(miss), hint))


def _tree_inputs(out, state, ref, building=False, allow_missing=False, minimum=3):
    """Fingerprint exactly the reference-star alignments used by sample_loci."""
    if state.get("alignment_pending") or state.get("failed_pairs"):
        raise ValueError("the alignment run is incomplete; rerun the failed pairs before building a tree")
    names = [g["name"] for g in state["genomes"]]
    if len(names) < minimum or len(set(names)) != len(names):
        raise ValueError("orthology requires at least two distinct genome names" if minimum == 2 else
                         "the species tree requires at least three distinct genome names")
    if ref not in names:
        raise ValueError("--tree-ref: unknown genome '%s' (%s)" % (ref, ", ".join(names)))
    genomes, pairs = [], []
    for g in state["genomes"]:
        name, path = g["name"], g.get("path")
        expected = g.get("file") or {}
        digest = expected.get("sha256")
        # Re-read the bytes before sampling. A copied results directory may
        # still be plotted from its recorded inputs without the large FASTAs.
        if not allow_missing or (path and os.path.isfile(path)):
            if not path or not os.path.isfile(path):
                raise ValueError("missing FASTA for %s" % name)
            actual = file_record(path, None if building or os.name == "nt" else expected)["sha256"]
            if digest and digest != actual:
                raise ValueError("FASTA checksum changed for %s; realign before building a tree" % name)
            if building and not digest:
                if index_fasta(path) != [list(x) for x in g["seqs"]]:
                    raise ValueError("FASTA sequence index changed for %s; realign first" % name)
                log("warning: no original checksum for %s; only sequence IDs and lengths could be verified" % name)
            digest = actual
        if not digest:
            raise ValueError("no verifiable FASTA for %s" % name)
        genomes.append([name, digest])
        if name == ref:
            continue
        a, b = (ref, name) if [ref, name] in state["pairs"] else (name, ref)
        if [a, b] not in state["pairs"]:
            raise ValueError("no alignment between %s and %s; use --pairs ref or all" % (ref, name))
        fd = pair_prefix(out, a, b) + ".filter.delta"
        pairs.append([a, b, sha256_file(fd)])
    return {"genomes": genomes, "pairs": pairs, "method": state.get("method")}


def _current_tree(out, state):
    """Never mix a tree from another alignment run into this report."""
    path = os.path.join(out, "phylo", "tree.json")
    if not os.path.isfile(path):
        return None
    try:
        with open(path) as f:
            tree = json.load(f)
        names = [g["name"] for g in state["genomes"]]
        ref = tree.get("ref") or names[0]
        inputs = _tree_inputs(out, state, ref, allow_missing=True)
        if "inputs" in tree:
            if inputs != tree["inputs"]:
                raise ValueError("genomes or reference alignments have changed")
        else:
            # Legacy trees have no input digest. Require matching taxa and
            # reject newer alignments or run state, even when labels match.
            mtime = os.path.getmtime(path)
            sources = [os.path.join(out, "mumsyn.json")] + [
                pair_prefix(out, a, b) + ".filter.delta" for a, b, _ in inputs["pairs"]]
            if any(os.path.getmtime(p) > mtime for p in sources):
                raise ValueError("legacy tree predates the current alignment run")
        for name, meta in (tree.get("orthology") or {}).get("extra_fastas", {}).items():
            src = meta["path"]
            if os.path.isfile(src) and file_record(src, meta if os.name != "nt" else None)["sha256"] != meta["sha256"]:
                raise ValueError("orthology FASTA changed for " + name)
        methods = tree.get("methods") or {"concat": tree}
        for method, result in methods.items():
            if result.get("newick"):
                expected = names
                if method == "bpp" and result.get("species_map"):
                    mapping = result["species_map"]
                    if set(mapping) != set(names):
                        raise ValueError("BPP individual names differ from the current genomes")
                    expected = set(mapping.values())
                if sorted(tree_leaves(parse_newick(result["newick"]))) != sorted(expected):
                    raise ValueError("tree taxa differ from the current genomes")
        return tree
    except (OSError, ValueError, TypeError, AttributeError, KeyError, IndexError, SystemExit) as e:
        log("warning: omitting stale or invalid species tree in %s (%s)" % (out, e))
        return None


def do_orthology(args):
    """Publish only complete audits, without running tree tools or modifying phylo."""
    args.out = os.path.abspath(args.out)
    state = load_state(args.out)
    if "methods" in state:
        die("choose one aligner result with -o DIR/METHOD for orthology")
    need_fasta(state["genomes"], "orthology")
    names = [g["name"] for g in state["genomes"]]
    if not names or args.threads < 1 or args.block_gap < 0 or args.min_block_alns < 1 or (
            args.min_block is not None and args.min_block < 0):
        die("invalid genomes, thread count or synteny parameters")
    ref = args.tree_ref or names[0]
    extra = _orthology_settings(args, names)
    dest = os.path.abspath(args.output_dir or os.path.join(args.out, "orthology"))
    if os.path.lexists(dest):
        die("orthology output already exists, choose a fresh --output-dir: " + dest)
    phylo = os.path.normcase(os.path.realpath(os.path.join(args.out, "phylo")))
    target = os.path.normcase(os.path.realpath(dest))
    if target == phylo or target.startswith(phylo + os.sep):
        die("choose an orthology output directory outside phylo")
    try:
        inputs = _tree_inputs(args.out, state, ref, building=True, minimum=2)
        sources = {n: file_record(path) for n, path in extra.items()}
        table = file_record(args.candidates) if args.candidates else None
        parent = os.path.dirname(dest)
        os.makedirs(parent, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix=".orthology-", dir=parent) as tmp:
            staged = os.path.join(tmp, "audit")
            os.mkdir(staged)
            sample_loci(state, args, staged)
            if _tree_inputs(args.out, state, ref, minimum=2) != inputs:
                raise ValueError("Alignment inputs changed during orthology screening")
            for n, path in extra.items():
                if sha256_file(path) != sources[n]["sha256"]:
                    raise ValueError("Orthology FASTA changed for " + n)
            if table and sha256_file(table["path"]) != table["sha256"]:
                raise ValueError("Candidate table changed during orthology screening")
            summary = os.path.join(staged, "summary.json")
            with open(summary) as f:
                info = json.load(f)
            info.update(inputs=inputs, extra_fastas=sources, candidate_table=table,
                        seed=None if table else args.seed, locus_min_gap=args.locus_min_gap,
                        max_n_frac=args.max_n_frac)
            with open(summary, "w") as f:
                json.dump(info, f, indent=2)
                f.write("\n")
            if os.path.lexists(dest):
                raise ValueError("Orthology output directory appeared during screening: " + dest)
            os.rename(staged, dest)
    except (OSError, ValueError) as exc:
        die("orthology: %s" % exc)
    log("orthology: decisions and retained loci in %s" % dest)
    if info["retained"] < args.orthology_min_loci:
        die("orthology: below minimum of %d loci, see %s" % (args.orthology_min_loci, dest))


def do_tree(args, state):
    """Build in a private sibling and switch only after every method succeeded."""
    need_fasta(state["genomes"], "the species tree")
    names = [g["name"] for g in state["genomes"]]
    if len(names) < 3:
        log("species tree: at least 3 genomes are needed, skipped")
        return None
    if args.outgroup and args.outgroup not in names:
        die("--outgroup: unknown genome '%s'" % args.outgroup)
    try:
        inputs = _tree_inputs(args.out, state, args.tree_ref or names[0], building=True)
        table = file_record(args.candidates) if getattr(args, "candidates", None) else None
    except (OSError, ValueError) as e:
        die(str(e))
    extra = _orthology_settings(args, names)
    sources = {n: file_record(os.path.abspath(p)) for n, p in extra.items()}
    final = os.path.join(args.out, "phylo")
    if os.path.islink(final) or (os.path.exists(final) and not os.path.isdir(final)):
        die("refusing to replace a symlink or non-directory: %s" % final)
    staged = tempfile.mkdtemp(prefix=".phylo-build-", dir=args.out)
    try:
        info = _build_tree(args, state, staged)
        try:
            current = _tree_inputs(args.out, state, args.tree_ref or names[0])
        except (OSError, ValueError) as e:
            die(str(e))
        if current != inputs:
            die("alignment inputs changed during tree inference; please realign")
        # Update both absolute command paths and relative BPP run paths.
        info = json.loads(json.dumps(info).replace(os.path.basename(staged), "phylo"))
        info["inputs"] = inputs
        if getattr(args, "orthology", "off") != "off":
            for name, path in extra.items():
                if sha256_file(path) != sources[name]["sha256"]:
                    die("orthology FASTA changed during inference for " + name)
            with open(os.path.join(staged, "orthology", "summary.json")) as fh:
                info["orthology"] = json.load(fh)
            if table:
                if sha256_file(table["path"]) != table["sha256"]:
                    die("candidate table changed during inference")
                info["requested_loci"] = info["orthology"]["loci"]
                info["orthology"]["candidate_table"] = table
            info["orthology"]["extra_fastas"] = sources
            info["strict_loci"] = True
        with open(os.path.join(staged, "tree.json"), "w") as f:
            json.dump(info, f, indent=1)
        backup = None
        if os.path.exists(final):
            backup = tempfile.mkdtemp(prefix=".phylo-previous-", dir=args.out)
            os.replace(final, os.path.join(backup, "phylo"))
        try:
            os.replace(staged, final)
        except BaseException:
            if backup and not os.path.exists(final):
                os.replace(os.path.join(backup, "phylo"), final)
                os.rmdir(backup)
            raise
    except BaseException:
        if os.path.isdir(staged) and os.listdir(staged):
            log("species tree: incomplete results and diagnostic logs retained in %s" % staged)
        elif os.path.isdir(staged):
            os.rmdir(staged)
        raise
    if backup:
        log("species tree: previous results saved in %s" % backup)
    log("species tree: results in %s" % final)
    return info


def _build_tree(args, state, rdir):
    names = [g["name"] for g in state["genomes"]]
    tmethods = resolve_tree_methods(args)
    tools = tree_tools(args, names, tmethods)
    mafft = tools["mafft"]
    loci, names, R = sample_loci(state, args, rdir)
    threads = max(1, args.threads)
    ldir = os.path.join(rdir, "loci")
    aln = os.path.join(rdir, "concat.aln.fa")
    part = None
    msa = args.tree_msa
    per_locus = msa == "locus" or any(m in tmethods for m in ("astral", "bpp", "cf"))
    t0 = time.time()
    mafft_cmd = []
    if per_locus:
        log("species tree: MAFFT on %d loci (%d in parallel)" % (len(loci), threads))
        with concurrent.futures.ThreadPoolExecutor(max_workers=threads) as ex:
            futs = [ex.submit(run_mafft, mafft, args.mafft_opts, os.path.join(ldir, l + ".fa"),
                              os.path.join(ldir, l + ".aln.fa"), 1) for l in loci]
            for fu in futs:
                mafft_cmd = fu.result()
        if msa == "concat" and "concat" in tmethods:
            for l in loci:
                checked_alignment(os.path.join(ldir, l + ".fa"), os.path.join(ldir, l + ".aln.fa"))
        mafft_cmd = mafft_cmd[:-1] + ["phylo/loci/locus_NNNN.fa"]
    if msa == "concat" and "concat" in tmethods:
        # concatenate the raw loci, then a single MAFFT alignment
        recs = dict((n, []) for n in names)
        for l in loci:
            for n, s in read_fasta_str(os.path.join(ldir, l + ".fa")):
                recs[n].append(s)
        raw = os.path.join(rdir, "concat.fa")
        write_fasta(raw, [(n, "".join(recs[n])) for n in names])
        log("species tree: MAFFT on the concatenation of %d loci (%d threads)" % (len(loci), threads))
        cmd = run_mafft(mafft, args.mafft_opts, raw, aln, threads)
        write_fasta(aln, checked_alignment(raw, aln))
        mafft_cmd = (mafft_cmd + ["+"] if mafft_cmd else []) + cmd
    else:
        msa = "locus"
        # supermatrix: the loci in the same order for every species
        concat = dict((n, []) for n in names)
        charsets = []
        pos = 1
        for l in loci:
            recs = dict(checked_alignment(os.path.join(ldir, l + ".fa"), os.path.join(ldir, l + ".aln.fa")))
            ln = len(next(iter(recs.values())))
            for n in names:
                concat[n].append(recs[n])
            charsets.append((l, pos, pos + ln - 1))
            pos += ln
        write_fasta(aln, [(n, "".join(concat[n])) for n in names])
        part = os.path.join(rdir, "partitions.nex")
        with open(part, "w") as f:
            f.write("#nexus\nbegin sets;\n")
            for l, a, b in charsets:
                f.write("  charset %s = %d-%d;\n" % (l, a, b))
            f.write("end;\n")
    log("species tree: alignment done in %.0f s" % (time.time() - t0))
    st = alignment_stats(read_fasta_str(aln))
    ntaxa = len(names)
    info = {"loci": len(loci), "locus_len": args.locus_len, "ref": R, "seed": args.seed, "msa": msa,
            "strict_loci": args.strict_loci, "locus_min_gap": args.locus_min_gap,
            "max_n_frac": args.max_n_frac, "requested_loci": args.loci,
            "alignment": st, "model": "", "iqtree": "", "iqtree_cmd": "", "mafft_cmd": " ".join(mafft_cmd),
            "newick": None, "outgroup": args.outgroup or "", "bootstrap": 0, "tree_methods": tmethods,
            "methods": {}}
    if args.outgroup and args.outgroup not in names:
        die("--outgroup: unknown genome '%s'" % args.outgroup)

    # 1. concatenation + IQ-TREE
    if "concat" in tmethods:
        res = run_concat_iqtree(args, tools["iqtree"], aln, part, names, rdir, threads)
        info.update({"model": res["model"], "iqtree": res["version"], "iqtree_cmd": res["cmd"],
                     "newick": res["newick"], "bootstrap": res["bootstrap"]})
        info["methods"]["concat"] = res
    # 2. gene trees (ASTRAL, gCF)
    gt = None
    if ("astral" in tmethods or "cf" in tmethods):
        if ntaxa < 4:
            log("warning: ASTRAL and the concordance factors need at least 4 genomes: skipped")
        else:
            gt = infer_gene_trees(args, tools["iqtree"], loci, ldir, rdir, threads)
            info["gene_trees"] = gt
    if gt and "astral" in tmethods:
        info["methods"]["astral"] = run_astral(args, tools["astral"], gt, rdir, threads)
    if gt and "cf" in tmethods and "concat" in info["methods"]:
        cf = run_concordance(args, tools["iqtree"], info["methods"]["concat"], gt, aln, rdir, threads)
        if cf:
            info["methods"]["cf"] = cf
    # 3. BPP
    if "bpp" in tmethods:
        info["methods"]["bpp"] = run_bpp(args, tools["bpp"], loci, ldir, names, rdir, threads,
                                         info["methods"].get("concat"))
    # Robinson-Foulds distances between the trees of the methods
    trees = [(m, info["methods"][m]["newick"]) for m in ("concat", "astral", "bpp") if m in info["methods"]]
    rf = {}
    for a, ta in trees:
        for b, tb in trees:
            sa, la = tree_splits(ta)
            sb, lb = tree_splits(tb)
            rf["%s|%s" % (a, b)] = len(sa ^ sb) if la == lb else None
    info["rf"] = rf
    if info["newick"] is None and trees:
        info["newick"] = trees[0][1]
    with open(os.path.join(rdir, "tree_methods.tsv"), "w") as f:
        f.write("method\tdescription\t%s\tnewick\n" % "\t".join("RF_" + m for m, _ in trees))
        for a, ta in trees:
            f.write("%s\t%s\t%s\t%s\n" % (a, TREE_METHOD_NAMES[a], "\t".join(
                "" if rf["%s|%s" % (a, b)] is None else str(rf["%s|%s" % (a, b)]) for b, _ in trees), ta))
        if "cf" in info["methods"]:
            f.write("cf\t%s\t%s\t%s\n" % (TREE_METHOD_NAMES["cf"], "\t".join("" for _ in trees),
                                          info["methods"]["cf"]["newick"]))
    if len(trees) > 1:
        log("species trees: " + "; ".join("%s vs %s RF %s" % (a, b, "n/a (other leaves)" if rf["%s|%s" % (a, b)] is None
                                                               else rf["%s|%s" % (a, b)])
                                          for i, (a, _) in enumerate(trees) for b, _ in trees[i + 1:]))
    return info


def run_concat_iqtree(args, iqtree, aln, part, names, rdir, threads):
    major, vtext = iqtree_major(iqtree)
    prefix = os.path.join(rdir, "species_tree")
    ntaxa = len(names)
    if major >= 2:
        cmd = [iqtree, "-s", aln, "--prefix", prefix, "-T", str(threads), "-m", args.iqtree_model, "-redo",
               "--seed", str(args.seed)]
        if args.bootstrap and ntaxa >= 4:
            cmd += ["-B", str(args.bootstrap)]
        if args.tree_partition and part:
            cmd += ["-p", part]
    else:
        cmd = [iqtree, "-s", aln, "-pre", prefix, "-nt", str(threads), "-m", args.iqtree_model, "-redo",
               "-seed", str(args.seed)]
        if args.bootstrap and ntaxa >= 4:
            cmd += ["-bb", str(args.bootstrap)]
        if args.tree_partition and part:
            cmd += ["-spp", part]
    if args.outgroup:
        cmd += ["-o", args.outgroup]
    cmd += shlex.split(args.iqtree_opts or "")
    log("species tree: " + " ".join(cmd))
    t0 = time.time()
    with open(prefix + ".stdout", "w") as fo:
        r = subprocess.run(cmd, stdout=fo, stderr=subprocess.STDOUT)
    if r.returncode != 0 or not os.path.isfile(prefix + ".treefile"):
        die("IQ-TREE failed (see %s.stdout and %s.log)" % (prefix, prefix))
    log("species tree: IQ-TREE done in %.0f s, tree in %s.treefile" % (time.time() - t0, prefix))
    model = ""
    if os.path.isfile(prefix + ".iqtree"):
        with open(prefix + ".iqtree") as f:
            for line in f:
                m = re.match(r"\s*Best-fit model according to (\w+):\s*(\S+)", line)
                if m:
                    model = "%s (%s)" % (m.group(2), m.group(1))
                    break
                m = re.match(r"\s*Model of substitution:\s*(\S+)", line)
                if m and not model:
                    model = m.group(1)
    with open(prefix + ".treefile") as f:
        newick = f.read().strip()
    return {"newick": newick, "treefile": prefix + ".treefile", "model": model, "version": vtext,
            "cmd": " ".join(cmd), "bootstrap": args.bootstrap if ntaxa >= 4 else 0, "seconds": round(time.time() - t0)}


# ---------------------------------------------------------------------------
# Gene trees, ASTRAL, concordance factors
# ---------------------------------------------------------------------------
def infer_gene_trees(args, iqtree, loci, ldir, rdir, threads):
    """One IQ-TREE tree per locus (IQ-TREE 2/3: -S on the directory of the
    locus alignments; IQ-TREE 1: one run per locus, in parallel)"""
    gdir = os.path.join(rdir, "genetrees")
    adir = os.path.join(gdir, "alignments")
    os.makedirs(adir, exist_ok=True)
    for l in loci:
        shutil.copyfile(os.path.join(ldir, l + ".aln.fa"), os.path.join(adir, l + ".fa"))
    ver, vtext = iqtree_version(iqtree)
    prefix = os.path.join(gdir, "loci")
    t0 = time.time()
    if ver[0] >= 2:
        cmd = [iqtree, "-S", adir, "--prefix", prefix, "-m", args.genetree_model, "-T", str(threads), "-redo",
               "--seed", str(args.seed)] + shlex.split(args.genetree_opts or "")
        log("gene trees: " + " ".join(cmd))
        with open(prefix + ".stdout", "w") as fo:
            r = subprocess.run(cmd, stdout=fo, stderr=subprocess.STDOUT)
        if r.returncode != 0 or not os.path.isfile(prefix + ".treefile"):
            die("IQ-TREE (gene trees) failed (see %s.stdout and %s.log)" % (prefix, prefix))
        shown = " ".join(cmd)
    else:
        def one(l):
            p = os.path.join(gdir, l)
            c = [iqtree, "-s", os.path.join(adir, l + ".fa"), "-pre", p, "-m", args.genetree_model, "-nt", "1",
                 "-redo", "-seed", str(args.seed), "-quiet"] + shlex.split(args.genetree_opts or "")
            with open(p + ".stdout", "w") as fo:
                r = subprocess.run(c, stdout=fo, stderr=subprocess.STDOUT)
            if r.returncode != 0 or not os.path.isfile(p + ".treefile"):
                die("IQ-TREE failed on %s (see %s.stdout)" % (l, p))
            with open(p + ".treefile") as f:
                return c, f.read().strip()
        log("gene trees: IQ-TREE 1 on each of the %d loci (%d in parallel)" % (len(loci), threads))
        with concurrent.futures.ThreadPoolExecutor(max_workers=threads) as ex:
            res = list(ex.map(one, loci))
        with open(prefix + ".treefile", "w") as f:
            for _, t in res:
                f.write(t + "\n")
        shown = " ".join(res[0][0]).replace(loci[0], "locus_NNNN")
    with open(prefix + ".treefile") as f:
        trees = [t.strip() for t in f if t.strip()]
    if len(trees) != len(loci):
        log("warning: %d gene trees for %d loci" % (len(trees), len(loci)))
    log("gene trees: %d trees in %.0f s (%s.treefile)" % (len(trees), time.time() - t0, prefix))
    bm = prefix + ".best_model.nex"
    return {"file": prefix + ".treefile", "n": len(trees), "cmd": shown, "version": list(ver), "vtext": vtext,
            "best_model": bm if os.path.isfile(bm) else None, "adir": adir, "seconds": round(time.time() - t0)}


def run_astral(args, tool, gt, rdir, threads):
    adir = os.path.join(rdir, "astral")
    os.makedirs(adir, exist_ok=True)
    out = os.path.join(adir, "astral.tre")
    cmd = tool["cmd"] + ["-i", gt["file"], "-o", out]
    if tool["kind"] == "aster":
        cmd += ["-t", str(threads)]
    cmd += shlex.split(args.astral_opts or "")
    log("ASTRAL: " + " ".join(cmd))
    t0 = time.time()
    with open(os.path.join(adir, "astral.log"), "w") as fo:
        r = subprocess.run(cmd, stdout=fo, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL)
    if r.returncode != 0 or not os.path.isfile(out) or os.path.getsize(out) == 0:
        die("ASTRAL failed (see %s)" % os.path.join(adir, "astral.log"))
    with open(out) as f:
        text = [l.strip() for l in f if "(" in l]
    if not text:
        die("ASTRAL: no tree in %s" % out)
    root = parse_newick(text[0])
    for n in tree_nodes(root):
        if n.children and n.support:
            m = re.search(r"pp1=([0-9.eE+-]+)", n.support)
            v = m.group(1) if m else n.support.strip("'[]")
            try:
                n.support = "%.2f" % float(v)
            except ValueError:
                pass
    newick = to_newick(root, tip_lengths=False)
    # gene trees with the same (unrooted) topology as the species tree
    sp, lv = tree_splits(newick)
    same = 0
    with open(gt["file"]) as f:
        for t in f:
            if t.strip():
                s, l2 = tree_splits(t)
                same += s == sp and l2 == lv
    log("ASTRAL done in %.0f s: %s (%d of %d gene trees with this topology)" % (time.time() - t0, newick, same, gt["n"]))
    return {"newick": newick, "file": out, "cmd": " ".join(cmd), "version": tool["version"], "kind": tool["kind"],
            "gene_trees": gt["n"], "identical_gene_trees": same, "seconds": round(time.time() - t0)}


def split_key(side, allset):
    first = min(allset)
    return frozenset(side) if first not in side else frozenset(allset - side)


def node_splits(root):
    """internal node -> split key (unrooted)"""
    sets = {}

    def walk(n):
        s = frozenset([n.name]) if not n.children else frozenset().union(*[walk(c) for c in n.children])
        sets[id(n)] = s
        return s
    allset = walk(root)
    res = {}
    for n in tree_nodes(root):
        s = sets[id(n)]
        if n.children and n.parent is not None and 1 < len(s) < len(allset) - 1:
            res[id(n)] = split_key(s, allset)
    return res, allset


def read_cf(prefix, key):
    """Concordance factors of IQ-TREE (.cf.stat, .cf.branch): split -> value"""
    st, br = prefix + ".cf.stat", prefix + ".cf.branch"
    if not (os.path.isfile(st) and os.path.isfile(br)):
        return {}
    rows, hdr = {}, None
    with open(st) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            fl = line.split()
            if hdr is None:
                hdr = fl
                continue
            r = dict(zip(hdr, fl))
            rows[r.get("ID")] = r
    with open(br) as f:
        root = parse_newick(f.read())
    splits, _ = node_splits(root)
    res = {}
    for n in tree_nodes(root):
        if id(n) in splits and n.support in rows and key in rows[n.support]:
            res[splits[id(n)]] = rows[n.support][key]
    return res


def run_concordance(args, iqtree, concat, gt, aln, rdir, threads):
    """Gene (gCF) and site (sCF) concordance factors of the branches of the
    concatenation tree"""
    ver, vtext = iqtree_version(iqtree)
    if ver[0] < 2:
        log("warning: the concordance factors need IQ-TREE 2 or later (%s): skipped" % vtext)
        return None
    cdir = os.path.join(rdir, "concordance")
    os.makedirs(cdir, exist_ok=True)
    tree = concat["treefile"]
    pg, ps = os.path.join(cdir, "gcf"), os.path.join(cdir, "scf")
    cmd_g = [iqtree, "-t", tree, "--gcf", gt["file"], "--prefix", pg, "-redo"]
    if ver >= (2, 2, 2):  # likelihood based sCF
        cmd_s = [iqtree, "-te", tree, "-p", gt.get("best_model") or gt["adir"], "--scfl", "100", "--prefix", ps,
                 "-T", str(threads), "-redo", "--seed", str(args.seed)]
    else:
        cmd_s = [iqtree, "-t", tree, "-s", aln, "--scf", "100", "--prefix", ps, "-T", str(threads), "-redo",
                 "--seed", str(args.seed)]
    t0 = time.time()
    ok = []
    for cmd, p, what in ((cmd_g, pg, "gCF"), (cmd_s, ps, "sCF")):
        log("%s: %s" % (what, " ".join(cmd)))
        with open(p + ".stdout", "w") as fo:
            r = subprocess.run(cmd, stdout=fo, stderr=subprocess.STDOUT)
        if r.returncode != 0 or not os.path.isfile(p + ".cf.stat"):
            log("warning: IQ-TREE %s failed (see %s.stdout)" % (what, p))
        else:
            ok.append(what)
    if not ok:
        return None
    g, s = read_cf(pg, "gCF"), read_cf(ps, "sCF")
    root = parse_newick(concat["newick"])
    splits, allset = node_splits(root)
    branches = []
    for n in tree_nodes(root):
        if id(n) not in splits:
            continue
        k = splits[id(n)]
        boot = n.support or "-"
        gv, sv = g.get(k), s.get(k)
        n.support = "%s/%s/%s" % (boot, fmt_cf(gv), fmt_cf(sv))
        # the side without the outgroup (or the smaller side) names the branch
        side = k
        other = allset - k
        if (args.outgroup and args.outgroup in k) or (not args.outgroup and len(other) < len(k)):
            side = other
        branches.append({"clade": ",".join(sorted(side)), "bootstrap": boot, "gCF": gv, "sCF": sv})
    newick = to_newick(root)
    with open(os.path.join(cdir, "concordance.tree"), "w") as f:
        f.write(newick + "\n")
    with open(os.path.join(cdir, "concordance.tsv"), "w") as f:
        f.write("clade\tbootstrap\tgCF\tsCF\n")
        for b in branches:
            f.write("%s\t%s\t%s\t%s\n" % (b["clade"], b["bootstrap"], b["gCF"] or "", b["sCF"] or ""))
    log("concordance factors (%s) in %.0f s: %s" % ("+".join(ok), time.time() - t0, newick))
    return {"newick": newick, "branches": branches, "cmd_gcf": " ".join(cmd_g), "cmd_scf": " ".join(cmd_s),
            "version": vtext, "computed": ok}


def fmt_cf(v):
    if v is None:
        return "-"
    try:
        return "%.1f" % float(v)
    except ValueError:
        return str(v)


# ---------------------------------------------------------------------------
# BPP (multispecies coalescent)
# ---------------------------------------------------------------------------
# Control file dialects of BPP 4.x, newest first: output files (jobname
# since 4.8, outfile/mcmcfile before), finetune syntax (key:value since
# 4.8.1), priors (invgamma/gamma keyword, plain "a b [e]" in early 4.x)
BPP_DIALECTS = [
    {"name": "4.8", "out": "jobname", "finetune": "new", "prior": "keyword"},
    {"name": "4.8.0", "out": "outfile", "finetune": "new", "prior": "keyword"},
    {"name": "4.3-4.7", "out": "outfile", "finetune": "old", "prior": "keyword"},
    {"name": "4.0-4.2", "out": "outfile", "finetune": "old", "prior": "numeric"},
]


def bpp_safe_names(names):
    res, used = {}, set()
    for n in names:
        b = re.sub(r"[^A-Za-z0-9_]", "_", n) or "sp"
        if b[0].isdigit():
            b = "S" + b
        base, k = b, 1
        while b in used:
            k += 1
            b = "%s_%d" % (base, k)
        used.add(b)
        res[n] = b
    return res


def bpp_prior(value, kind, dialect):
    v = value.split()
    if not v:
        die("empty BPP %s prior" % kind)
    if dialect["prior"] == "keyword":
        if v[0] not in ("invgamma", "gamma"):
            v = ["invgamma"] + v
        # theta is integrated out by default before BPP 4.8.2: 'e' = estimate
        # (a no-op since 4.8.2)
        if kind == "theta" and v[0] == "invgamma" and not any(x in ("e", "E", "int") for x in v[3:]):
            v.append("e")
    else:
        if v[0] == "invgamma":
            v = v[1:]
        if kind == "theta" and v[0] != "gamma" and not any(x in ("e", "E") for x in v[2:]):
            v.append("e")
    return " ".join(v)


def pdistances(alns, names, max_loci=200):
    """mean p-distance between the genomes over the loci (sites with A, C, G
    or T in both)"""
    if len(names) > 10:
        max_loci = 100
    tot, cnt = defaultdict(float), defaultdict(int)
    for recs in alns[:max_loci]:
        for i in range(len(names)):
            x = recs.get(names[i])
            if not x:
                continue
            for j in range(i + 1, len(names)):
                y = recs.get(names[j])
                if not y:
                    continue
                d = n = 0
                for p, q in zip(x, y):
                    if p in "ACGT" and q in "ACGT":
                        n += 1
                        d += p != q
                if n:
                    tot[(i, j)] += float(d) / n
                    cnt[(i, j)] += 1
    D = {}
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            v = tot[(i, j)] / cnt[(i, j)] if cnt[(i, j)] else 0.0
            D[(names[i], names[j])] = D[(names[j], names[i])] = v
    return D


def upgma(names, D):
    """Rooted ultrametric tree (TNode) from a distance dict"""
    nodes = {}
    for k, n in enumerate(names):
        t = TNode()
        t.name = n
        nodes[k] = (t, 1, 0.0)
    dist = {}
    for a in range(len(names)):
        for b in range(a + 1, len(names)):
            dist[(a, b)] = D.get((names[a], names[b]), 0.0)
    nid = len(names)
    while len(nodes) > 1:
        a, b = min(dist, key=lambda k: (dist[k], k))
        ta, na, ha = nodes.pop(a)
        tb, nb, hb = nodes.pop(b)
        h = max(dist[(a, b)] / 2.0, ha, hb)
        t = TNode()
        for c, hc in ((ta, ha), (tb, hb)):
            c.length = h - hc
            c.parent = t
            t.children.append(c)
        newd = {}
        for (x, y), v in dist.items():
            if a in (x, y) or b in (x, y):
                continue
            newd[(x, y)] = v
        for k in nodes:
            dak = dist[(min(a, k), max(a, k))]
            dbk = dist[(min(b, k), max(b, k))]
            newd[(k, nid)] = (na * dak + nb * dbk) / float(na + nb)
        dist = newd
        nodes[nid] = (t, na + nb, h)
        nid += 1
    return list(nodes.values())[0][0]


def bpp_tree_string(root, namefn):
    def rec(n):
        if not n.children:
            return namefn(n.name)
        return "(" + ", ".join(rec(c) for c in n.children) + ")"
    return rec(root) + ";"


def bpp_ctl(d, mode, seed, species, counts, tree, nloci, theta, tau, args, threads, pin_start):
    out = ["jobname = out"] if d["out"] == "jobname" else ["outfile = out.txt", "mcmcfile = out.mcmc.txt"]
    pad = " " * 15
    lines = ["* BPP control file written by mumsyn (GenoAstra %s), analysis %s" % (VERSION, mode),
             "seed = %d" % seed, "seqfile = ../loci.txt", "Imapfile = ../imap.txt"] + out + [
        "speciesdelimitation = 0",
        "speciestree = %d" % (1 if mode == "A01" else 0)]
    if mode == "A01":
        lines.append("speciesmodelprior = 1  * uniform rooted trees")
    lines += ["species&tree = %d  %s" % (len(species), "  ".join(species)),
              pad + "  ".join(str(c) for c in counts),
              pad + tree,
              "phase = %s" % " ".join("0" for _ in species),
              "usedata = 1",
              "nloci = %d" % nloci,
              "cleandata = 0",
              "thetaprior = %s" % bpp_prior(theta, "theta", d),
              "tauprior = %s" % bpp_prior(tau, "tau", d)]
    if args.bpp_model:
        lines.append("model = %s" % args.bpp_model)
    lines.append("finetune = 1" if d["finetune"] == "new" else
                 "finetune = 1: .01 .0001 .005 .0005 .2 .01 .01 .01  * auto")
    lines += ["print = 1 0 0 0", "burnin = %d" % args.bpp_burnin, "sampfreq = %d" % args.bpp_sampfreq,
              "nsample = %d" % args.bpp_nsample,
              "threads = %d%s" % (threads, (" %d 1" % pin_start) if pin_start else "")]
    for extra in (args.bpp_opts or "").split(";"):
        if extra.strip():
            lines.append(extra.strip())
    return "\n".join(lines) + "\n"


BPP_LOCK = threading.Lock()


def bpp_job(exe, rundir, make_ctl, dialects):
    """Run BPP in rundir, trying the control file dialects until one is
    accepted; returns the dialect"""
    os.makedirs(rundir, exist_ok=True)
    tried, errors = [], []
    logf = os.path.join(rundir, "bpp.log")
    if os.path.isfile(logf):
        os.remove(logf)
    for d in list(dialects):
        for f in os.listdir(rundir):
            if f.startswith("out.") or f in ("SeedUsed", "FigTree.tre") or f.endswith(".chk"):
                os.remove(os.path.join(rundir, f))
        with open(os.path.join(rundir, "bpp.ctl"), "w") as f:
            f.write(make_ctl(d))
        with open(logf, "a") as fo:
            fo.write("# %s --cfile bpp.ctl (control file dialect of BPP %s)\n" % (exe, d["name"]))
            fo.flush()
            pos = fo.tell()
            r = subprocess.run([exe, "--cfile", "bpp.ctl"], cwd=rundir, stdout=fo, stderr=subprocess.STDOUT,
                               stdin=subprocess.DEVNULL)
        mc = os.path.join(rundir, "out.mcmc.txt")
        if r.returncode == 0 and os.path.isfile(os.path.join(rundir, "out.txt")) and os.path.isfile(mc):
            with BPP_LOCK:  # the next jobs start with this dialect
                if d in dialects and dialects[0] is not d:
                    dialects.remove(d)
                    dialects.insert(0, d)
            return d
        tried.append(d["name"])
        with open(logf, "rb") as f:
            f.seek(pos)
            tail = f.read()[-3000:].decode("utf-8", "replace").replace("\r", "\n")
        lines = [l.strip() for l in tail.split("\n") if l.strip()]
        err = [l for l in lines if re.search(r"error|unknown|invalid", l, re.I)]
        errors.append("%s: %s" % (d["name"], (err or lines or ["exit status %d" % r.returncode])[-1]))
        if os.path.isfile(mc) and os.path.getsize(mc) > 0:
            break  # failed during the MCMC: not a control file problem
    die("BPP failed in %s (see %s); control file dialects tried: %s" % (rundir, logf, "; ".join(errors)))


def tree_leaves(root):
    return [n.name for n in tree_nodes(root) if not n.children]


def tree_nodes(root):
    res, stack = [], [root]
    while stack:
        n = stack.pop()
        res.append(n)
        stack.extend(reversed(n.children))
    return res


def binarize(root):
    """Resolve multifurcations (arbitrarily, with zero length branches)"""
    for n in tree_nodes(root):
        while len(n.children) > 2:
            a, b = n.children[0], n.children[1]
            t = TNode()
            t.parent = n
            for c in (a, b):
                c.parent = t
                t.children.append(c)
            n.children = [t] + n.children[2:]
    return root


def canon_rooted(n):
    if not n.children:
        return n.name
    return "(" + ",".join(sorted(canon_rooted(c) for c in n.children)) + ")"


def rooted_clades(root):
    res = set()

    def walk(n):
        if not n.children:
            return frozenset([n.name])
        s = frozenset().union(*[walk(c) for c in n.children])
        if n.parent is not None:
            res.add(s)
        return s
    walk(root)
    return res


def parse_bpp_a01(path):
    """Summary of a BPP A01 run (out.txt): the sampled trees and their
    posterior probabilities, the MAP tree with clade supports"""
    with open(path, errors="replace") as f:
        text = f.read()
    i = text.rfind("(A) Best trees in the sample")
    if i < 0:
        die("BPP: no species tree summary in %s" % path)
    sec = text[i:]
    trees = []
    for line in sec.split("\n")[1:]:
        if re.match(r"\s*\(B\)", line):
            break
        m = re.match(r"\s*(\d+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)\s+(\(.*?;)", line)
        if m:
            trees.append((int(m.group(1)), float(m.group(2)), m.group(4)))

    def after(header):
        k = sec.find(header)
        if k < 0:
            return None
        for l in sec[k:].split("\n")[1:]:
            if l.strip():
                return l.strip()
        return None
    best = after("(D) Best tree") or ""
    pm = re.search(r"\[P\s*=\s*([0-9.eE+-]+)\]", best)
    cons = after("(C) Majority-rule consensus tree") or ""
    if not trees:
        die("BPP: no sampled tree in %s" % path)
    return {"trees": trees, "best": best.split(";")[0] + ";" if best else trees[0][2],
            "best_p": float(pm.group(1)) if pm else trees[0][1],
            "consensus": cons.split(";")[0] + ";" if cons else ""}


def read_mcmc(path):
    """Read one BPP chain. Never silently pool partial or malformed rows."""
    with open(path) as f:
        header = f.readline().split()
        if not header:
            die("BPP A00: empty MCMC header in %s" % path)
        cols = [[] for _ in header]
        for line_no, line in enumerate(f, 2):
            p = line.split()
            if not p:
                continue
            if len(p) != len(header):
                die("BPP A00: incomplete MCMC row at %s:%d" % (path, line_no))
            try:
                vals = [float(v) for v in p]
            except ValueError:
                die("BPP A00: non-numeric MCMC row at %s:%d" % (path, line_no))
            for k, v in enumerate(vals):
                cols[k].append(v)
    return header, cols


def concat_of(s, names):
    """s is the concatenation of all the names, each once, in some order"""
    if len(s) != sum(len(x) for x in names):
        return False
    if s == "".join(names):
        return True
    names = sorted(names, key=len, reverse=True)

    def rec(pos, left):
        if pos == len(s):
            return not left
        for i, nm in enumerate(left):
            if s.startswith(nm, pos) and rec(pos + len(nm), left[:i] + left[i + 1:]):
                return True
        return False
    return rec(0, names)


def bpp_parameter_key(header, clades, back):
    """Resolve a trace column to the original species names on the fixed tree."""
    if not re.match(r"^(theta|tau)[:_]", header):
        return None
    # Current BPP separates the node number and all descendant tips.
    m = re.fullmatch(r"(theta|tau):[0-9]+:(.+)", header)
    if m:
        tips = m.group(2).split(",")
        hits = [c for c in clades if len(c) == len(tips) and set(c) == set(tips)]
    else:
        # Legacy BPP concatenates labels. bpp_safe_names guarantees that the
        # first tip starts with a letter or underscore, even for numeric IDs.
        m = re.fullmatch(r"(theta|tau)_[0-9]+([A-Za-z_].*)", header)
        if not m:
            die("BPP A00: malformed parameter column %s" % header)
        hits = [c for c in clades if concat_of(m.group(2), c)]
    if len(hits) != 1:
        die("BPP A00: %s clade in column %s" % ("ambiguous" if hits else "unknown", header))
    return m.group(1), frozenset(back[n] for n in hits[0])


def bpp_node_map(path, clades, back):
    """Resolve unlabeled trace columns from this chain's BPP ancestry matrix.

    With >10 tips, BPP omits labels. A 1 at (i,j) means that node j
    is ancestral to i, including itself. Do not assume an internal node order.
    """
    log_path = os.path.join(os.path.dirname(path), "bpp.log")
    n, total = len(back), len(clades)
    marker = "Map of populations and ancestors (1 in map indicates ancestor):"
    rows = None
    try:
        with open(log_path, errors="replace") as f:
            for line in f:
                # Earlier control-file attempts can share this log.
                if line.startswith("# ") and " --cfile bpp.ctl " in line:
                    rows = None
                elif line.strip() == marker:
                    rows = []
                elif rows is not None and len(rows) <= total:
                    rows.append(line.split())
    except OSError as e:
        die("BPP A00: cannot read the population map for numbered columns: %s" % e)
    if (not rows or len(rows) != total + 1 or
            rows[0] != ["Species"] + [str(i + 1) for i in range(total)]):
        die("BPP A00: missing or incomplete population map in %s" % log_path)
    rows = rows[1:]
    for i, row in enumerate(rows):
        if len(row) != total + 2 or row[0] != str(i + 1) or set(row[2:]) - {"0", "1"}:
            die("BPP A00: invalid population map row %d in %s" % (i + 1, log_path))
    if {row[1] for row in rows[:n]} != set(back):
        die("BPP A00: population map tips do not match the fixed tree in %s" % log_path)
    groups = [frozenset(row[1] for row in rows[:n] if row[j + 2] == "1") for j in range(total)]
    if (set(groups) != {frozenset(c) for c in clades} or
            any(groups[i] != {rows[i][1]} for i in range(n)) or
            any((row[j + 2] == "1") != (groups[i] <= groups[j])
                for i, row in enumerate(rows) for j in range(total))):
        die("BPP A00: inconsistent population map for the fixed tree in %s" % log_path)
    return {i + 1: frozenset(back[tip] for tip in group) for i, group in enumerate(groups)}


def bpp_a00_samples(path, clades, back, expected_n, expected_keys=None):
    """Check all node ages and consistent parameter sets before combining chains."""
    header, cols = read_mcmc(path)
    if not cols[0] or len(cols[0]) != expected_n:
        die("BPP A00: expected %d samples in %s, found %d" % (expected_n, path, len(cols[0])))
    samples = {}
    nodes = None
    for h, values in zip(header, cols):
        numbered = re.fullmatch(r"(theta|tau)[:_]([0-9]+)", h)
        if numbered:
            if nodes is None:
                nodes = bpp_node_map(path, clades, back)
            node = int(numbered.group(2))
            if node not in nodes:
                die("BPP A00: unknown node in %s of %s" % (h, path))
            key = numbered.group(1), nodes[node]
        else:
            key = bpp_parameter_key(h, clades, back)
        if key is None:
            continue
        if key in samples:
            die("BPP A00: duplicate parameter %s in %s" % (h, path))
        if not all(math.isfinite(v) and v >= 0 for v in values):
            die("BPP A00: invalid sample in column %s of %s" % (h, path))
        samples[key] = values
    # Some models integrate out theta. Tau is required at every internal node.
    ages = {frozenset(back[n] for n in tips) for tips in clades if len(tips) > 1}
    if not ages or {tips for kind, tips in samples if kind == "tau"} != ages:
        die("BPP A00: tau columns do not match the internal nodes of the fixed tree in %s" % path)
    if expected_keys is not None and set(samples) != expected_keys:
        die("BPP A00: parameter columns differ between chains in %s" % path)
    return samples


def hpd95(x):
    x = sorted(x)
    n = len(x)
    if n == 0:
        return float("nan"), float("nan")
    k = int(math.floor(0.95 * n))
    if k >= n - 1 or k < 1:
        return x[0], x[-1]
    best = min(range(n - k), key=lambda i: x[i + k] - x[i])
    return x[best], x[best + k]


def ess(x):
    """Effective sample size, batch means"""
    n = len(x)
    if not n or min(x) == max(x):
        return 0.0  # No variation, even if rounding the mean produces a tiny variance.
    if n < 20:
        return float(n)
    mean = sum(x) / n
    var = sum((v - mean) ** 2 for v in x) / (n - 1)
    if var <= 0:
        return 0.0  # A constant trace cannot establish mixing.
    b = int(math.sqrt(n))
    m = n // b
    bm = [sum(x[i * b:(i + 1) * b]) / b for i in range(m)]
    vb = sum((v - mean) ** 2 for v in bm) / max(1, m - 1)
    if vb <= 0:
        return float(n)
    return min(float(n), n * var / (b * vb))


def median(x):
    s = sorted(x)
    n = len(s)
    return (s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])) if n else float("nan")


def run_bpp(args, exe, loci, ldir, names, rdir, threads, concat):
    """BPP on the random loci: A01 (species tree, several independent chains)
    and A00 (divergence times tau and population sizes theta on the MAP
    tree of A01, or on a given tree)"""
    bdir = os.path.join(rdir, "bpp")
    os.makedirs(bdir, exist_ok=True)
    modes = bpp_modes(args)
    smap = read_species_map(args, names)
    species = []
    for g in names:
        if smap[g] not in species:
            species.append(smap[g])
    if len(species) < 2:
        die("BPP needs at least 2 species")
    bname = bpp_safe_names(species)
    back = dict((v, k) for k, v in bname.items())
    iname = bpp_safe_names(names)
    counts = [sum(1 for g in names if smap[g] == s) for s in species]
    n_use = len(loci) if args.bpp_loci <= 0 else min(args.bpp_loci, len(loci))
    alns = alignment_files(ldir, loci[:n_use])
    with open(os.path.join(bdir, "loci.txt"), "w") as f:
        for recs in alns:
            L = len(next(iter(recs.values())))
            f.write("%d %d\n\n" % (len(names), L))
            w = max(len(iname[g]) for g in names) * 2 + 4
            for g in names:
                f.write("%s  %s\n" % (("%s^%s" % (iname[g], iname[g])).ljust(w), recs[g]))
            f.write("\n")
    with open(os.path.join(bdir, "imap.txt"), "w") as f:
        for g in names:
            f.write("%s\t%s\n" % (iname[g], bname[smap[g]]))
    # automatic priors from the distances between the species: diffuse
    # inverse gamma (a = 3), mean of tau (root age) = half of the largest
    # distance, mean of theta = a third of the smallest distance
    D = pdistances(alns, names)
    Ds = {}
    for a in species:
        for b in species:
            if a != b:
                v = [D[(x, y)] for x in names for y in names if smap[x] == a and smap[y] == b]
                Ds[(a, b)] = sum(v) / len(v)
    dvals = [v for v in Ds.values() if v > 0] or [0.01]
    tau_mean = min(0.5, max(1e-4, max(dvals) / 2.0))
    theta_mean = min(0.1, max(1e-4, min(dvals) / 3.0))
    theta = args.bpp_thetaprior or "invgamma 3 %.3g" % (2 * theta_mean)
    tau = args.bpp_tauprior or "invgamma 3 %.3g" % (2 * tau_mean)
    # starting tree of A01 / fixed tree of A00 (species, rooted, binary)
    identity = all(smap[g] == g for g in names)
    given = load_tree_spec(args.bpp_tree, species, "--bpp-tree") if args.bpp_tree else None
    if given is not None:
        guide, guide_src = given, "--bpp-tree"
    elif concat and identity:
        guide, guide_src = binarize(reroot(parse_newick(concat["newick"]), args.outgroup)), \
            "IQ-TREE tree (%s)" % ("rooted on " + args.outgroup if args.outgroup else "midpoint root")
    else:
        guide, guide_src = upgma(species, Ds), "UPGMA of the p-distances"
    ver, vtext = bpp_version(exe)
    dialects = list(BPP_DIALECTS) if ver >= (4, 8, 0) or ver == (0, 0, 0) else list(reversed(BPP_DIALECTS))
    total = max(1, threads)
    runs = max(1, args.bpp_runs)
    par = min(runs, total)
    T = max(1, min(total // par, n_use))
    pin = par * T <= (os.cpu_count() or 1) and par > 1
    iters = args.bpp_burnin + args.bpp_nsample * args.bpp_sampfreq
    sp_b = [bname[s] for s in species]
    res = {"modes": modes, "version": vtext, "loci": n_use, "runs": runs, "threads_per_run": T,
           "species": species, "species_map": None if identity else smap, "guide_tree": guide_src,
           "thetaprior": theta, "tauprior": tau, "auto_priors": not (args.bpp_thetaprior and args.bpp_tauprior),
           "distances": {"min": round(min(dvals), 5), "max": round(max(dvals), 5)},
           "mcmc": {"burnin": args.bpp_burnin, "sampfreq": args.bpp_sampfreq, "nsample": args.bpp_nsample}}

    def launch(mode, tree_str, seed0):
        def one(k):
            rundir = os.path.join(bdir, "%s_run%d" % (mode, k + 1))
            start = 1 + (k % par) * T if pin else 0
            d = bpp_job(exe, rundir, lambda d: bpp_ctl(d, mode, seed0 + k, sp_b, counts, tree_str, n_use, theta, tau,
                                                        args, T, start), dialects)
            return rundir, d
        log("BPP %s: %d run(s) x %d iterations (burnin %d + %d x %d), %d loci, %d thread(s) per run, %s"
            % (mode, runs, iters, args.bpp_burnin, args.bpp_nsample, args.bpp_sampfreq, n_use, T, vtext))
        t0 = time.time()
        with concurrent.futures.ThreadPoolExecutor(max_workers=par) as ex:
            out = list(ex.map(one, range(runs)))
        log("BPP %s done in %.0f s (control file dialect of BPP %s)" % (mode, time.time() - t0, out[0][1]["name"]))
        res["dialect"] = out[0][1]["name"]
        res.setdefault("seconds", {})[mode] = round(time.time() - t0)
        return [r for r, _ in out]

    def to_species(root):
        for n in tree_nodes(root):
            if not n.children:
                n.name = back.get(n.name, n.name)
        return root

    final = None
    clade_pp = {}
    if "A01" in modes:
        rundirs = launch("A01", bpp_tree_string(guide, lambda x: bname[x]), args.seed * 100 + 1)
        per_run = []
        for rd in rundirs:
            s = parse_bpp_a01(os.path.join(rd, "out.txt"))
            probs = {}
            for c, p, t in s["trees"]:
                root = to_species(parse_newick(t))
                probs[canon_rooted(root)] = probs.get(canon_rooted(root), 0.0) + p
            per_run.append({"dir": os.path.relpath(rd, args.out), "probs": probs, "best_p": s["best_p"]})
        pooled = defaultdict(float)
        for r in per_run:
            for k, p in r["probs"].items():
                pooled[k] += p / len(per_run)
        ranked = sorted(pooled.items(), key=lambda kv: -kv[1])
        map_canon = ranked[0][0]
        final = parse_newick(map_canon + ";")
        for cl in rooted_clades(final):
            clade_pp[cl] = sum(p for k, p in pooled.items() if cl in rooted_clades(parse_newick(k + ";")))
        for n in tree_nodes(final):
            if n.children and n.parent is not None:
                n.support = "%.2f" % clade_pp[frozenset(tree_leaves(n))]
        # agreement of the runs
        diffs = []
        for cl in clade_pp:
            v = [sum(p for k, p in r["probs"].items() if cl in rooted_clades(parse_newick(k + ";"))) for r in per_run]
            diffs.append(max(v) - min(v))
        tops = [max(r["probs"].items(), key=lambda kv: kv[1])[0] for r in per_run]
        with open(os.path.join(bdir, "A01_trees.tsv"), "w") as f:
            f.write("rank\tposterior\t%s\ttree\n" % "\t".join("run%d" % (k + 1) for k in range(len(per_run))))
            for k, (t, p) in enumerate(ranked):
                f.write("%d\t%.5f\t%s\t%s;\n" % (k + 1, p, "\t".join("%.5f" % r["probs"].get(t, 0.0) for r in per_run),
                                                 t))
        res["A01"] = {"map_tree": map_canon + ";", "map_pp": round(ranked[0][1], 4),
                      "trees": [[t + ";", round(p, 4)] for t, p in ranked[:10]], "n_trees": len(ranked),
                      "runs": [{"dir": r["dir"], "map_tree": tops[k] + ";", "map_pp": round(r["probs"][tops[k]], 4)}
                               for k, r in enumerate(per_run)],
                      "runs_agree": runs > 1 and len(set(tops)) == 1, "max_clade_pp_diff": round(max(diffs) if diffs else 0.0, 4),
                      "clades": [[",".join(sorted(cl)), round(p, 4)] for cl, p in sorted(clade_pp.items(),
                                                                                           key=lambda kv: -kv[1])]}
        conv = res["A01"]["runs_agree"] and res["A01"]["max_clade_pp_diff"] <= 0.1
        res["A01"]["converged"] = conv
        log("BPP A01: MAP tree %s (posterior %.3f)%s" % (map_canon + ";", ranked[0][1],
                                                         "" if conv else "; single chain: convergence not assessed" if runs == 1 else
                                                         "; WARNING: the runs disagree (more iterations needed)"))
    if "A00" in modes:
        if final is not None:
            fixed, fixed_src = final, "MAP tree of A01"
        else:
            fixed, fixed_src = guide, guide_src
        fixed_b = bpp_tree_string(fixed, lambda x: bname[x])
        rundirs = launch("A00", fixed_b, args.seed * 100 + 51)
        broot = parse_newick(fixed_b)
        clades = [tree_leaves(n) for n in tree_nodes(broot)]
        samples = defaultdict(list)    # (kind, clade) -> pooled samples
        run_means = defaultdict(list)
        run_ess = defaultdict(list)
        expected_keys = None
        for rd in rundirs:
            chain = bpp_a00_samples(os.path.join(rd, "out.mcmc.txt"), clades, back,
                                    args.bpp_nsample, expected_keys)
            expected_keys = set(chain)
            for key, values in chain.items():
                samples[key].extend(values)
                run_means[key].append(sum(values) / len(values))
                run_ess[key].append(ess(values))
        rate, gtime = args.bpp_rate or 0.0, args.gen_time or 0.0
        params = []
        for (kind, cl), x in sorted(samples.items(), key=lambda kv: (kv[0][0] != "tau", -len(kv[0][1]), sorted(kv[0][1]))):
            lo, hi = hpd95(x)
            mean = sum(x) / len(x)
            rm = run_means[(kind, cl)]
            p = {"param": kind, "clade": ",".join(sorted(cl)), "n": len(cl), "mean": mean, "median": median(x),
                 "hpd": [lo, hi], "ess": min(run_ess[(kind, cl)]), "run_means": rm,
                 "run_diff": (max(rm) - min(rm)) / mean if mean > 0 and len(rm) > 1 else 0.0}
            if kind == "tau" and rate > 0:
                p["age_myr"] = [mean / rate / 1e6, lo / rate / 1e6, hi / rate / 1e6]
            if kind == "theta" and rate > 0 and gtime > 0:
                f = 4.0 * rate * gtime
                p["ne"] = [mean / f, lo / f, hi / f]
            params.append(p)
        with open(os.path.join(bdir, "A00_parameters.tsv"), "w") as f:
            f.write("parameter\tclade\tmean\tmedian\thpd95_low\thpd95_high\tess_min\t%s\trun_rel_diff%s%s\n"
                    % ("\t".join("mean_run%d" % (k + 1) for k in range(len(rundirs))),
                       "\tage_Myr\tage_Myr_low\tage_Myr_high" if rate > 0 else "",
                       "\tNe\tNe_low\tNe_high" if rate > 0 and gtime > 0 else ""))
            for p in params:
                f.write("%s\t%s\t%.6g\t%.6g\t%.6g\t%.6g\t%.0f\t%s\t%.4f" % (
                    p["param"], p["clade"], p["mean"], p["median"], p["hpd"][0], p["hpd"][1], p["ess"],
                    "\t".join("%.6g" % v for v in p["run_means"]) + "\t" * (len(rundirs) - len(p["run_means"])),
                    p["run_diff"]))
                if rate > 0:
                    f.write("\t%s" % ("\t".join("%.6g" % v for v in p["age_myr"]) if "age_myr" in p else "\t\t"))
                if rate > 0 and gtime > 0:
                    f.write("\t%s" % ("\t".join("%.6g" % v for v in p["ne"]) if "ne" in p else "\t\t"))
                f.write("\n")
        min_ess = min(p["ess"] for p in params)
        max_diff = max(p["run_diff"] for p in params)
        res["A00"] = {"tree": fixed_src, "params": params, "min_ess": round(min_ess), "max_run_diff": round(max_diff, 4),
                      "converged": runs > 1 and min_ess >= 200 and max_diff <= 0.1, "rate": rate, "gen_time": gtime,
                      "dirs": [os.path.relpath(r, args.out) for r in rundirs]}
        if final is None:
            final = parse_newick(bpp_tree_string(fixed, lambda x: x))
        # node ages (tau) on the final tree
        taus = dict((p["clade"], p) for p in params if p["param"] == "tau")
        thetas = dict((p["clade"], p) for p in params if p["param"] == "theta")
        for n in tree_nodes(final):
            cl = ",".join(sorted(tree_leaves(n)))
            n.age = taus[cl]["mean"] if (n.children and cl in taus) else 0.0
            n.hpd = taus[cl]["hpd"] if (n.children and cl in taus) else None
            n.theta = thetas.get(cl)
        for n in tree_nodes(final):
            if n.parent is not None:
                n.length = max(0.0, n.parent.age - n.age)
        log("BPP A00: root tau %.4g (95%% HPD %.4g-%.4g), min ESS %.0f%s"
            % (final.age, final.hpd[0], final.hpd[1], min_ess,
               "" if res["A00"]["converged"] else "; single chain: convergence not assessed" if runs == 1 else
               "; WARNING: low ESS or runs disagree (more iterations needed)"))
    res["newick"] = to_newick(final, lengths="A00" in modes)
    with open(os.path.join(bdir, "bpp_species_tree.tre"), "w") as f:
        f.write(res["newick"] + "\n")
    if "A00" in modes:
        with open(os.path.join(bdir, "bpp_species_tree.nex"), "w") as f:
            f.write("#NEXUS\n[BPP results summarised by mumsyn: tau = node age in substitutions per site, "
                    "theta = 4 N mu%s]\nbegin trees;\n  tree bpp = [&R] %s\nend;\n"
                    % ("; age in million years for a rate of %g substitutions/site/year" % args.bpp_rate
                       if args.bpp_rate else "", to_newick(final, lengths=True, annot=bpp_annot)))
    return res


def bpp_annot(n):
    a = []
    if n.children:
        if n.support:
            a.append("posterior=%s" % n.support)
        if getattr(n, "hpd", None):
            a.append("tau=%.6g,tau_95%%_HPD={%.6g,%.6g}" % (n.age, n.hpd[0], n.hpd[1]))
    th = getattr(n, "theta", None)
    if th:
        a.append("theta=%.6g,theta_95%%_HPD={%.6g,%.6g}" % (th["mean"], th["hpd"][0], th["hpd"][1]))
    return "[&%s]" % ",".join(a) if a else ""


def to_newick(root, lengths=True, tip_lengths=True, annot=None):
    def rec(n):
        if n.children:
            s = "(" + ",".join(rec(c) for c in n.children) + ")" + (n.support if annot is None else "")
        else:
            s = n.name
        if annot is not None:
            s += annot(n)
        if lengths and n.parent is not None and (tip_lengths or n.children):
            s += ":%.6g" % n.length
        return s
    return rec(root) + ";"


# ---------------------------------------------------------------------------
# BUSCO: core genes of the lineage in the synteny blocks
# ---------------------------------------------------------------------------
BUSCO_STATUS = {"complete": "S", "single": "S", "duplicated": "D", "fragmented": "F", "missing": "M"}
BUSCO_V5_HEADER = ["busco id", "status", "sequence", "gene start", "gene end", "strand", "score", "length",
                   "orthodb url", "description"]
# categories of a BUSCO single-copy in both genomes of a pair
BUSCO_CATS = [("C", "collinear", "同一共线性块内、位置一致"),
              ("R", "other location", "都在共线性块内，但不在同一块或位置不一致"),
              ("H", "one side only", "只有一个基因组中的拷贝在共线性块内"),
              ("O", "outside synteny", "两个拷贝都不在共线性块内")]


def busco_dataset(lineage):
    return os.path.basename(os.path.normpath(lineage)) if lineage else ""


def parse_busco_table(path, lens=None):
    """BUSCO full_table.tsv (v3 to v6): BUSCO id -> status (S complete
    single-copy, D duplicated, F fragmented, M missing) and loci"""
    hdr, version, dataset, n = None, "", "", 0
    ids = {}
    with open(path, errors="replace") as f:
        for line in f:
            if line.startswith("#"):
                l = line[1:].strip()
                low = l.lower()
                if low.startswith("busco version"):
                    version = l.split(":", 1)[1].strip()
                elif low.startswith("the lineage dataset"):
                    dataset = l.split(":", 1)[1].strip().split()[0]
                    m = re.search(r"number of BUSCOs:\s*(\d+)", l)
                    if m:
                        n = int(m.group(1))
                elif low.startswith("busco id"):
                    hdr = [h.strip().lower() for h in line[1:].rstrip("\n").split("\t")]
                continue
            fl = line.rstrip("\n").split("\t")
            if not fl or not fl[0].strip():
                continue
            r = dict(zip(hdr or BUSCO_V5_HEADER, fl))
            code = BUSCO_STATUS.get(r.get("status", "").strip().lower())
            if code is None:
                continue
            bid = fl[0].strip()
            e = ids.setdefault(bid, {"status": code, "loci": [], "desc": ""})
            if code == "D" or e["status"] == "D":
                e["status"] = "D"
            seq = r.get("sequence") or r.get("contig")
            s, en = r.get("gene start") or r.get("start"), r.get("gene end") or r.get("end")
            if code in "SDF" and seq and s and en:
                try:
                    s, en = int(float(s)), int(float(en))
                except ValueError:
                    continue
                if lens is not None and seq not in lens:
                    m = re.match(r"^(.*):(\d+)-(\d+)$", seq)  # contig:start-end (some BUSCO 5 versions)
                    if m and m.group(1) in lens:
                        seq, s, en = m.group(1), int(m.group(2)), int(m.group(3))
                if s > en:
                    s, en = en, s
                e["loci"].append((seq, s, en, (r.get("strand") or ".").strip() or "."))
            if r.get("description") and not e["desc"]:
                e["desc"] = r["description"].strip()
    counts = dict((c, sum(1 for e in ids.values() if e["status"] == c)) for c in "SDFM")
    return {"version": version, "dataset": dataset, "n": n or len(ids), "ids": ids, "counts": counts}


def busco_result_spec(spec, names):
    """--busco-results: DIR (one BUSCO output or full_table per genome) or
    GENOME=PATH,... -> genome -> full_table.tsv"""
    res = {}
    if not spec:
        return res

    def table_of(p):
        if os.path.isfile(p):
            return p
        if os.path.isdir(p):
            for pat in ("full_table.tsv", "run_*/full_table.tsv", "*/run_*/full_table.tsv", "full_table*.tsv"):
                hits = sorted(glob.glob(os.path.join(p, pat)))
                if hits:
                    return hits[0]
        return None
    if "=" in spec and not os.path.isdir(spec):
        for it in spec.split(","):
            if not it.strip():
                continue
            if "=" not in it:
                die("--busco-results: expected a directory or GENOME=PATH,...: '%s'" % it)
            g, p = [x.strip() for x in it.split("=", 1)]
            if g not in names:
                die("--busco-results: unknown genome '%s' (%s)" % (g, ", ".join(names)))
            t = table_of(p)
            if not t:
                die("--busco-results: no BUSCO full_table.tsv in %s" % p)
            res[g] = t
    else:
        if not os.path.isdir(spec):
            die("--busco-results: %s is not a directory" % spec)
        for g in names:
            for c in (os.path.join(spec, g), os.path.join(spec, g + ".tsv"), os.path.join(spec, "full_table_%s.tsv" % g),
                      os.path.join(spec, "BUSCO_" + g)):
                t = table_of(c) if os.path.exists(c) else None
                if t:
                    res[g] = t
                    break
    return res


def busco_plan(args, genomes):
    """Which genomes need a BUSCO run; checks the BUSCO program (fail fast)"""
    names = [g["name"] for g in genomes]
    pre = busco_result_spec(args.busco_results, names)
    need = [g for g in genomes if g["name"] not in pre]
    exe = None
    if need:
        if not args.busco_lineage:
            die("--busco-lineage is needed to run BUSCO on %s (or give --busco-results)"
                % ", ".join(g["name"] for g in need))
        exe = find_exe(args.busco, ["busco"], "BUSCO", hint="conda install -c conda-forge -c bioconda busco",
                       opt="--busco")
        lin = args.busco_lineage
        if (os.sep in lin or lin.startswith(".")) and not os.path.isdir(lin):
            die("--busco-lineage: %s is not a directory (give a dataset name, e.g. embryophyta_odb10, or the "
                "path of a downloaded dataset)" % lin)
    return pre, need, exe


def busco_version(exe):
    try:
        r = subprocess.run([exe, "--version"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           stdin=subprocess.DEVNULL, timeout=120)
        t = r.stdout.decode("utf-8", "replace").strip().splitlines()
        return t[-1].strip() if t else "version unknown"
    except Exception:
        return "version unknown"


def run_busco(args, genomes, out, threads):
    """BUSCO (genome mode) on every genome, or the given results; the
    tables are kept in OUT/busco/tables"""
    bdir = os.path.join(out, "busco")
    runs = os.path.join(bdir, "runs")
    tdir = os.path.join(bdir, "tables")
    os.makedirs(runs, exist_ok=True)
    os.makedirs(tdir, exist_ok=True)
    pre, need, exe = busco_plan(args, genomes)
    lineage = args.busco_lineage
    if lineage and os.path.isdir(lineage):
        lineage = os.path.abspath(lineage)
    rec = {"lineage": args.busco_lineage or "", "version": busco_version(exe) if exe else "", "genomes": {}}
    for name, p in pre.items():
        shutil.copyfile(p, os.path.join(tdir, name + ".tsv"))
        rec["genomes"][name] = {"source": os.path.abspath(p)}
        log("BUSCO: %s: results of %s" % (name, p))
    if need:
        total = max(1, threads)
        jobs = args.busco_jobs or min(len(need), max(1, total // 8))
        jobs = max(1, min(jobs, len(need)))
        cpu = max(1, total // jobs)
        opts = shlex.split(args.busco_opts or "")

        def one(g):
            name = g["name"]
            odir = os.path.join(runs, name)
            stamp_f = os.path.join(runs, name + ".stamp.json")
            src = g.get("aln_path") or g["path"]
            st = os.stat(src)
            stamp = {"genome": os.path.abspath(src), "size": st.st_size, "mtime": int(st.st_mtime),
                     "lineage": args.busco_lineage, "opts": opts}
            old = None
            if os.path.isfile(stamp_f):
                with open(stamp_f) as f:
                    old = json.load(f)
            table = busco_find_table(odir, lineage)
            if table and old == stamp and not args.busco_force:
                log("BUSCO: %s: reusing %s" % (name, table))
                shutil.copyfile(table, os.path.join(tdir, name + ".tsv"))
                return name, {"source": "busco", "reused": True, "table": os.path.relpath(table, out)}
            inp = src
            with open(src, "rb") as f:
                gz = f.read(2) == b"\x1f\x8b"
            if gz:  # plain FASTA for BUSCO
                os.makedirs(os.path.join(bdir, "input"), exist_ok=True)
                inp = os.path.join(bdir, "input", name + ".fa")
                with gzip.open(src, "rb") as fi, open(inp + ".tmp", "wb") as fo:
                    shutil.copyfileobj(fi, fo, 1 << 22)
                os.replace(inp + ".tmp", inp)
            cmd = [exe, "-i", os.path.abspath(inp), "-m", "genome", "-l", lineage, "-o", name, "--out_path", runs,
                   "-c", str(cpu), "-f"]
            if args.busco_offline:
                cmd.append("--offline")
            if args.busco_download_path:
                cmd += ["--download_path", os.path.abspath(args.busco_download_path)]
            cmd += opts
            log("BUSCO: " + " ".join(cmd))
            t0 = time.time()
            logf = os.path.join(runs, name + ".log")
            with open(logf, "w") as fo:
                r = subprocess.run(cmd, cwd=bdir, stdout=fo, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL)
            table = busco_find_table(odir, lineage)
            if r.returncode != 0 or not table:
                with open(logf, errors="replace") as f:
                    tail = [l.strip() for l in f.read().splitlines() if l.strip()][-3:]
                die("BUSCO failed on %s (see %s): %s" % (name, logf, " | ".join(tail)))
            with open(stamp_f, "w") as f:
                json.dump(stamp, f)
            shutil.copyfile(table, os.path.join(tdir, name + ".tsv"))
            log("BUSCO: %s done in %.0f s" % (name, time.time() - t0))
            return name, {"source": "busco", "cmd": " ".join(cmd), "seconds": round(time.time() - t0),
                          "table": os.path.relpath(table, out)}
        log("BUSCO: %d genome(s), %d in parallel x %d CPU, lineage %s" % (len(need), jobs, cpu, args.busco_lineage))
        with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as ex:
            for name, r in ex.map(one, need):
                rec["genomes"][name] = r
    # summaries; all the genomes must use the same dataset
    datasets = {}
    for g in genomes:
        t = parse_busco_table(os.path.join(tdir, g["name"] + ".tsv"))
        rec["genomes"][g["name"]].update({"dataset": t["dataset"], "busco_version": t["version"], "n": t["n"],
                                          "counts": t["counts"]})
        datasets.setdefault(t["dataset"] or "?", []).append(g["name"])
        c = t["counts"]
        log("BUSCO: %s: C:%.1f%%[S:%.1f%%,D:%.1f%%],F:%.1f%%,M:%.1f%%,n:%d (%s)"
            % (g["name"], 100.0 * (c["S"] + c["D"]) / max(1, t["n"]), 100.0 * c["S"] / max(1, t["n"]),
               100.0 * c["D"] / max(1, t["n"]), 100.0 * c["F"] / max(1, t["n"]), 100.0 * c["M"] / max(1, t["n"]),
               t["n"], t["dataset"] or "dataset unknown"))
    if len(datasets) > 1:
        log("warning: the BUSCO results use different datasets (%s): the comparisons between them are not valid"
            % "; ".join("%s: %s" % (k, ", ".join(v)) for k, v in datasets.items()))
    rec["dataset"] = sorted(datasets)[0] if len(datasets) == 1 else ", ".join(sorted(datasets))
    with open(os.path.join(bdir, "busco.json"), "w") as f:
        json.dump(rec, f, indent=1)
    return rec


def busco_find_table(odir, lineage):
    if not os.path.isdir(odir):
        return None
    ds = busco_dataset(lineage)
    hits = sorted(glob.glob(os.path.join(odir, "run_*", "full_table.tsv")))
    pref = [h for h in hits if ds and os.path.basename(os.path.dirname(h)).startswith("run_" + ds)]
    return (pref or hits or [None])[0]


def share_busco(out, mouts):
    """The BUSCO tables of the top directory, for each method directory"""
    src = os.path.join(out, "busco")
    for m in mouts:
        dst = os.path.join(m, "busco")
        os.makedirs(os.path.join(dst, "tables"), exist_ok=True)
        shutil.copyfile(os.path.join(src, "busco.json"), os.path.join(dst, "busco.json"))
        for f in os.listdir(os.path.join(src, "tables")):
            shutil.copyfile(os.path.join(src, "tables", f), os.path.join(dst, "tables", f))


class IntervalIndex(object):
    """Blocks overlapping a locus: (seq, start, end, id) intervals"""

    def __init__(self, items):
        by = defaultdict(list)
        for seq, s, e, k in items:
            by[seq].append((s, e, k))
        self.d = {}
        for seq, lst in by.items():
            lst.sort()
            pm, m = [], -1
            for s, e, k in lst:
                m = max(m, e)
                pm.append(m)
            self.d[seq] = ([x[0] for x in lst], lst, pm)

    def hits(self, seq, s, e, min_frac):
        if seq not in self.d:
            return []
        starts, lst, pm = self.d[seq]
        res = []
        j = bisect.bisect_right(starts, e) - 1
        need = min_frac * (e - s + 1)
        while j >= 0 and pm[j] >= s:
            bs, be, k = lst[j]
            ov = min(e, be) - max(s, bs) + 1
            if ov > 0 and ov >= need:
                res.append(k)
            j -= 1
        return res


def busco_expected(bl, pos):
    """Position on the second genome predicted for a position of the first
    genome inside a block (linear interpolation)"""
    fa = (pos - bl["rs"]) / float(max(1, bl["re"] - bl["rs"]))
    fa = min(1.0, max(0.0, fa))
    if bl["strand"] == "+":
        return bl["qs"] + fa * (bl["qe"] - bl["qs"])
    return bl["qe"] - fa * (bl["qe"] - bl["qs"])


def busco_synteny(out, state, results, order, args):
    """BUSCO genes x synteny blocks: for each pair, the BUSCOs single-copy in
    both genomes are collinear (same block, consistent position), elsewhere
    in blocks, in a block on one side only, or outside the blocks"""
    bdir = os.path.join(out, "busco")
    bj = os.path.join(bdir, "busco.json")
    if not os.path.isfile(bj):
        return None
    with open(bj) as f:
        rec = json.load(f)
    lens = dict((g["name"], g.get("lens")) for g in state["genomes"])
    tables = {}
    for nm in order:
        p = os.path.join(bdir, "tables", nm + ".tsv")
        if os.path.isfile(p):
            tables[nm] = parse_busco_table(p, lens.get(nm))
    names = [nm for nm in order if nm in tables]
    if len(names) < 2:
        return None
    min_frac = args.busco_min_overlap
    all_ids = sorted(set().union(*[set(t["ids"]) for t in tables.values()]))
    n_lineage = max(t["n"] for t in tables.values())
    pairs = []
    cat_of = {}          # (a, b) -> {id: category}
    in_block = dict((nm, defaultdict(set)) for nm in names)   # genome -> id -> partners with the BUSCO in a block
    collinear = dict((nm, defaultdict(set)) for nm in names)  # genome -> id -> collinear partners
    partners = dict((nm, set()) for nm in names)
    for key, r in results.items():
        a, b = r["stats"]["pair"]
        if a not in tables or b not in tables:
            continue
        blocks = r["blocks"]
        ia = IntervalIndex([(bl["r"], bl["rs"], bl["re"], k) for k, bl in enumerate(blocks)])
        ib = IntervalIndex([(bl["q"], bl["qs"], bl["qe"], k) for k, bl in enumerate(blocks)])
        Ta, Tb = tables[a]["ids"], tables[b]["ids"]
        partners[a].add(b)
        partners[b].add(a)
        cats = Counter()
        codes = {}
        comp = {a: [0, 0], b: [0, 0]}    # complete BUSCOs, of which in a block
        dup_col = 0
        for bid in all_ids:
            ea, eb = Ta.get(bid), Tb.get(bid)
            sa, sb = (ea or {}).get("status", "M"), (eb or {}).get("status", "M")
            ha = [(lc, set(ia.hits(lc[0], lc[1], lc[2], min_frac))) for lc in (ea["loci"] if ea else [])]
            hb = [(lc, set(ib.hits(lc[0], lc[1], lc[2], min_frac))) for lc in (eb["loci"] if eb else [])]
            for nm, st, hh in ((a, sa, ha), (b, sb, hb)):
                if st in "SD":
                    comp[nm][0] += 1
                    if any(h for _, h in hh):
                        comp[nm][1] += 1
            if any(h for _, h in ha):
                in_block[a][bid].add(b)
            if any(h for _, h in hb):
                in_block[b][bid].add(a)
            if sa not in "SD" or sb not in "SD":
                continue

            def consistent():
                for la, ka in ha:
                    for lb, kb in hb:
                        for k in ka & kb:
                            bl = blocks[k]
                            exp = busco_expected(bl, (la[1] + la[2]) / 2.0)
                            tol = max(20000.0, 0.05 * (bl["qe"] - bl["qs"]), (lb[2] - lb[1]))
                            if abs(exp - (lb[1] + lb[2]) / 2.0) <= tol:
                                return True
                return False
            col = consistent()
            if sa == "S" and sb == "S":
                if col:
                    c = "C"
                elif any(h for _, h in ha) and any(h for _, h in hb):
                    c = "R"
                elif any(h for _, h in ha) or any(h for _, h in hb):
                    c = "H"
                else:
                    c = "O"
                cats[c] += 1
                codes[bid] = c
                if c == "C":
                    collinear[a][bid].add(b)
                    collinear[b][bid].add(a)
            else:
                codes[bid] = "Dc" if col else "Dn"
                dup_col += col
        shared = sum(cats.values())
        cat_of[(a, b)] = codes
        pairs.append({"pair": [a, b], "shared_single": shared, "cats": dict((c, cats.get(c, 0)) for c, _, _ in BUSCO_CATS),
                      "collinear_pct": 100.0 * cats.get("C", 0) / shared if shared else 0.0,
                      "dup_collinear": dup_col,
                      "complete_a": comp[a][0], "complete_a_in_blocks": comp[a][1],
                      "complete_b": comp[b][0], "complete_b_in_blocks": comp[b][1]})
    if not pairs:
        return None
    # per genome
    gstats = []
    for nm in names:
        t = tables[nm]
        ids = t["ids"]
        comp_ids = [i for i, e in ids.items() if e["status"] in "SD"]
        part = partners[nm]
        g = {"genome": nm, "dataset": t["dataset"], "n": t["n"], "counts": t["counts"],
             "complete": len(comp_ids), "partners": len(part),
             "in_blocks_any": sum(1 for i in comp_ids if in_block[nm].get(i)),
             "in_blocks_all": sum(1 for i in comp_ids if part and in_block[nm].get(i, set()) >= part),
             "collinear_any": sum(1 for i in ids if collinear[nm].get(i)),
             "collinear_all": sum(1 for i in ids if part and collinear[nm].get(i, set()) >= part)}
        gstats.append(g)
    # core: single-copy in every genome, collinear in every pair
    single_all = [i for i in all_ids if all(tables[nm]["ids"].get(i, {}).get("status") == "S" for nm in names)]
    core = [i for i in single_all if all(cat_of[p].get(i) == "C" for p in cat_of)]
    # tables
    with open(os.path.join(bdir, "genomes.tsv"), "w") as f:
        f.write("genome\tdataset\tn\tcomplete_single\tcomplete_duplicated\tfragmented\tmissing\tcomplete_pct\t"
                "complete_in_blocks_any\tcomplete_in_blocks_any_pct_n\tcomplete_in_blocks_all\t"
                "collinear_any\tcollinear_all\tpartners\n")
        for g in gstats:
            c = g["counts"]
            f.write("%s\t%s\t%d\t%d\t%d\t%d\t%d\t%.2f\t%d\t%.2f\t%d\t%d\t%d\t%d\n"
                    % (g["genome"], g["dataset"], g["n"], c["S"], c["D"], c["F"], c["M"],
                       100.0 * g["complete"] / max(1, g["n"]), g["in_blocks_any"], 100.0 * g["in_blocks_any"] / max(1, g["n"]),
                       g["in_blocks_all"], g["collinear_any"], g["collinear_all"], g["partners"]))
    with open(os.path.join(bdir, "pairs.tsv"), "w") as f:
        f.write("genome_a\tgenome_b\tshared_single_copy\tcollinear\tcollinear_pct\tother_location\tone_side_only\t"
                "outside_synteny\tduplicated_collinear\tcomplete_a\tcomplete_a_in_blocks\tcomplete_b\t"
                "complete_b_in_blocks\n")
        for p in pairs:
            c = p["cats"]
            f.write("%s\t%s\t%d\t%d\t%.2f\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\n"
                    % (p["pair"][0], p["pair"][1], p["shared_single"], c["C"], p["collinear_pct"], c["R"], c["H"],
                       c["O"], p["dup_collinear"], p["complete_a"], p["complete_a_in_blocks"], p["complete_b"],
                       p["complete_b_in_blocks"]))
    plist = sorted(cat_of)
    with open(os.path.join(bdir, "busco_synteny.tsv"), "w") as f:
        f.write("busco_id\t%s\t%s\tdescription\n" % ("\t".join("%s_status\t%s_locus" % (nm, nm) for nm in names),
                                                    "\t".join("%s__%s" % p for p in plist)))
        for i in all_ids:
            cols = []
            desc = ""
            for nm in names:
                e = tables[nm]["ids"].get(i)
                cols.append(e["status"] if e else "M")
                cols.append(";".join("%s:%d-%d%s" % (l[0], l[1], l[2], l[3] if l[3] in "+-" else "")
                                     for l in (e["loci"] if e else [])))
                desc = desc or (e or {}).get("desc", "")
            f.write("%s\t%s\t%s\t%s\n" % (i, "\t".join(cols), "\t".join(cat_of[p].get(i, "-") for p in plist), desc))
    with open(os.path.join(bdir, "core_syntenic.tsv"), "w") as f:
        f.write("busco_id\t%s\tdescription\n" % "\t".join(names))
        for i in core:
            ls = [tables[nm]["ids"][i]["loci"][0] for nm in names]
            desc = next((tables[nm]["ids"][i]["desc"] for nm in names if tables[nm]["ids"][i]["desc"]), "")
            f.write("%s\t%s\t%s\n" % (i, "\t".join("%s:%d-%d" % (l[0], l[1], l[2]) for l in ls), desc))
    for nm in names:
        with open(os.path.join(bdir, nm + ".syntenic_busco.bed"), "w") as f:
            for i, e in sorted(tables[nm]["ids"].items()):
                if e["status"] in "SD" and in_block[nm].get(i):
                    for l in e["loci"]:
                        f.write("%s\t%d\t%d\t%s\t%d\t%s\n" % (l[0], l[1] - 1, l[2], i, len(collinear[nm].get(i, ())),
                                                             l[3] if l[3] in "+-" else "."))
    res = {"lineage": rec.get("lineage"), "dataset": rec.get("dataset"), "version": rec.get("version"),
           "n": n_lineage, "min_overlap": min_frac, "genomes": gstats, "pairs": pairs,
           "single_all": len(single_all), "core": len(core), "sources": rec.get("genomes", {})}
    with open(os.path.join(bdir, "synteny.json"), "w") as f:
        json.dump(res, f, indent=1)
    log("BUSCO: %d BUSCOs (%s); %d single-copy in all %d genomes, %d of them collinear in every pair; "
        % (n_lineage, res["dataset"], len(single_all), len(names), len(core)) +
        "; ".join("%s-%s %d/%d collinear" % (p["pair"][0], p["pair"][1], p["cats"]["C"], p["shared_single"])
                  for p in pairs[:6]) + (" ..." if len(pairs) > 6 else ""))
    return res


def plot_busco_pairs(path, bs):
    """Stacked bars: BUSCOs single-copy in both genomes of each pair, by
    synteny category"""
    pairs = bs["pairs"]
    cols = [SERIES[0], SERIES[1], SERIES[2], OTHER]
    lab = max(text_w("%s - %s" % tuple(p["pair"]), 12) for p in pairs) + 24
    left, top, row, bw = int(lab + 20), 92, 30, 520
    W = left + bw + 150
    H = top + row * len(pairs) + 50
    svg = SVG(W, H, "BUSCO genes and synteny")
    svg.text(20, 26, "Core genes (BUSCO %s) in the synteny blocks" % (bs["dataset"] or ""), size=16, color=INK,
             weight="600")
    svg.text(20, 46, "BUSCOs single-copy in both genomes of each pair (100% = n at right)", size=11, color=MUTED)
    legend(svg, 20, 68, [(c, nm) for c, (_, nm, _) in zip(cols, BUSCO_CATS)], size=11)
    for k, p in enumerate(pairs):
        y = top + k * row
        svg.text(left - 10, y + 15, "%s - %s" % tuple(p["pair"]), size=12, anchor="end", color=INK2)
        n = p["shared_single"]
        x = float(left)
        svg.add('<clipPath id="bar%d"><rect x="%d" y="%d" width="%d" height="20" rx="4"/></clipPath><g clip-path="url(#bar%d)">'
                % (k, left, y, bw, k))
        for (code, nm, _), col in zip(BUSCO_CATS, cols):
            v = p["cats"][code]
            if not n or not v:
                continue
            w = bw * v / float(n)
            svg.add('<rect x="%.1f" y="%d" width="%.1f" height="20" fill="%s" stroke="%s" stroke-width="2">'
                    '<title>%s - %s: %s %d of %d (%.1f%%)</title></rect>'
                    % (x, y, max(0.5, w), col, SURFACE, esc(p["pair"][0]), esc(p["pair"][1]), nm, v, n, 100.0 * v / n))
            if w >= 34:
                svg.text(x + w / 2.0, y + 14.5, "%.0f%%" % (100.0 * v / n), size=11, anchor="middle",
                         color="#ffffff" if code in ("C",) else INK)
            x += w
        svg.add("</g>")
        svg.text(left + bw + 10, y + 15, "n = %d" % n, size=11, color=MUTED)
    svg.save(path)


# ---------------------------------------------------------------------------
# Differences between the alignment methods (mumsyn diff)
# ---------------------------------------------------------------------------
try:
    import numpy as _np
    if os.environ.get("MUMSYN_NO_NUMPY"):
        _np = None
except Exception:
    _np = None


class PosIndex(object):
    """Alignments with their indels (DeltaAln), indexed on one of the two
    genomes, to map single positions to the other genome"""

    def __init__(self, alns, on_ref):
        by = defaultdict(list)
        for a in alns:
            lo, hi = (a.s1, a.e1) if on_ref else (min(a.s2, a.e2), max(a.s2, a.e2))
            by[a.r if on_ref else a.q].append((lo, hi, a))
        self.on_ref = on_ref
        self.by = {}
        for s, L in by.items():
            L.sort(key=lambda t: t[0])
            pm, m = [], 0
            for t in L:
                m = max(m, t[1])
                pm.append(m)
            self.by[s] = ([t[0] for t in L], L, pm)

    def map(self, seq, p, matched=False):
        """[(sequence, position, strand, identity)] on the other genome, one
        per alignment covering p (matched: only those aligning p to a base, on the reference)"""
        e = self.by.get(seq)
        if not e:
            return []
        starts, L, pm = e
        i = bisect.bisect_right(starts, p) - 1
        res = []
        while i >= 0 and pm[i] >= p:
            lo, hi, a = L[i]
            if hi >= p:
                if self.on_ref:
                    if not matched or a.ref_matched(p):
                        res.append((a.q, a.ref_to_qry(p), "-" if a.reverse() else "+", a.idy))
                else:
                    res.append((a.r, a.qry_to_ref(p), "-" if a.reverse() else "+", a.idy))
            i -= 1
        return res


def maps_agree(x, y, tol):
    for s1, p1, d1, _ in x:
        for s2, p2, d2, _ in y:
            if s1 == s2 and d1 == d2 and abs(p1 - p2) <= tol:
                return True
    return False


# --- statistics (standard library only) ---
def wilson(k, n, z=1.959964):
    if n <= 0:
        return (float("nan"), float("nan"))
    p = float(k) / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4.0 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def mcnemar_exact(b, c):
    """Two-sided exact McNemar test (binomial on the discordant pairs)"""
    n = b + c
    if n == 0:
        return 1.0
    k = min(b, c)
    lp = [math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1) - n * math.log(2) for i in range(k + 1)]
    m = max(lp)
    return min(1.0, 2 * math.exp(m) * sum(math.exp(v - m) for v in lp))


def gammaincc(a, x):
    """Regularized upper incomplete gamma function Q(a, x)"""
    if x <= 0:
        return 1.0
    if x < a + 1:
        s = term = 1.0 / a
        ap = a
        for _ in range(1000):
            ap += 1
            term *= x / ap
            s += term
            if abs(term) < abs(s) * 1e-15:
                break
        return max(0.0, 1.0 - s * math.exp(-x + a * math.log(x) - math.lgamma(a)))
    b = x + 1 - a
    c = 1e300
    d = 1.0 / b
    h = d
    for i in range(1, 1000):
        an = -i * (i - a)
        b += 2
        d = an * d + b
        d = 1e-300 if abs(d) < 1e-300 else d
        c = b + an / c
        c = 1e-300 if abs(c) < 1e-300 else c
        d = 1.0 / d
        de = d * c
        h *= de
        if abs(de - 1) < 1e-15:
            break
    return min(1.0, math.exp(-x + a * math.log(x) - math.lgamma(a)) * h)


def chi2_sf(x, df):
    return gammaincc(df / 2.0, x / 2.0)


def cochran_q(rows):
    """Cochran's Q test: rows of 0/1 outcomes of k methods on the same units"""
    k = len(rows[0]) if rows else 0
    if k < 3:
        return float("nan"), float("nan")
    C = [sum(r[j] for r in rows) for j in range(k)]
    R = [sum(r) for r in rows]
    N = sum(R)
    den = k * N - sum(x * x for x in R)
    if den == 0:
        return 0.0, 1.0
    Q = (k - 1) * (k * sum(c * c for c in C) - N * N) / float(den)
    return Q, chi2_sf(Q, k - 1)


def cohen_kappa(x, y):
    n = len(x)
    if n == 0:
        return float("nan")
    po = sum(1 for a, b in zip(x, y) if a == b) / float(n)
    cats = set(x) | set(y)
    pe = sum((x.count(c) / float(n)) * (y.count(c) / float(n)) for c in cats)
    return 1.0 if pe >= 1 else (po - pe) / (1 - pe)


def bh_adjust(ps):
    """Benjamini-Hochberg q-values"""
    idx = sorted(range(len(ps)), key=lambda i: ps[i])
    q = [1.0] * len(ps)
    prev = 1.0
    for rank in range(len(idx), 0, -1):
        i = idx[rank - 1]
        prev = min(prev, ps[i] * len(ps) / float(rank))
        q[i] = prev
    return q


def block_bootstrap(X, B, seed):
    """Sums of the window vectors X (K windows x F fields) for B bootstrap
    resamples of the windows (the windows are the resampled blocks, which
    keeps the correlation between nearby positions)"""
    K = len(X)
    if _np is not None:
        A = _np.asarray(X, dtype=float)
        g = _np.random.default_rng(seed)
        W = g.multinomial(K, [1.0 / K] * K, size=B).astype(float)
        return [list(r) for r in W.dot(A)]
    rng = random.Random(seed)
    F = len(X[0])
    res = []
    for _ in range(B):
        cnt = Counter(rng.choices(range(K), k=K))
        s = [0.0] * F
        for k, c in cnt.items():
            xk = X[k]
            for f in range(F):
                s[f] += c * xk[f]
        res.append(s)
    return res


def percentile(v, q):
    v = sorted(v)
    if not v:
        return float("nan")
    x = q * (len(v) - 1)
    i = int(math.floor(x))
    j = min(i + 1, len(v) - 1)
    return v[i] + (v[j] - v[i]) * (x - i)


# --- intervals of the synteny blocks ---
def read_blocks_tsv(path):
    res = []
    if not os.path.isfile(path):
        return res
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            res.append({"r": p[0], "rs": int(p[1]), "re": int(p[2]), "q": p[3], "qs": int(p[4]), "qe": int(p[5]),
                        "strand": p[6]})
    return res


def merge_intervals(items):
    """{seq: [(start, end)]} merged"""
    by = defaultdict(list)
    for s, a, b in items:
        by[s].append((a, b))
    res = {}
    for s, L in by.items():
        L.sort()
        m = []
        for a, b in L:
            if m and a <= m[-1][1] + 1:
                m[-1] = (m[-1][0], max(m[-1][1], b))
            else:
                m.append((a, b))
        res[s] = m
    return res


def interval_len(u):
    return sum(b - a + 1 for L in u.values() for a, b in L)


def interval_intersect_len(u, v):
    tot = 0
    for s, L in u.items():
        M = v.get(s)
        if not M:
            continue
        i = j = 0
        while i < len(L) and j < len(M):
            a, b = max(L[i][0], M[j][0]), min(L[i][1], M[j][1])
            if a <= b:
                tot += b - a + 1
            if L[i][1] < M[j][1]:
                i += 1
            else:
                j += 1
    return tot


def breakpoints(blocks, side, lens, tol):
    """Block ends on one genome, without those at the sequence ends"""
    res = defaultdict(list)
    for bl in blocks:
        s, a, b = (bl["r"], bl["rs"], bl["re"]) if side == "a" else (bl["q"], bl["qs"], bl["qe"])
        ln = (lens or {}).get(s, 0)
        if a > tol:
            res[s].append(a)
        if not ln or b < ln - tol:
            res[s].append(b)
    for s in res:
        res[s].sort()
    return res


def bp_recall(x, y, tol):
    """fraction of the breakpoints of x with a breakpoint of y within tol"""
    n = ok = 0
    for s, L in x.items():
        M = y.get(s, [])
        for p in L:
            n += 1
            i = bisect.bisect_left(M, p - tol)
            if i < len(M) and M[i] <= p + tol:
                ok += 1
    return ok, n


# --- main ---
# divergence loci: the windows where the methods disagree most, compared exactly
LOCUS_CLASSES = (("consistent", "一致"), ("partial", "仅部分方法报告"), ("endpoint", "端点不同"),
                 ("strand", "方向冲突"), ("copy", "目标拷贝冲突"), ("approx", "不可比（近似坐标）"))
POS_CLASSES = ("cons", "part", "shift", "strand", "copy")     # sampled positions: same place, some methods only,
#                                                               shifted (same sequence and strand), other strand, elsewhere


def pos_class(x, y, near):
    """how two mappings of a position that do not agree differ: shift (same sequence and strand, within near),
    strand (same sequence, within near, other strand), copy (elsewhere)"""
    best = "copy"
    for s1, p1, d1, _ in x:
        for s2, p2, d2, _ in y:
            if s1 == s2 and abs(p1 - p2) <= near:
                if d1 == d2:
                    return "shift"
                best = "strand"
    return best


def locus_summary(pidx, seq, s, e):
    """the alignments of a method on the window seq:s-e of the source genome (PosIndex of that side): the target
    (sequence and strand) with the most window bases, the window bases it covers (first, last, count), its
    interval on the target; the window bases covered by any alignment; the number of alignments and of targets"""
    ent = pidx.by.get(seq)
    groups = {}
    n = 0
    if ent:
        starts, L, pm = ent
        i = bisect.bisect_right(starts, e) - 1
        while i >= 0 and pm[i] >= s:
            lo, hi, a = L[i]
            i -= 1
            if hi < s:
                continue
            c0, c1 = max(s, lo), min(e, hi)
            if pidx.on_ref:
                t0, t1, tseq = a.ref_to_qry(c0), a.ref_to_qry(c1), a.q
            else:
                t0, t1, tseq = a.qry_to_ref(c0), a.qry_to_ref(c1), a.r
            g = groups.setdefault((tseq, "-" if a.reverse() else "+"), [[], None, None])
            g[0].append((seq, c0, c1))
            g[1] = min(t0, t1) if g[1] is None else min(g[1], t0, t1)
            g[2] = max(t0, t1) if g[2] is None else max(g[2], t0, t1)
            n += 1
    res = {"alignments": n, "targets": len(groups), "covered": interval_len(merge_intervals(
        [iv for g in groups.values() for iv in g[0]])), "target": None,
           "spans": sorted((k[0], g[1], g[2]) for k, g in groups.items())}
    if groups:
        cov = dict((k, interval_len(merge_intervals(g[0]))) for k, g in groups.items())
        k = max(cov, key=lambda x: (cov[x], x))
        g = groups[k]
        res.update(target=k[0], strand=k[1], tstart=g[1], tend=g[2], main=cov[k],
                   first=min(iv[1] for iv in g[0]), last=max(iv[2] for iv in g[0]))
    return res


def locus_class(sums, tol, near, approx):
    """the class of a window from the summaries of the methods: partial (some methods have no alignment there),
    copy (their main targets on other sequences, or apart by more than near), strand, endpoint (the same target but
    the ends in the window or on the target differ by more than tol; approx: not comparable when one method has only
    coordinates), partial (the same ends, but bases inside covered by some methods only), consistent"""
    have = [x for x in sums if x["target"] is not None]
    if not have:
        return None
    if len(have) < len(sums):
        return "partial"
    t = have[0]
    for x in have[1:]:
        if x["target"] != t["target"] or x["tstart"] > t["tend"] + near or t["tstart"] > x["tend"] + near:
            return "copy"
    if any(x["strand"] != t["strand"] for x in have[1:]):
        return "strand"
    for x in have[1:]:
        if max(abs(x["first"] - t["first"]), abs(x["last"] - t["last"]), abs(x["tstart"] - t["tstart"]),
               abs(x["tend"] - t["tend"])) > tol:
            return "approx" if any(approx) else "endpoint"
    if max(x["main"] for x in have) - min(x["main"] for x in have) > tol:
        return "partial"                  # the same ends, but some methods leave out bases inside (gaps)
    return "consistent"


def locus_svg(path, X, Y, segs, title):
    """small dot plot of a divergence locus: the same window and scale for every method"""
    W, H, L, T, PW, PH = 260, 272, 44, 30, 204, 204
    sx, sy = PW / float(X.total or 1), PH / float(Y.total or 1)
    o = ['<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" '
         'font-family="Helvetica, Arial, sans-serif">' % (W, H, W, H),
         '<rect width="%d" height="%d" fill="%s"/>' % (W, H, SURFACE),
         '<text x="%d" y="18" font-size="12" font-weight="600" fill="%s">%s</text>' % (L, INK, esc(title)),
         '<rect x="%d" y="%d" width="%d" height="%d" fill="none" stroke="%s"/>' % (L, T, PW, PH, AXIS)]
    for it in Y.items[1:]:
        yy = T + PH - Y.coord(it[0], it[1] - 1) * sy
        o.append('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="%s"/>' % (L, yy, L + PW, yy, GRID))
    for x0, y0, x1, y1, a in segs:
        fwd = (x1 - x0) * (y1 - y0) >= 0
        o.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="2" stroke-linecap="round"/>'
                 % (L + x0 * sx, T + PH - y0 * sy, L + x1 * sx, T + PH - y1 * sy, FORWARD if fwd else REVERSE))
    sq, s0, e0, _ = X.items[0]
    o.append('<text x="%d" y="%d" font-size="10" fill="%s">%s:%s</text>' % (L, T + PH + 14, INK2, esc(sq), fmt_bp(s0)))
    o.append('<text x="%d" y="%d" font-size="10" fill="%s" text-anchor="end">%s</text>' % (L + PW, T + PH + 14, INK2, fmt_bp(e0)))
    ylab = "; ".join("%s:%s-%s" % (it[0], fmt_bp(it[1]), fmt_bp(it[2])) for it in Y.items)
    o.append('<text x="12" y="%d" font-size="10" fill="%s" transform="rotate(-90 12 %d)" text-anchor="middle">%s</text>'
             % (T + PH // 2, INK2, T + PH // 2, esc(ylab if len(ylab) < 48 else ylab[:46] + "…")))
    o.append('<text x="%d" y="%d" font-size="10" fill="%s">%d alignment%s</text>'
             % (L, T + PH + 30, MUTED, len(segs), "" if len(segs) == 1 else "s"))
    o.append("</svg>")
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(o) + "\n")


def diff_locus_plots(out, ddir, res, methods, lens, suffix, per_direction=10):
    """small dot plots of the divergence loci (the first ones of each direction): for every method the same
    window of the source genome and the same ranges of the other genome (around the targets of all the
    methods): diff/loci/L<k>_<method>.svg"""
    ldir = os.path.join(ddir, "loci")
    os.makedirs(ldir, exist_ok=True)
    for f in os.listdir(ldir):
        if f.endswith(".svg"):
            os.remove(os.path.join(ldir, f))
    cache, shown = {}, Counter()
    for k, r in enumerate(res["loci"]):
        r["id"] = "L%d" % (k + 1)
        key = (tuple(r["pair"]), r["direction"])
        targets = [t for x in r["methods"] for t in x.get("spans") or []]
        if not targets or shown[key] >= per_direction:
            continue
        shown[key] += 1
        pad = max(1000, (r["end"] - r["start"] + 1) // 10)
        span = {}
        for t, a0, b0 in targets:
            lo, hi = span.get(t, (a0, b0))
            span[t] = (min(lo, a0), max(hi, b0))
        rng = sorted(span.items(), key=lambda kv: -(kv[1][1] - kv[1][0]))[:3]
        X = DotAxis(r["genome"], [(r["seq"], r["start"], r["end"], False)], lens[r["genome"]])
        Y = DotAxis(r["other"], [(t, max(1, a0 - pad), min(lens[r["other"]][t], b0 + pad), False)
                                 for t, (a0, b0) in sorted(rng)], lens[r["other"]])
        r["plots"] = {}
        for m in methods:
            p = os.path.join(out, m, "pairs", "%s__%s%s" % (r["pair"][0], r["pair"][1], suffix))
            if p not in cache:
                cache[p] = parse_delta(p)
            fn = "%s_%s.svg" % (r["id"], re.sub(r"[^\w.-]+", "_", m))
            locus_svg(os.path.join(ldir, fn), X, Y, dot_segments(cache[p], X, Y, DOT_NOFILTER, r["side"] == 1), m)
            r["plots"][m] = "loci/" + fn


def diff_methods(out, args, methods=None):
    """Differences between the results of the alignment methods of a
    multi-method run, for each pair of genomes: sampled positions (aligned
    or not, mapped to the same place or not, identity), synteny blocks
    (covered bases, breakpoints, inversions), BUSCO genes, with block
    bootstrap confidence intervals and tests"""
    top = load_state(out)
    if "methods" not in top:
        return None
    methods = [m for m in (methods or top["methods"])
               if os.path.isfile(os.path.join(out, m, "mumsyn.json"))]
    if len(methods) < 2:
        log("diff: at least 2 alignment methods are needed")
        return None
    t0 = time.time()
    ddir = os.path.join(out, "diff")
    os.makedirs(ddir, exist_ok=True)
    genomes = dict((g["name"], g) for g in top["genomes"])
    lens = dict((n, dict(g.get("lens") or dict(index_fasta(g["path"])))) for n, g in genomes.items())
    M = len(methods)
    mp = [(i, j) for i in range(M) for j in range(i + 1, M)]
    N = args.diff_samples
    tol = args.diff_tolerance
    B = args.diff_bootstrap or (1000 if _np is not None else 200)
    rng = random.Random(args.diff_seed)
    suffix = ".delta" if args.diff_delta == "raw" else ".filter.delta"
    # fields of the window vectors
    fi = {}

    def fld(name):
        fi[name] = len(fi)
    fld("n")
    fld("dis")
    for i in range(M):
        for x in ("cov", "uniq", "consn", "consok"):
            fld("%s%d" % (x, i))
    for p in mp:
        for x in ("both", "either", "agree", "exact", "idd"):
            fld("%s%d_%d" % ((x,) + p))
    for x in POS_CLASSES:
        fld("c_" + x)
    F = len(fi)
    rows_pair, rows_method, rows_subset, rows_hot, examples, rows_loci = [], [], [], [], [], []
    n_loci = getattr(args, "diff_loci", 20)
    pooled = [0.0] * F
    pooled_subsets = Counter()
    ptests = []
    seen = [0]
    for a, b in top["pairs"]:
        idx, apx = {}, {}
        miss = []
        for m in methods:
            p = os.path.join(out, m, "pairs", "%s__%s%s" % (a, b, suffix))
            if not os.path.isfile(p):
                miss.append(m)
                continue
            al = parse_delta_full(p)
            idx[m] = (PosIndex(al, True), PosIndex(al, False))
            apx[m] = delta_is_approx(p)
        if miss:
            log("diff: %s-%s: no alignments for %s, pair skipped" % (a, b, ", ".join(miss)))
            continue
        for direction, (g1, g2, k) in (("%s>%s" % (a, b), (a, b, 0)), ("%s>%s" % (b, a), (b, a, 1))):
            seqs = sorted(lens[g1].items())
            total = sum(l for _, l in seqs)
            if total <= 0:
                continue
            # windows of the block bootstrap: about 300, at least 50 kb, but at
            # least 20 windows on small genomes
            W = args.diff_window or max(1000, min(max(50000, total // 300), total // 20))
            offs, cum = [], 0
            for s, l in seqs:
                offs.append(cum)
                cum += l
            pos = sorted(rng.randrange(total) for _ in range(N))
            win = {}
            subsets = Counter()
            si = 0
            for gp in pos:
                while si + 1 < len(offs) and offs[si + 1] <= gp:
                    si += 1
                s, p1 = seqs[si][0], gp - offs[si] + 1
                maps = [idx[m][k].map(s, p1) for m in methods]
                cov = [1 if x else 0 for x in maps]
                wk = gp // W
                v = win.get(wk)
                if v is None:
                    v = win[wk] = [0.0] * F + [s, p1, s, p1]
                v[F + 2], v[F + 3] = s, p1
                v[fi["n"]] += 1
                nc = sum(cov)
                mask = sum(1 << i for i in range(M) if cov[i])
                subsets[mask] += 1
                dis = 0 < nc < M
                if nc:
                    pc = "part" if nc < M else "cons"
                    if nc == M:
                        for (i, j) in mp:
                            if not maps_agree(maps[i], maps[j], tol):
                                c2 = pos_class(maps[i], maps[j], W)
                                if POS_CLASSES.index(c2) > POS_CLASSES.index(pc):
                                    pc = c2
                    v[fi["c_" + pc]] += 1
                for i in range(M):
                    if cov[i]:
                        v[fi["cov%d" % i]] += 1
                        if nc == 1:
                            v[fi["uniq%d" % i]] += 1
                        if nc > 1:
                            sup = sum(1 for j in range(M) if j != i and cov[j] and maps_agree(maps[i], maps[j], tol))
                            v[fi["consn%d" % i]] += 1
                            if 2 * sup >= nc - 1:
                                v[fi["consok%d" % i]] += 1
                for (i, j) in mp:
                    if cov[i] or cov[j]:
                        v[fi["either%d_%d" % (i, j)]] += 1
                    if cov[i] and cov[j]:
                        v[fi["both%d_%d" % (i, j)]] += 1
                        if maps_agree(maps[i], maps[j], tol):
                            v[fi["agree%d_%d" % (i, j)]] += 1
                        else:
                            dis = True
                        if maps_agree(maps[i], maps[j], 0):
                            v[fi["exact%d_%d" % (i, j)]] += 1
                        v[fi["idd%d_%d" % (i, j)]] += max(x[3] for x in maps[i]) - max(x[3] for x in maps[j])
                if dis:
                    v[fi["dis"]] += 1
                    seen[0] += 1
                    # reservoir sample of the positions where the methods disagree
                    if len(examples) < 300 or rng.randrange(seen[0]) < 300:
                        row = [direction, s, p1] + [";".join("%s:%d%s" % (x[0], x[1], x[2]) for x in mm) or "-"
                                                    for mm in maps]
                        if len(examples) < 300:
                            examples.append(row)
                        else:
                            examples[rng.randrange(300)] = row
            keys = sorted(win)
            X = [win[k2][:F] for k2 in keys]
            S = [sum(x[f] for x in X) for f in range(F)]
            for f in range(F):
                pooled[f] += S[f]
            for mk, c in subsets.items():
                pooled_subsets[mk] += c
            boots = block_bootstrap(X, B, rng.randrange(1 << 30)) if len(X) >= 2 else []

            def stat(fn):
                est = fn(S)
                bs = [fn(sb) for sb in boots]
                bs = [x for x in bs if x == x]
                lo, hi = (percentile(bs, 0.025), percentile(bs, 0.975)) if bs else (float("nan"), float("nan"))
                return est, lo, hi, bs

            def ratio(num, den):
                return lambda s: s[fi[num]] / s[fi[den]] if s[fi[den]] > 0 else float("nan")
            n = S[fi["n"]]
            for i, m in enumerate(methods):
                c = stat(ratio("cov%d" % i, "n"))
                u = stat(ratio("uniq%d" % i, "n"))
                cs = stat(ratio("consok%d" % i, "consn%d" % i))
                rows_method.append({"pair": [a, b], "direction": direction, "method": m, "n": int(n),
                                    "coverage": c[:3], "unique": u[:3], "consensus": cs[:3],
                                    "covered_bp": c[0] * total})
            for (i, j) in mp:
                tag = "%d_%d" % (i, j)
                dcov = stat(lambda s, i=i, j=j: (s[fi["cov%d" % i]] - s[fi["cov%d" % j]]) / s[fi["n"]])
                bs = dcov[3]
                pval = (2 * min(sum(1 for x in bs if x <= 0), sum(1 for x in bs if x >= 0)) / float(len(bs))
                        if bs else float("nan"))
                pval = min(1.0, max(pval, 1.0 / max(1, len(bs)))) if bs else pval
                jac = stat(ratio("both" + tag, "either" + tag))
                con = stat(ratio("agree" + tag, "both" + tag))
                exa = stat(ratio("exact" + tag, "both" + tag))
                idd = stat(ratio("idd" + tag, "both" + tag))
                r = {"pair": [a, b], "direction": direction, "m1": methods[i], "m2": methods[j], "n": int(n),
                     "cov1": S[fi["cov%d" % i]] / n, "cov2": S[fi["cov%d" % j]] / n, "cov_diff": dcov[:3],
                     "p_cov": pval, "jaccard": jac[:3], "both": int(S[fi["both" + tag]]),
                     "concordance": con[:3], "exact": exa[:3], "identity_diff": idd[:3]}
                rows_pair.append(r)
                ptests.append(r)
            for mk, c in sorted(subsets.items(), key=lambda kv: -kv[1]):
                rows_subset.append({"pair": [a, b], "direction": direction,
                                    "methods": [methods[i] for i in range(M) if mk >> i & 1], "n": c, "frac": c / n})
            # windows where the methods disagree most
            hot = sorted((win[k2] for k2 in keys if win[k2][fi["n"]] >= 20),
                         key=lambda v: -v[fi["dis"]] / v[fi["n"]])[:10]
            for v in hot:
                rows_hot.append({"pair": [a, b], "direction": direction, "from": "%s:%d" % (v[F], v[F + 1]),
                                 "to": "%s:%d" % (v[F + 2], v[F + 3]), "n": int(v[fi["n"]]),
                                 "disagree": v[fi["dis"]] / v[fi["n"]]})
            # divergence loci: the windows where most sampled positions disagree, compared exactly
            loci = sorted((k2 for k2 in keys if win[k2][fi["dis"]] > 0 and win[k2][fi["n"]] >= 5),
                          key=lambda k2: (-win[k2][fi["dis"]] / win[k2][fi["n"]], k2))[:n_loci]
            sidx = dict((nm, j2) for j2, (nm, _) in enumerate(seqs))
            for k2 in loci:
                v = win[k2]
                sq = v[F]
                off, ln = offs[sidx[sq]], lens[g1][sq]
                s0, e0 = max(1, k2 * W - off + 1), min(ln, (k2 + 1) * W - off)
                sums = [locus_summary(idx[m][k], sq, s0, e0) for m in methods]
                cls = locus_class(sums, tol, W, [apx[m] for m in methods])
                if cls is None:
                    continue
                for m, x in zip(methods, sums):
                    x["method"], x["approx"] = m, apx[m]
                rows_loci.append({"pair": [a, b], "direction": direction, "genome": g1, "other": g2, "side": k,
                                  "seq": sq, "start": s0, "end": e0, "class": cls, "n": int(v[fi["n"]]),
                                  "disagree": v[fi["dis"]] / v[fi["n"]],
                                  "counts": dict((x, int(v[fi["c_" + x]])) for x in POS_CLASSES), "methods": sums})
        log("diff: %s-%s: %d positions per genome, %d methods" % (a, b, N, M))
    if not rows_pair:
        log("diff: nothing to compare")
        return None
    for r, q in zip(ptests, bh_adjust([r["p_cov"] if r["p_cov"] == r["p_cov"] else 1.0 for r in ptests])):
        r["q_cov"] = q

    # synteny blocks: covered bases, breakpoints, inversions (exact, no sampling)
    rows_block = []
    btol = args.diff_bp_tolerance
    for a, b in top["pairs"]:
        bl = dict((m, read_blocks_tsv(os.path.join(out, m, "pairs", "%s__%s.blocks.tsv" % (a, b)))) for m in methods)
        if not all(bl.values()):
            continue
        ua = dict((m, merge_intervals([(x["r"], x["rs"], x["re"]) for x in bl[m]])) for m in methods)
        ub = dict((m, merge_intervals([(x["q"], x["qs"], x["qe"]) for x in bl[m]])) for m in methods)
        inv = dict((m, merge_intervals([(x["r"], x["rs"], x["re"]) for x in bl[m] if x["strand"] == "-"])) for m in methods)
        bpa = dict((m, breakpoints(bl[m], "a", lens[a], btol)) for m in methods)
        bpb = dict((m, breakpoints(bl[m], "b", lens[b], btol)) for m in methods)
        for i, j in mp:
            m1, m2 = methods[i], methods[j]
            r = {"pair": [a, b], "m1": m1, "m2": m2, "blocks1": len(bl[m1]), "blocks2": len(bl[m2])}
            for side, u in (("a", ua), ("b", ub)):
                inter = interval_intersect_len(u[m1], u[m2])
                uni = interval_len(u[m1]) + interval_len(u[m2]) - inter
                r["jaccard_" + side] = inter / float(uni) if uni else float("nan")
            i1, i2 = interval_len(inv[m1]), interval_len(inv[m2])
            ii = interval_intersect_len(inv[m1], inv[m2])
            r["inv_bp1"], r["inv_bp2"] = i1, i2
            r["inv_jaccard"] = ii / float(i1 + i2 - ii) if i1 + i2 - ii > 0 else float("nan")
            for side, bp in (("a", bpa), ("b", bpb)):
                ok1, n1 = bp_recall(bp[m1], bp[m2], btol)
                ok2, n2 = bp_recall(bp[m2], bp[m1], btol)
                r["bp1_" + side], r["bp2_" + side] = n1, n2
                r1 = ok1 / float(n1) if n1 else float("nan")
                r2 = ok2 / float(n2) if n2 else float("nan")
                r["bp_f1_" + side] = (2 * r1 * r2 / (r1 + r2)) if n1 and n2 and r1 + r2 > 0 else \
                    (1.0 if not n1 and not n2 else 0.0)
            rows_block.append(r)

    # BUSCO genes: category of each gene with each method (paired)
    rows_busco, rows_cochran = [], []
    cats = {}
    for m in methods:
        p = os.path.join(out, m, "busco", "busco_synteny.tsv")
        if os.path.isfile(p):
            with open(p) as f:
                hdr = f.readline().rstrip("\n").split("\t")
                cats[m] = [dict(zip(hdr, l.rstrip("\n").split("\t"))) for l in f]
    if len(cats) == M:
        btests = []
        for a, b in top["pairs"]:
            col = "%s__%s" % (a, b)
            if col not in cats[methods[0]][0]:
                continue
            ids = [r["busco_id"] for r in cats[methods[0]]]
            per = dict((m, dict((r["busco_id"], r.get(col, "-")) for r in cats[m])) for m in methods)
            shared = [i for i in ids if all(per[m].get(i) in ("C", "R", "H", "O") for m in methods)]
            if not shared:
                continue
            for i, j in mp:
                m1, m2 = methods[i], methods[j]
                x = [per[m1][g] for g in shared]
                y = [per[m2][g] for g in shared]
                bb = sum(1 for u, v in zip(x, y) if u == "C" and v != "C")
                cc = sum(1 for u, v in zip(x, y) if u != "C" and v == "C")
                r = {"pair": [a, b], "m1": m1, "m2": m2, "n": len(shared),
                     "col1": sum(1 for u in x if u == "C"), "col2": sum(1 for v in y if v == "C"),
                     "both": sum(1 for u, v in zip(x, y) if u == "C" and v == "C"), "only1": bb, "only2": cc,
                     "agree": sum(1 for u, v in zip(x, y) if u == v) / float(len(shared)),
                     "kappa": cohen_kappa(x, y), "p": mcnemar_exact(bb, cc)}
                rows_busco.append(r)
                btests.append(r)
            if M >= 3:
                Q, pq = cochran_q([[1 if per[m][g] == "C" else 0 for m in methods] for g in shared])
                rows_cochran.append({"pair": [a, b], "n": len(shared), "Q": Q, "df": M - 1, "p": pq})
        for r, q in zip(btests, bh_adjust([r["p"] for r in btests])):
            r["q"] = q

    # pooled over the pairs and the directions (figures and summary)
    pool = {"coverage": {}, "jaccard": {}, "concordance": {}, "exact": {}}
    for i, m in enumerate(methods):
        pool["coverage"][m] = pooled[fi["cov%d" % i]] / pooled[fi["n"]]
    for i, j in mp:
        tag = "%d_%d" % (i, j)
        for key, num, den in (("jaccard", "both", "either"), ("concordance", "agree", "both"), ("exact", "exact", "both")):
            v = pooled[fi[num + tag]] / pooled[fi[den + tag]] if pooled[fi[den + tag]] else float("nan")
            pool[key]["%s|%s" % (methods[i], methods[j])] = pool[key]["%s|%s" % (methods[j], methods[i])] = v
    subsets_pooled = [([methods[i] for i in range(M) if mk >> i & 1], c / pooled[fi["n"]])
                      for mk, c in sorted(pooled_subsets.items(), key=lambda kv: -kv[1])]
    res = {"methods": methods, "samples": N, "tolerance": tol, "bootstrap": B, "bp_tolerance": btol,
           "delta": args.diff_delta, "seed": args.diff_seed, "numpy": _np is not None,
           "pairs": rows_pair, "per_method": rows_method, "subsets": rows_subset, "subsets_pooled": subsets_pooled,
           "hotspots": rows_hot, "blocks": rows_block, "busco": rows_busco, "cochran": rows_cochran, "pooled": pool,
           "loci": rows_loci, "seconds": round(time.time() - t0)}
    write_diff_tables(ddir, res, examples, methods)
    diff_locus_plots(out, ddir, res, methods, lens, suffix)
    figs = []
    fp = os.path.join(ddir, "diff_matrix.svg")
    plot_diff_matrix(fp, methods, pool)
    figs.append(("diff_matrix", fp))
    fp = os.path.join(ddir, "diff_upset.svg")
    plot_diff_upset(fp, methods, subsets_pooled)
    figs.append(("diff_upset", fp))
    fp = os.path.join(ddir, "diff_coverage.svg")
    plot_diff_coverage(fp, methods, rows_method)
    figs.append(("diff_coverage", fp))
    res["figures"] = dict(figs)
    with open(os.path.join(ddir, "diff.json"), "w") as f:
        json.dump(json_clean(res), f, indent=1)
    write_diff_report(ddir, res, figs)
    best = max(((k, v) for k, v in pool["concordance"].items() if v == v), key=lambda kv: kv[1], default=None)
    worst = min(((k, v) for k, v in pool["concordance"].items() if v == v), key=lambda kv: kv[1], default=None)
    log("diff: %d methods compared in %.0f s (%s); most concordant %s %.1f%%, least %s %.1f%% (%s/diff/report.html)"
        % (M, time.time() - t0, "numpy" if _np is not None else "pure Python", best[0] if best else "-",
           100 * best[1] if best else 0, worst[0] if worst else "-", 100 * worst[1] if worst else 0, out))
    return res


def json_clean(o):
    """NaN -> null (strict JSON)"""
    if isinstance(o, float):
        return None if o != o else o
    if isinstance(o, dict):
        return dict((k, json_clean(v)) for k, v in o.items())
    if isinstance(o, (list, tuple)):
        return [json_clean(v) for v in o]
    return o


def fmt_ci(t, pct=True, digits=1):
    est, lo, hi = t[:3]
    k = 100.0 if pct else 1.0
    if est != est:
        return "-"
    if lo != lo:
        return ("%." + str(digits) + "f") % (k * est)
    return ("%." + str(digits) + "f [%." + str(digits) + "f, %." + str(digits) + "f]") % (k * est, k * lo, k * hi)


def fmt_p(p):
    if p != p:
        return "-"
    return "%.2g" % p if p >= 1e-4 else "%.1e" % p


def write_diff_tables(ddir, res, examples, methods):
    def num(x, d=4):
        return "" if x is None or x != x else ("%." + str(d) + "f") % x

    def pnum(x):
        return "" if x is None or x != x else "%.4g" % x
    with open(os.path.join(ddir, "diff_pairs.tsv"), "w") as f:
        f.write("genome_a\tgenome_b\tdirection\tmethod_1\tmethod_2\tsampled\tcoverage_1\tcoverage_2\tcoverage_diff\t"
                "coverage_diff_low\tcoverage_diff_high\tp_coverage\tq_coverage\tjaccard\tjaccard_low\tjaccard_high\t"
                "aligned_by_both\tconcordance\tconcordance_low\tconcordance_high\texact\tidentity_diff\t"
                "identity_diff_low\tidentity_diff_high\n")
        for r in res["pairs"]:
            f.write("\t".join([r["pair"][0], r["pair"][1], r["direction"], r["m1"], r["m2"], str(r["n"]),
                               num(r["cov1"]), num(r["cov2"])] + [num(x) for x in r["cov_diff"]] +
                              [pnum(r["p_cov"]), pnum(r["q_cov"])] + [num(x) for x in r["jaccard"]] +
                              [str(r["both"])] + [num(x) for x in r["concordance"]] + [num(r["exact"][0])] +
                              [num(x, 3) for x in r["identity_diff"]]) + "\n")
    with open(os.path.join(ddir, "diff_methods.tsv"), "w") as f:
        f.write("genome_a\tgenome_b\tdirection\tmethod\tsampled\tcoverage\tcoverage_low\tcoverage_high\t"
                "covered_bp_est\tunique\tunique_low\tunique_high\tconsensus\tconsensus_low\tconsensus_high\n")
        for r in res["per_method"]:
            f.write("\t".join([r["pair"][0], r["pair"][1], r["direction"], r["method"], str(r["n"])] +
                              [num(x) for x in r["coverage"]] + ["%.0f" % r["covered_bp"]] +
                              [num(x) for x in r["unique"]] + [num(x) for x in r["consensus"]]) + "\n")
    with open(os.path.join(ddir, "diff_subsets.tsv"), "w") as f:
        f.write("genome_a\tgenome_b\tdirection\tmethods_aligning\tpositions\tfraction\n")
        for r in res["subsets"]:
            f.write("%s\t%s\t%s\t%s\t%d\t%.5f\n" % (r["pair"][0], r["pair"][1], r["direction"],
                                                   ",".join(r["methods"]) or "none", r["n"], r["frac"]))
    with open(os.path.join(ddir, "diff_blocks.tsv"), "w") as f:
        f.write("genome_a\tgenome_b\tmethod_1\tmethod_2\tblocks_1\tblocks_2\tjaccard_a\tjaccard_b\tinverted_bp_1\t"
                "inverted_bp_2\tinverted_jaccard\tbreakpoints_a_1\tbreakpoints_a_2\tbreakpoint_f1_a\t"
                "breakpoints_b_1\tbreakpoints_b_2\tbreakpoint_f1_b\n")
        for r in res["blocks"]:
            f.write("\t".join([r["pair"][0], r["pair"][1], r["m1"], r["m2"], str(r["blocks1"]), str(r["blocks2"]),
                               num(r["jaccard_a"]), num(r["jaccard_b"]), str(r["inv_bp1"]), str(r["inv_bp2"]),
                               num(r["inv_jaccard"]), str(r["bp1_a"]), str(r["bp2_a"]), num(r["bp_f1_a"]),
                               str(r["bp1_b"]), str(r["bp2_b"]), num(r["bp_f1_b"])]) + "\n")
    if res["busco"]:
        with open(os.path.join(ddir, "diff_busco.tsv"), "w") as f:
            f.write("genome_a\tgenome_b\tmethod_1\tmethod_2\tshared_single_copy\tcollinear_1\tcollinear_2\t"
                    "collinear_both\tonly_1\tonly_2\tcategory_agreement\tkappa\tp_mcnemar\tq\n")
            for r in res["busco"]:
                f.write("\t".join([r["pair"][0], r["pair"][1], r["m1"], r["m2"], str(r["n"]), str(r["col1"]),
                                   str(r["col2"]), str(r["both"]), str(r["only1"]), str(r["only2"]), num(r["agree"]),
                                   num(r["kappa"]), pnum(r["p"]), pnum(r["q"])]) + "\n")
            for r in res["cochran"]:
                f.write("# Cochran Q %s-%s: n = %d, Q = %.3f, df = %d, p = %s\n"
                        % (r["pair"][0], r["pair"][1], r["n"], r["Q"], r["df"], fmt_p(r["p"])))
    with open(os.path.join(ddir, "diff_hotspots.tsv"), "w") as f:
        f.write("genome_a\tgenome_b\tdirection\tfrom\tto\tsampled\tdisagreement\n")
        for r in res["hotspots"]:
            f.write("%s\t%s\t%s\t%s\t%s\t%d\t%.4f\n" % (r["pair"][0], r["pair"][1], r["direction"], r["from"], r["to"],
                                                       r["n"], r["disagree"]))
    with open(os.path.join(ddir, "diff_loci.tsv"), "w") as f:
        f.write("# windows where the sampled positions disagree most, compared exactly (class: consistent, partial "
                "(some methods only), endpoint, strand, copy, approx (not comparable: coordinates only)); pos_*: "
                "sampled positions by kind; the methods agreeing are counts, not probabilities\n")
        f.write("genome_a\tgenome_b\tdirection\tsequence\tstart\tend\tclass\tsampled\tdisagreement\t" +
                "\t".join("pos_" + x for x in POS_CLASSES) + "\t" +
                "\t".join("%s_%s" % (m, c) for m in methods for c in ("target", "strand", "target_start", "target_end",
                                                                      "first", "last", "covered", "alignments",
                                                                      "targets", "precision")) + "\n")
        for r in res.get("loci", []):
            row = [r["pair"][0], r["pair"][1], r["direction"], r["seq"], str(r["start"]), str(r["end"]), r["class"],
                   str(r["n"]), "%.4f" % r["disagree"]] + [str(r["counts"][x]) for x in POS_CLASSES]
            for x in r["methods"]:
                if x["target"] is None:
                    row += ["-", "-", "-", "-", "-", "-", "0", str(x["alignments"]), "0"]
                else:
                    row += [x["target"], x["strand"], str(x["tstart"]), str(x["tend"]), str(x["first"]), str(x["last"]),
                            str(x["covered"]), str(x["alignments"]), str(x["targets"])]
                row.append("approximate" if x["approx"] else "exact")
            f.write("\t".join(row) + "\n")
    with open(os.path.join(ddir, "diff_examples.tsv"), "w") as f:
        f.write("direction\tsequence\tposition\t%s\n" % "\t".join(methods))
        for r in sorted(examples, key=lambda r: (r[0], r[1], r[2])):
            f.write("\t".join(str(x) for x in r) + "\n")


def plot_diff_matrix(path, methods, pool):
    """method x method: mapping concordance (upper triangle), Jaccard of the
    aligned positions (lower), coverage (diagonal)"""
    n = len(methods)
    cell = 64 if n <= 7 else max(40, int(460 / n))
    lab = max(text_w(m, 12) for m in methods) + 16
    left, top = int(lab + 20), int(lab * 0.75 + 96)
    sub = "upper right: same mapping (%); lower left: Jaccard of the aligned positions (%); diagonal: positions aligned (%)"
    W = max(left + n * cell + 90, int(text_w(sub, 11) + 40))
    H = top + n * cell + 30
    svg = SVG(W, H, "Agreement between the alignment methods")
    svg.text(20, 26, "Agreement between the alignment methods", size=16, color=INK, weight="600")
    svg.text(20, 46, sub, size=11, color=MUTED)
    svg.text(20, 64, "pooled over the genome pairs and both directions, sampled positions", size=11, color=MUTED)
    for j, m in enumerate(methods):
        svg.text(left + j * cell + cell / 2.0 + 4, top - 8, m, size=12, anchor="start", rotate=-45, color=INK2)
    # color scale on the range of the values (the methods often agree on
    # more than 90% of the positions: a 0-100 scale would hide the differences)
    vals = [pool["coverage"][m] for m in methods] + [v for d in (pool["concordance"], pool["jaccard"])
                                                     for v in d.values() if v == v]
    lo = min(vals) if vals else 0.0
    lo = max(0.0, math.floor(lo * 20 - 1e-9) / 20.0) if lo < 1 else 0.95
    span = max(1e-9, 1.0 - lo)
    for i, mi in enumerate(methods):
        svg.text(left - 8, top + i * cell + cell / 2.0 + 4, mi, size=12, anchor="end", color=INK2)
        for j, mj in enumerate(methods):
            x, y = left + j * cell, top + i * cell
            if i == j:
                v, what = pool["coverage"][mi], "aligned positions"
            elif j > i:
                v, what = pool["concordance"].get("%s|%s" % (mi, mj)), "same mapping"
            else:
                v, what = pool["jaccard"].get("%s|%s" % (mi, mj)), "Jaccard"
            if v is None or v != v:
                svg.add('<rect x="%d" y="%d" width="%d" height="%d" fill="%s"/>' % (x + 1, y + 1, cell - 2, cell - 2, GRID))
                continue
            k = min(len(SEQ_RAMP) - 1, max(0, int((v - lo) / span * (len(SEQ_RAMP) - 1) + 0.5)))
            tip = "%s%s: %s %.2f%%" % (mi, "" if i == j else " / " + mj, what, 100 * v)
            svg.add('<rect x="%d" y="%d" width="%d" height="%d" rx="3" fill="%s"%s><title>%s</title></rect>'
                    % (x + 1, y + 1, cell - 2, cell - 2, SEQ_RAMP[k],
                       ' stroke="%s" stroke-width="1.5"' % INK2 if i == j else "", esc(tip)))
            if cell >= 40:
                svg.text(x + cell / 2.0, y + cell / 2.0 + 4, "%.1f" % (100 * v) if v < 0.9995 else "100", size=11,
                         anchor="middle", color="#ffffff" if k >= 7 else INK)
    sx0 = left + n * cell + 30
    for k, col in enumerate(reversed(SEQ_RAMP)):
        svg.add('<rect x="%d" y="%.1f" width="14" height="%.1f" fill="%s"/>'
                % (sx0, top + k * (n * cell) / float(len(SEQ_RAMP)), (n * cell) / float(len(SEQ_RAMP)) + 0.5, col))
    svg.text(sx0 + 20, top + 9, "100", size=10, color=MUTED)
    svg.text(sx0 + 20, top + n * cell, "%g" % (100 * lo), size=10, color=MUTED)
    svg.save(path)


def plot_diff_upset(path, methods, subsets, top_n=15):
    """UpSet-like plot: positions aligned by each combination of methods"""
    subs = [s for s in subsets if s[0]][:top_n]
    none = sum(f for m, f in subsets if not m)
    n = len(methods)
    lab = max(text_w(m, 12) for m in methods) + 16
    colw, barh = 34, 160
    left, top = int(lab + 30), 96
    W = max(left + len(subs) * colw + 40, 560)
    H = top + barh + 24 + n * 22 + 40
    svg = SVG(W, H, "Positions aligned by each combination of methods")
    svg.text(20, 26, "Positions aligned by each combination of methods", size=16, color=INK, weight="600")
    svg.text(20, 46, "pooled over the genome pairs and directions; %.1f%% of the sampled positions aligned by no method"
             % (100 * none), size=11, color=MUTED)
    mx = max([f for _, f in subs] or [1.0])
    for t in nice_ticks(100 * mx, 4):
        y = top + barh - barh * (t / 100.0) / mx
        svg.add('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="%s" stroke-width="1"/>'
                % (left - 6, y, left + len(subs) * colw, y, GRID))
        svg.text(left - 10, y + 4, "%g%%" % t, size=10, anchor="end", color=MUTED)
    for c, (ms, f) in enumerate(subs):
        x = left + c * colw + 6
        h = barh * f / mx
        svg.add('<rect x="%.1f" y="%.1f" width="%d" height="%.1f" rx="3" fill="%s"><title>%s: %.2f%% of the positions'
                '</title></rect>' % (x, top + barh - h, colw - 12, max(h, 1), SERIES[0] if len(ms) == n else SEQ_RAMP[3]
                                     if len(ms) > 1 else SERIES[1], esc(" + ".join(ms)), 100 * f))
        if colw >= 30 and h > 0:
            svg.text(x + (colw - 12) / 2.0, top + barh - h - 4, "%.1f" % (100 * f), size=9, anchor="middle", color=INK2)
    y0 = top + barh + 24
    for r, m in enumerate(methods):
        y = y0 + r * 22
        svg.text(left - 10, y + 4, m, size=12, anchor="end", color=INK2)
        for c, (ms, f) in enumerate(subs):
            cx = left + c * colw + colw / 2.0
            svg.add('<circle cx="%.1f" cy="%d" r="5" fill="%s"/>' % (cx, y, INK if m in ms else GRID))
    for c, (ms, f) in enumerate(subs):
        rs = [r for r, m in enumerate(methods) if m in ms]
        if len(rs) > 1:
            cx = left + c * colw + colw / 2.0
            svg.add('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="%s" stroke-width="2"/>'
                    % (cx, y0 + rs[0] * 22, cx, y0 + rs[-1] * 22, INK))
    svg.text(20, H - 14, "dark blue: all the methods; light blue: several; orange: a single method", size=10, color=MUTED)
    svg.save(path)


def plot_diff_coverage(path, methods, rows):
    """Positions aligned by each method, with block bootstrap 95% intervals,
    for each pair and direction"""
    groups = []
    for r in rows:
        if not groups or groups[-1][0] != r["direction"]:
            groups.append((r["direction"], []))
        groups[-1][1].append(r)
    lab = max(text_w(m, 11) for m in methods) + max(text_w(g, 12) for g, _ in groups) + 30
    left, top, row, bw = int(lab + 20), 76, 18, 460
    H = top + sum(len(g[1]) * row + 16 for g in groups) + 40
    W = left + bw + 120
    svg = SVG(W, H, "Positions aligned by each method")
    svg.text(20, 26, "Positions aligned by each method", size=16, color=INK, weight="600")
    svg.text(20, 46, "% of the sampled positions of the first genome aligned to the second (dot); 95% block "
                     "bootstrap interval (line); the axis does not start at 0", size=11, color=MUTED)
    lo_all = min(r["coverage"][1] if r["coverage"][1] == r["coverage"][1] else r["coverage"][0] for r in rows)
    x0v = max(0.0, math.floor(lo_all * 20) / 20.0 - 0.05)
    X = lambda v: left + bw * (v - x0v) / (1.0 - x0v)
    y = top
    for t in nice_ticks(100 - 100 * x0v, 5):
        xv = X(x0v + t / 100.0)
        svg.add('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="%s" stroke-width="1"/>'
                % (xv, top - 6, xv, H - 34, GRID))
        svg.text(xv, H - 20, "%g%%" % (100 * x0v + t), size=10, anchor="middle", color=MUTED)
    for g, rs in groups:
        svg.text(20, y + 12, g, size=12, color=INK, weight="600")
        for r in rs:
            est, lo, hi = r["coverage"]
            svg.text(left - 10, y + 12, r["method"], size=11, anchor="end", color=INK2)
            if lo == lo:
                svg.add('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="%s" stroke-width="2" stroke-linecap="round"/>'
                        % (X(lo), y + 8, X(hi), y + 8, SEQ_RAMP[4]))
            svg.add('<circle cx="%.1f" cy="%d" r="4.5" fill="%s" stroke="%s" stroke-width="2"><title>%s %s: %.2f%% '
                    '[%.2f, %.2f]</title></circle>' % (X(est), y + 8, SERIES[0], SURFACE, esc(g), esc(r["method"]),
                                                       100 * est, 100 * lo if lo == lo else float("nan"),
                                                       100 * hi if hi == hi else float("nan")))
            svg.text(left + bw + 8, y + 12, "%.2f%%" % (100 * est), size=10, color=MUTED)
            y += row
        y += 16
    svg.save(path)


def write_diff_report(ddir, res, figs):
    methods = res["methods"]

    def inline(p):
        with open(p) as f:
            s = f.read()
        return s[s.index("<svg"):]
    fig = dict((k, '<figure><div class="fig">%s</div></figure>' % inline(p)) for k, p in figs)
    # summary sentences
    pool = res["pool"] if "pool" in res else res["pooled"]
    conc = sorted(((k, v) for k, v in pool["concordance"].items() if v == v and k.split("|")[0] < k.split("|")[1]),
                  key=lambda kv: kv[1])
    sig = [r for r in res["pairs"] if r.get("q_cov", 1) < 0.05]
    summ = []
    if conc:
        summ.append("映射位置最一致的一对方法是 <b>%s</b>（%.2f%%），最不一致的是 <b>%s</b>（%.2f%%）。"
                    % (esc(conc[-1][0].replace("|", " 与 ")), 100 * conc[-1][1], esc(conc[0][0].replace("|", " 与 ")),
                       100 * conc[0][1]))
    summ.append("%d 个方法两两比较的 %d 项比对覆盖差异中，%d 项在 BH 校正后显著（q &lt; 0.05）。"
                % (len(methods), len(res["pairs"]), len(sig)))
    if res["cochran"]:
        summ.append("BUSCO 共线判定的 Cochran Q 检验：%s。" % "；".join(
            "%s-%s Q = %.2f，p = %s" % (r["pair"][0], r["pair"][1], r["Q"], fmt_p(r["p"])) for r in res["cochran"]))
    prow = "".join(
        "<tr><td>%s</td><td>%s</td><td>%s</td><td class=num>%s</td><td class=num>%s</td><td class=num>%s</td>"
        "<td class=num>%s</td><td class=num>%s</td><td class=num>%s</td><td class=num>%s</td></tr>"
        % (esc(r["direction"]), esc(r["m1"]), esc(r["m2"]), fmt_ci(r["cov_diff"], digits=2), fmt_p(r["q_cov"]),
           fmt_ci(r["jaccard"]), "%d" % r["both"], fmt_ci(r["concordance"], digits=2), fmt_ci(r["exact"]),
           fmt_ci(r["identity_diff"], pct=False, digits=2)) for r in res["pairs"])
    mrow = "".join(
        "<tr><td>%s</td><td>%s</td><td class=num>%s</td><td class=num>%s</td><td class=num>%s</td></tr>"
        % (esc(r["direction"]), esc(r["method"]), fmt_ci(r["coverage"], digits=2), fmt_ci(r["unique"], digits=2),
           fmt_ci(r["consensus"], digits=2)) for r in res["per_method"])
    brow = "".join(
        "<tr><td>%s-%s</td><td>%s</td><td>%s</td><td class=num>%d / %d</td><td class=num>%.1f / %.1f</td>"
        "<td class=num>%s</td><td class=num>%s / %s</td></tr>"
        % (esc(r["pair"][0]), esc(r["pair"][1]), esc(r["m1"]), esc(r["m2"]), r["blocks1"], r["blocks2"],
           100 * r["jaccard_a"], 100 * r["jaccard_b"],
           "-" if r["inv_jaccard"] != r["inv_jaccard"] else "%.1f" % (100 * r["inv_jaccard"]),
           "-" if r["bp_f1_a"] != r["bp_f1_a"] else "%.2f" % r["bp_f1_a"],
           "-" if r["bp_f1_b"] != r["bp_f1_b"] else "%.2f" % r["bp_f1_b"]) for r in res["blocks"])
    busco_html = ""
    if res["busco"]:
        busco_html = ("<h2>BUSCO 共线判定</h2><p class=sub>两个基因组中都是完整单拷贝的 BUSCO，在不同比对方法下是否判为“共线”"
                      "（配对比较：McNemar 精确检验，BH 校正；类别一致率与 Cohen κ 基于四个类别）。</p>"
                      "<table><tr><th>基因组对</th><th>方法 1</th><th>方法 2</th><th class=num>BUSCO 数</th>"
                      "<th class=num>共线 1 / 2</th><th class=num>仅 1 / 仅 2</th><th class=num>类别一致</th>"
                      "<th class=num>κ</th><th class=num>p</th><th class=num>q</th></tr>%s</table>%s"
                      % ("".join("<tr><td>%s-%s</td><td>%s</td><td>%s</td><td class=num>%d</td><td class=num>%d / %d</td>"
                                 "<td class=num>%d / %d</td><td class=num>%.1f%%</td><td class=num>%.3f</td>"
                                 "<td class=num>%s</td><td class=num>%s</td></tr>"
                                 % (esc(r["pair"][0]), esc(r["pair"][1]), esc(r["m1"]), esc(r["m2"]), r["n"], r["col1"],
                                    r["col2"], r["only1"], r["only2"], 100 * r["agree"], r["kappa"], fmt_p(r["p"]),
                                    fmt_p(r["q"])) for r in res["busco"]),
                         ("<p class=sub>Cochran Q（所有方法的共线判定是否相同）：%s</p>" % "；".join(
                             "%s-%s：n = %d，Q = %.2f，df = %d，p = %s" % (r["pair"][0], r["pair"][1], r["n"], r["Q"],
                                                                         r["df"], fmt_p(r["p"]))
                             for r in res["cochran"])) if res["cochran"] else ""))
    cname = dict(LOCUS_CLASSES)
    lrows = []
    for r in res.get("loci", []):
        a, b = r["pair"]
        cells = []
        for x in r["methods"]:
            ax = "x" if r["side"] == 0 else "y"
            if x["target"] is None:
                t = "<span class=muted>无比对</span>"
                href = "../%s/plots/dotplot_%s__%s.html#%s=%s:%d-%d" % (x["method"], a, b, ax, r["seq"], r["start"], r["end"])
            else:
                t = "%s:%s-%s %s · %s" % (esc(x["target"]), "{:,}".format(x["tstart"]), "{:,}".format(x["tend"]),
                                          "反向" if x["strand"] == "-" else "同向", fmt_bp(x["covered"]))
                if x["targets"] > 1:
                    t += " · 另有 %d 处" % (x["targets"] - 1)
                if x["approx"]:
                    t += " · 近似"
                other = "%s:%d-%d" % (x["target"], x["tstart"], x["tend"])
                win = "%s:%d-%d" % (r["seq"], r["start"], r["end"])
                href = "../%s/plots/dotplot_%s__%s.html#x=%s&y=%s" % (x["method"], a, b, win if ax == "x" else other,
                                                                    other if ax == "x" else win)
            cells.append("<td><b>%s</b> %s <a href=\"%s\" target=_blank>点图</a></td>" % (esc(x["method"]), t, esc(href)))
        c = r["counts"]
        lrows.append("<tr><td>%s</td><td>%s %s:%s-%s</td><td>%s</td><td class=num>%d / %d / %d / %d / %d</td>%s</tr>"
                     % (esc(r.get("id", "")), esc(r["genome"]), esc(r["seq"]), "{:,}".format(r["start"]),
                        "{:,}".format(r["end"]), cname[r["class"]], c["cons"], c["part"], c["shift"], c["strand"],
                        c["copy"], "".join(cells)))
        if r.get("plots"):
            lrows.append("<tr class=plots><td></td><td colspan=%d>%s</td></tr>" % (3 + len(r["methods"]), "".join(
                "<img src=\"%s\" width=260 height=272 alt=\"%s\">" % (esc(r["plots"][m]), esc(m)) for m in methods
                if m in r["plots"])))
    hot = ("<table><tr><th></th><th>区域</th><th>类别</th><th class=num>抽样位置：一致 / 仅部分 / 偏移 / 反向 / 他处</th>%s</tr>%s</table>"
           % ("".join("<th>%s</th>" % esc(m) for m in methods), "".join(lrows))) if lrows else "<p class=sub>没有不一致的窗口。</p>"
    page = """<!DOCTYPE html>
<html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>比对方法差异统计</title>
<style>
:root { color-scheme: light; --page:#f9f9f7; --card:#fcfcfb; --ink:#0b0b0b; --ink2:#52514e; --muted:#898781;
        --line:#e1e0d9; --accent:#2a78d6; }
@media (prefers-color-scheme: dark) {
  :root { color-scheme: dark; --page:#0d0d0d; --card:#1a1a19; --ink:#f0efec; --ink2:#c3c2b7; --muted:#898781;
          --line:#2c2c2a; --accent:#3987e5; } }
body { margin:0; background:var(--page); color:var(--ink); font-family:system-ui,-apple-system,"Segoe UI",sans-serif; line-height:1.5; }
main { max-width:1280px; margin:0 auto; padding:24px; }
h1 { font-size:22px; margin:0 0 4px; } h2 { font-size:17px; margin:28px 0 10px; }
.sub { color:var(--ink2); font-size:14px; }
table { border-collapse:collapse; width:100%%; background:var(--card); font-size:13px; margin-bottom:10px; }
th, td { padding:5px 9px; border-bottom:1px solid var(--line); text-align:left; }
th { color:var(--ink2); font-weight:600; } th.num { text-align:right; }
td.num { text-align:right; font-variant-numeric:tabular-nums; white-space:nowrap; }
figure { margin:16px 0; background:var(--card); border:1px solid var(--line); border-radius:8px; padding:12px; }
.fig { overflow-x:auto; background:#fcfcfb; border-radius:4px; } .fig svg { max-width:100%%; height:auto; display:block; }
details { background:var(--card); border:1px solid var(--line); border-radius:8px; padding:10px 12px; margin:10px 0; }
details > summary { cursor:pointer; color:var(--ink2); }
code { font-size:12px; } .muted { color:var(--muted); }
tr.plots td { border-bottom:1px solid var(--line); } tr.plots img { margin:4px 8px 4px 0; border:1px solid var(--line); border-radius:4px; }
</style></head><body><main>
<h1>比对方法差异统计</h1>
<div class="sub">%d 种方法：%s · 每个基因组每对抽样 %d 个位置 · 映射一致容差 %d bp · 块自助法 %d 次 · GenoAstra %s</div>
<p>%s</p>
<h2>方法间一致性</h2>%s%s
<h2>方法两两比较（抽样位置）</h2>
<p class=sub>覆盖差异 = 方法 1 − 方法 2 的比对覆盖（百分点）；Jaccard = 两者都比上 / 至少一个比上；映射一致 = 两者都比上的位置中，
映射到对方基因组同一序列、同一链、相差不超过 %d bp 的比例（精确一致为 0 bp）；identity 差 = 两者都比上的位置上所在比对的 identity 之差（百分点）。
方括号为 95%% 置信区间：把基因组分成窗口，对窗口做块自助重抽样，以保留相邻位置的相关性；p 值来自同一自助分布，q 为 BH 校正。</p>
<table><tr><th>方向</th><th>方法 1</th><th>方法 2</th><th class=num>覆盖差异 (%%)</th><th class=num>q</th>
<th class=num>Jaccard (%%)</th><th class=num>两者都比上</th><th class=num>映射一致 (%%)</th><th class=num>精确一致 (%%)</th>
<th class=num>identity 差</th></tr>%s</table>
<h2>各方法</h2>
<p class=sub>独有 = 只有该方法比上的位置比例；共识 = 该方法比上且至少还有一个方法比上的位置中，其映射得到多数其他方法支持的比例。</p>
%s
<table><tr><th>方向</th><th>方法</th><th class=num>比对覆盖 (%%)</th><th class=num>独有 (%%)</th><th class=num>共识 (%%)</th></tr>%s</table>
<h2>共线性块</h2>
<p class=sub>按完整的共线性块计算（不抽样）：块覆盖的 Jaccard（A / B 两侧）、倒位块的 Jaccard、断点一致性 F1（断点 = 块的端点，不含序列末端；两方法断点相距不超过 %s 视为一致）。</p>
<table><tr><th>基因组对</th><th>方法 1</th><th>方法 2</th><th class=num>块数</th><th class=num>块覆盖 Jaccard A / B (%%)</th>
<th class=num>倒位 Jaccard (%%)</th><th class=num>断点 F1 A / B</th></tr>%s</table>
%s
<h2>分歧位点</h2>
<p class=sub>抽样位置不一致比例最高的窗口，按各方法在窗口内的比对精确比较：主要目标的序列、方向和两端（容差 %d bp）。
各方法的小图使用相同的窗口和尺度。支持某一结果的方法数只是计数，不是概率：共用种子或链接方式的方法可能犯同样的错误。</p>
%s
<h2>文件</h2>
<p class=sub><code>diff_pairs.tsv</code>（方法两两比较）、<code>diff_methods.tsv</code>（各方法）、<code>diff_subsets.tsv</code>（方法组合）、
<code>diff_blocks.tsv</code>（共线性块）、<code>diff_busco.tsv</code>（BUSCO，若有）、<code>diff_loci.tsv</code>（分歧位点）、<code>diff_hotspots.tsv</code>、<code>diff_examples.tsv</code>、
<code>diff.json</code>（全部结果）。使用 %s；随机种子 %d；比对文件：%s。</p>
</main></body></html>
""" % (len(methods), esc(" / ".join(methods)), res["samples"], res["tolerance"], res["bootstrap"], esc(VERSION),
       "".join(summ), fig.get("diff_matrix", ""), fig.get("diff_upset", ""), res["tolerance"], prow,
       fig.get("diff_coverage", ""), mrow, fmt_bp(res["bp_tolerance"]), brow, busco_html, res["tolerance"], hot,
       "numpy" if res["numpy"] else "纯 Python（未找到 numpy）", res["seed"],
       "过滤后的 delta（.filter.delta）" if res["delta"] != "raw" else "原始 delta")
    with open(os.path.join(ddir, "report.html"), "w", encoding="utf-8", newline="\n") as f:
        f.write(page)


# ---------------------------------------------------------------------------
# Genome-specific sequence: private regions, new genes, repeats (mumsyn unique)
# ---------------------------------------------------------------------------
GENE_CLASSES = [
    ("core", "core", "所有其他基因组中都有同源序列，至少一个在共线位置"),
    ("nonsyntenic", "non-syntenic copy", "其他基因组中的同源序列都不在共线位置（转座或重复产生的拷贝）"),
    ("dispensable", "dispensable", "部分其他基因组中缺失"),
    ("denovo_candidate", "de novo candidate",
     "其他基因组的共线位置有同源序列，但那里都没有注释基因（从头起源的候选，也可能是注释差异）"),
    ("specific_homolog", "specific, protein homolog elsewhere",
     "其他基因组中没有同源 DNA 序列，但 miniprot 找到了同源蛋白（高度分化的同源基因）"),
    ("specific", "genome-specific", "其他基因组中既没有同源 DNA 序列，也没有同源蛋白（独有的新基因）")]
# shared -> genome-specific: blue ramp (ordinal), then categorical accents
GENE_COLORS = ["#104281", "#2a78d6", "#86b6ef", SERIES[2], SERIES[6], SERIES[1]]
GENE_STATUS = [
    ("O", "共线位置有同源序列，对方在那里注释了基因（直系同源基因）"),
    ("U", "共线位置有同源序列，但对方在那里没有注释基因"),
    ("S", "共线位置有同源序列（对方没有基因注释）"),
    ("N", "有同源序列，但不在共线位置"),
    ("P", "只有部分同源序列"),
    ("H", "没有同源 DNA 序列，但有同源蛋白（miniprot）"),
    ("A", "没有同源序列")]
COMPOSITION = [("core", "core", "与所有其他基因组都有直系比对"),
               ("dispensable", "dispensable", "只与部分基因组有直系比对"),
               ("private_homolog", "private, similar sequence elsewhere",
                "没有直系比对，但在其他基因组中有相似序列（重复、转座或复制的拷贝）"),
               ("novel", "novel", "在任何其他基因组中都没有相似序列")]
COMPOSITION_COLORS = ["#104281", "#2a78d6", "#86b6ef", SERIES[1]]
REPEAT_STATUS = [("specific", "只在该基因组中"), ("expanded", "扩张"), ("private_insertions", "有独有插入")]
GENETIC_CODE = dict(zip([a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"],
                        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))

def translate(nt):
    nt = nt.upper()
    return "".join(GENETIC_CODE.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3))


def ink_on(color):
    """text color readable on a fill"""
    c = color.lstrip("#")
    rgb = [int(c[i:i + 2], 16) / 255.0 for i in (0, 2, 4)]
    lin = [v / 12.92 if v <= 0.04045 else ((v + 0.055) / 1.055) ** 2.4 for v in rgb]
    lum = 0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2]
    return "#ffffff" if lum < 0.2 else INK


class IvSet(object):
    """Merged intervals {seq: [(start, end)]}: covered length of a range"""

    def __init__(self, merged):
        self.m = merged
        self.d = dict((s, ([a for a, _ in L], L)) for s, L in merged.items())

    def cover(self, seq, s, e):
        x = self.d.get(seq)
        if not x:
            return 0
        starts, L = x
        i = bisect.bisect_right(starts, e) - 1
        tot = 0
        while i >= 0:
            a, b = L[i]
            if b < s:
                break
            tot += min(b, e) - max(a, s) + 1
            i -= 1
        return tot

    def total(self):
        return interval_len(self.m)


def iv_union(*sets):
    return merge_intervals([(s, a, b) for u in sets for s, L in u.items() for a, b in L])


def iv_subtract(u, v):
    """merged intervals u minus merged intervals v"""
    res = {}
    for s, L in u.items():
        M = v.get(s, [])
        out, j = [], 0
        for a, b in L:
            cur = a
            while j < len(M) and M[j][1] < cur:
                j += 1
            k = j
            while k < len(M) and M[k][0] <= b:
                if M[k][0] > cur:
                    out.append((cur, M[k][0] - 1))
                cur = max(cur, M[k][1] + 1)
                k += 1
            if cur <= b:
                out.append((cur, b))
        if out:
            res[s] = out
    return res


def iv_filter(u, min_len):
    res = {}
    for s, L in u.items():
        k = [x for x in L if x[1] - x[0] + 1 >= min_len]
        if k:
            res[s] = k
    return res


def count_cover(lens, sets):
    """number of the interval sets covering each base -> {count: merged intervals}"""
    res = defaultdict(list)
    for seq, L in lens.items():
        ev = []
        for st in sets:
            for a, b in st.get(seq, ()):
                ev.append((a, 1))
                ev.append((b + 1, -1))
        ev.sort()
        cur, prev = 0, 1
        for p, d in ev:
            if p > prev and prev <= L:
                res[cur].append((seq, prev, min(p - 1, L)))
                prev = p
            cur += d
        if prev <= L:
            res[cur].append((seq, prev, L))
    return dict((k, merge_intervals(v)) for k, v in res.items())


def split_alignment(s1, e1, s2, e2, deltas, min_gap):
    """Aligned stretches of one delta alignment without its gaps of >= min_gap
    bases: ([(ref start, end)], [(query start, end)]), query forward strand"""
    rp, qo = s1, 0
    rcut, qcut = [], []
    i, n = 0, len(deltas)
    while i < n:
        d = deltas[i]
        run = abs(d) - 1
        rp += run
        qo += run
        pos = d > 0
        j = i + 1
        while j < n and abs(deltas[j]) == 1 and (deltas[j] > 0) == pos:
            j += 1
        g = j - i
        if pos:
            if g >= min_gap:
                rcut.append((rp, rp + g - 1))
            rp += g
        else:
            if g >= min_gap:
                qcut.append((qo, qo + g - 1))
            qo += g
        i = j

    def pieces(lo, hi, cuts):
        res, cur = [], lo
        for a, b in cuts:
            if a > cur:
                res.append((cur, a - 1))
            cur = b + 1
        if cur <= hi:
            res.append((cur, hi))
        return res
    rseg = pieces(s1, e1, rcut)
    qlen = abs(e2 - s2)
    if s2 <= e2:
        qseg = [(s2 + a, s2 + b) for a, b in pieces(0, qlen, qcut)]
    else:
        qseg = [(s2 - b, s2 - a) for a, b in pieces(0, qlen, qcut)]
    return rseg, qseg


def delta_aligned(path, min_gap=10, min_idy=0.0):
    """Bases aligned by the alignments of a delta file, without the gaps of
    >= min_gap bases inside them (sequence inserted in one genome is not
    aligned): ([(ref seq, start, end)], [(query seq, start, end)])"""
    ri, qi = [], []
    if not os.path.isfile(path):
        return ri, qi
    r = q = None
    cur, deltas = None, []
    with open(path) as f:
        f.readline()
        f.readline()
        for line in f:
            if line.startswith(">"):
                p = line[1:].split()
                r, q = p[0], p[1]
                continue
            p = line.split()
            if len(p) == 7:
                cur = [int(x) for x in p[:5]]
                deltas = []
            elif len(p) == 1 and cur is not None:
                d = int(p[0])
                if d:
                    deltas.append(d)
                    continue
                if min_idy > 0:
                    ln = max(cur[1] - cur[0] + 1, abs(cur[3] - cur[2]) + 1)
                    if 100.0 * (1.0 - float(cur[4]) / ln) < min_idy:
                        cur = None
                        continue
                rs, qs = split_alignment(cur[0], cur[1], cur[2], cur[3], deltas, min_gap)
                ri.extend((r, a, b) for a, b in rs)
                qi.extend((q, a, b) for a, b in qs)
                cur = None
    return ri, qi


def stream_fasta(path):
    name, buf = None, []
    with open_text(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                h = line[1:].strip()
                name, buf = (h.split()[0] if h else "seq"), []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def file_stamp(path):
    st = os.stat(path)
    return {"path": os.path.abspath(path), "size": st.st_size, "mtime": int(st.st_mtime)}


def read_json(path):
    try:
        with open(path) as f:
            return json.load(f)
    except Exception:
        return None


def write_json(path, d):
    with open(path + ".tmp", "w") as f:
        json.dump(d, f)
    os.replace(path + ".tmp", path)


def unique_cache_dir(out):
    """Shared by the methods of a multi-method run"""
    parent = os.path.dirname(os.path.abspath(out))
    d = read_json(os.path.join(parent, "mumsyn.json"))
    if d and "methods" in d:
        return os.path.join(parent, "unique_cache")
    return os.path.join(out, "unique_cache")


def scan_genome(path, cache_dir, name):
    """Assembly gaps (runs of >= 10 N) and soft-masked runs (>= 10 lower case
    bases) of a genome; cached"""
    os.makedirs(cache_dir, exist_ok=True)
    cf = os.path.join(cache_dir, name + ".scan.json")
    key = file_stamp(path)
    key["v"] = 1
    d = read_json(cf) if os.path.isfile(cf) else None
    if d and d.get("key") == key:
        return d
    gap_re = re.compile(r"[Nn]{10,}")
    low_re = re.compile(r"[a-z]{10,}")
    lens, gaps, soft = {}, {}, {}
    sbp = 0
    for nm, s in stream_fasta(path):
        lens[nm] = len(s)
        g = [(m.start() + 1, m.end()) for m in gap_re.finditer(s)]
        if g:
            gaps[nm] = g
        lo = [(m.start() + 1, m.end()) for m in low_re.finditer(s)]
        if lo:
            soft[nm] = lo
            sbp += sum(b - a + 1 for a, b in lo)
    d = {"key": key, "lens": lens, "gaps": gaps, "soft": soft, "soft_bp": sbp}
    write_json(cf, d)
    return d


def genome_file_spec(spec, names, what, exts):
    """DIR (files named after the genomes) or GENOME=PATH,... -> {genome: path}"""
    res = {}
    if not spec:
        return res
    if os.path.isdir(spec):
        files = sorted(os.listdir(spec))
        for g in names:
            for fn in files:
                base = re.sub(r"\.gz$", "", fn)
                if any(base == g + e for e in exts) or (base.startswith(g + ".") and
                                                         any(base.endswith(e) for e in exts)):
                    res[g] = os.path.abspath(os.path.join(spec, fn))
                    break
        return res
    for it in spec.split(","):
        if not it.strip():
            continue
        if "=" not in it:
            die("%s: expected a directory or GENOME=PATH,...: '%s'" % (what, it))
        g, p = [x.strip() for x in it.split("=", 1)]
        if g not in names:
            die("%s: unknown genome '%s' (%s)" % (what, g, ", ".join(names)))
        if not os.path.isfile(p):
            die("%s: %s not found" % (what, p))
        res[g] = os.path.abspath(p)
    return res


def parse_gene_annotation(path):
    """GFF3 or GTF -> genes with their representative transcript (longest
    CDS, else longest exons): id, name, seq, start, end, strand, cds
    [(start, end, phase)], exons [(start, end)]"""
    genes, tx = {}, {}
    gtf = None
    with open_text(path) as f:
        for line in f:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            try:
                seq, typ, s, e, strand, phase, attr = p[0], p[2], int(p[3]), int(p[4]), p[6], p[7], p[8]
            except ValueError:
                continue
            tl = typ.lower()
            if gtf is None:
                gtf = bool(re.search(r'\w+\s+"[^"]*"', attr)) and not re.search(r"(^|;)\s*\w+=", attr)
            if gtf:
                a = dict(re.findall(r'(\S+)\s+"([^"]*)"', attr))
                gid, tid = a.get("gene_id"), a.get("transcript_id")
                if not gid:
                    continue
                g = genes.setdefault(gid, {"id": gid, "name": a.get("gene_name", gid), "seq": seq, "strand": strand,
                                           "start": s, "end": e, "tx": []})
                g["start"], g["end"] = min(g["start"], s), max(g["end"], e)
                if tl in ("cds", "exon") and tid:
                    t = tx.setdefault(tid, {"id": tid, "gene": gid, "cds": [], "exons": []})
                    if tl == "cds":
                        t["cds"].append((s, e, int(phase) if phase.isdigit() else 0))
                    else:
                        t["exons"].append((s, e))
                continue
            a = {}
            for kv in attr.split(";"):
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    a[k.strip()] = v.strip()
            fid = a.get("ID")
            parents = [x for x in a.get("Parent", "").split(",") if x]
            if tl in ("gene", "pseudogene", "ncrna_gene", "protein_coding_gene", "transposable_element_gene") and fid:
                g = genes.setdefault(fid, {"id": fid, "tx": []})
                g.update({"name": a.get("Name", fid), "seq": seq, "strand": strand, "start": s, "end": e,
                          "type": typ})
            elif tl in ("cds", "exon"):
                for par in parents:
                    t = tx.setdefault(par, {"id": par, "gene": None, "cds": [], "exons": []})
                    if tl == "cds":
                        t["cds"].append((s, e, int(phase) if phase.isdigit() else 0))
                    else:
                        t["exons"].append((s, e))
                    t.setdefault("seq", seq)
                    t.setdefault("strand", strand)
            elif fid and parents:
                t = tx.setdefault(fid, {"id": fid, "gene": None, "cds": [], "exons": []})
                t.update({"gene": parents[0], "seq": seq, "strand": strand})
    for tid, t in tx.items():
        gid = t.get("gene") or tid
        g = genes.get(gid)
        if g is None:
            if not t["cds"] and not t["exons"]:
                continue
            xs = [x[0] for x in t["cds"]] + [x[0] for x in t["exons"]]
            ys = [x[1] for x in t["cds"]] + [x[1] for x in t["exons"]]
            g = genes[gid] = {"id": gid, "name": gid, "seq": t.get("seq"), "strand": t.get("strand", "+"),
                              "start": min(xs), "end": max(ys), "tx": []}
        g.setdefault("tx", []).append(t)
    res = []
    for gid, g in genes.items():
        txs = [t for t in g.get("tx", []) if t["cds"] or t["exons"]]
        if not txs or not g.get("seq"):
            continue
        best = max(txs, key=lambda t: (sum(e - s + 1 for s, e, _ in t["cds"]), sum(e - s + 1 for s, e in t["exons"])))
        cds = sorted(set(best["cds"]))
        exons = sorted(set(best["exons"])) or [(s, e) for s, e, _ in cds]
        res.append({"id": gid, "name": g.get("name", gid), "seq": g["seq"], "start": g["start"], "end": g["end"],
                    "strand": g.get("strand", "+"), "tx": best["id"], "cds": cds, "exons": exons,
                    "coding": bool(cds)})
    res.sort(key=lambda x: (x["seq"], x["start"]))
    return res


def gene_protein(g, pieces):
    """protein of the representative transcript from its CDS sequences ->
    (protein, internal stop codon)"""
    cds = g["cds"]
    nt = "".join(pieces[(g["id"], k)] for k in range(len(cds)))
    first = cds[0] if g["strand"] != "-" else cds[-1]
    if g["strand"] == "-":
        nt = revcomp(nt)
    if 0 < first[2] < 3:
        nt = nt[first[2]:]
    p = translate(nt).rstrip("*")
    return p, ("*" in p)


def add_proteins(rows, gby):
    """protein sequence of the coding genes of rows (once)"""
    by = defaultdict(list)
    for r in rows:
        if r["gene"]["coding"] and "protein" not in r:
            by[r["genome"]].append(r)
    for x, want in by.items():
        regions = defaultdict(list)
        for r in want:
            g = r["gene"]
            for k, (s, e, _) in enumerate(g["cds"]):
                regions[g["seq"]].append((s, e, (g["id"], k)))
        pieces = dict((k, v.upper()) for k, v in extract_regions(gby[x]["path"], regions).items())
        for r in want:
            g = r["gene"]
            r["protein"], r["internal_stop"] = None, False
            if all((g["id"], k) in pieces for k in range(len(g["cds"]))):
                r["protein"], r["internal_stop"] = gene_protein(g, pieces)


def parse_repeat_annotation(path):
    """RepeatMasker .out, GFF3 (EDTA, RepeatMasker -gff) or BED ->
    [(seq, start, end, strand, family, class)]"""
    res = []
    kind = None
    with open_text(path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            p = line.split()
            if kind is None:
                if len(p) >= 14 and p[0].isdigit() and p[8] in ("+", "C"):
                    kind = "out"
                elif len(line.split("\t")) >= 9:
                    kind = "gff"
                elif len(p) >= 3 and p[1].isdigit():
                    kind = "bed"
                else:
                    continue
            if kind == "out":
                if len(p) < 11 or not p[0].isdigit():
                    continue
                try:
                    res.append((p[4], int(p[5]), int(p[6]), "-" if p[8] == "C" else "+", p[9], p[10]))
                except ValueError:
                    pass
            elif kind == "gff":
                t = line.rstrip("\n").split("\t")
                if len(t) < 9:
                    continue
                try:
                    s, e = int(t[3]), int(t[4])
                except ValueError:
                    continue
                at = t[8]
                fam = None
                for pat in (r"Motif:([^\"\s;]+)", r"(?:^|;)\s*Name=([^;]+)", r"(?:^|;)\s*Target=([^;\s]+)",
                            r"(?:^|;)\s*ID=([^;]+)"):
                    m = re.search(pat, at)
                    if m:
                        fam = m.group(1)
                        break
                m = re.search(r"(?:^|;)\s*(?:Classification|class)=([^;]+)", at)
                res.append((t[0], s, e, t[6] if t[6] in "+-" else "+", fam or t[2], m.group(1) if m else t[2]))
            else:
                try:
                    s, e = int(p[1]) + 1, int(p[2])
                except ValueError:
                    continue
                nm = p[3] if len(p) > 3 else "repeat"
                fam, cls = (nm.split("#", 1) + ["Unknown"])[:2]
                res.append((p[0], s, e, p[5] if len(p) > 5 and p[5] in "+-" else "+", fam, cls))
    return res


def plain_genome(g, cache):
    """plain FASTA of a genome (the nucmer engines do not all read gzip)"""
    src = g.get("aln_path") or g["path"]
    with open(src, "rb") as f:
        if f.read(2) != b"\x1f\x8b":
            return src
    os.makedirs(os.path.join(cache, "genomes"), exist_ok=True)
    dst = os.path.join(cache, "genomes", g["name"] + ".fa")
    if not (os.path.isfile(dst) and os.path.getmtime(dst) >= os.path.getmtime(src)):
        with gzip.open(src, "rb") as fi, open(dst + ".tmp", "wb") as fo:
            shutil.copyfileobj(fi, fo, 1 << 22)
        os.replace(dst + ".tmp", dst)
    return dst


def nucmer_mm2(ref, qry, prefix, threads, engine_opts, preset="asm20"):
    """nucmer with the minimap2 engine; True if it wrote the delta file"""
    cmd = [find_tool("nucmer"), "--aligner", "minimap2", "--preset", preset, "--engine-opts", engine_opts,
           "-t", str(threads), "-p", prefix, ref, qry]
    with open(prefix + ".log", "w") as fo:
        fo.write("# " + " ".join(cmd) + "\n")
        fo.flush()
        r = subprocess.run(cmd, stdout=fo, stderr=subprocess.STDOUT)
    return r.returncode == 0 and os.path.isfile(prefix + ".delta")


HOMOLOGY_OPTS = "-f 5000"


def private_homology(names, gby, zero, cache, threads, min_len=100, min_aln=50, min_idy=70.0):
    """Similar sequence, in each other genome, of the private segments of the
    genomes (no orthologous alignment with any other genome), which the
    pairwise alignments can miss (repeat copies, duplicated genes): the
    segments of all the other genomes against one genome at a time, with the
    minimap2 engine of nucmer (repetitive minimizers kept). Cached.
    -> {x: {y: merged intervals of x}}, or None if the engine failed"""
    hdir = os.path.join(cache, "homology")
    os.makedirs(hdir, exist_ok=True)
    segs = []
    for x in names:
        for s in sorted(zero[x]):
            for a, b in zero[x][s]:
                if b - a + 1 >= min_len:
                    segs.append((x, s, a, b))
    res = dict((x, defaultdict(list)) for x in names)
    if not segs:
        return dict((x, {}) for x in names)
    # sequences of the segments, once per genome
    seqs = {}
    for x in names:
        regions = defaultdict(list)
        for k, (gx, s, a, b) in enumerate(segs):
            if gx == x:
                regions[s].append((a, b, k))
        if regions:
            seqs.update((k, v.upper()) for k, v in extract_regions(gby[x]["path"], regions).items())
    log("unique: similar sequence of %d private segments (%s) in the other genomes"
        % (len(segs), fmt_bp(sum(b - a + 1 for _, _, a, b in segs))))
    for y in names:
        ks = [k for k, t in enumerate(segs) if t[0] != y and k in seqs]
        if not ks:
            continue
        ref = plain_genome(gby[y], cache)
        text = "".join(">u%d\n%s\n" % (k, seqs[k]) for k in ks)
        key = hashlib.md5((text + json.dumps(file_stamp(ref), sort_keys=True) + HOMOLOGY_OPTS).encode()).hexdigest()[:16]
        jf = os.path.join(hdir, "%s.%s.json" % (y, key))
        hits = read_json(jf) if os.path.isfile(jf) else None
        if hits is None:
            prefix = os.path.join(hdir, "%s.%s" % (y, key))
            with open(prefix + ".query.fa", "w") as f:
                f.write(text)
            if not nucmer_mm2(ref, prefix + ".query.fa", prefix, threads, HOMOLOGY_OPTS):
                log("warning: the private segments could not be searched for similar sequence (nucmer --aligner "
                    "minimap2 failed, see %s.log): 'novel' is only the sequence not aligned at all in the pairwise "
                    "alignments" % prefix)
                return None
            _, qi = delta_aligned(prefix + ".delta", min_idy=min_idy)
            hits = [(int(q[1:]), a, b) for q, a, b in qi if b - a + 1 >= min_aln]
            write_json(jf, hits)
            for ext in (".query.fa", ".delta"):
                if os.path.isfile(prefix + ext):
                    os.remove(prefix + ext)
        for k, qs, qe in hits:
            x, s, a, _ = segs[k]
            res[x][y].append((s, a + qs - 1, a + qe - 1))
    return dict((x, dict((y, merge_intervals(L)) for y, L in d.items())) for x, d in res.items())


def find_miniprot(args):
    if getattr(args, "no_protein_check", False):
        return None
    if getattr(args, "miniprot", None):
        return find_exe(args.miniprot, ["miniprot"], "miniprot", hint="conda install -c bioconda miniprot",
                        opt="--miniprot")
    return shutil.which("miniprot")


def miniprot_search(exe, proteins, genome_path, cache_dir, gname, threads, opts):
    """proteins {md5: sequence} aligned to a genome with miniprot (index and
    hits cached) -> {md5: best hit or None}"""
    mdir = os.path.join(cache_dir, "miniprot")
    os.makedirs(mdir, exist_ok=True)
    hf = os.path.join(mdir, gname + ".hits.json")
    key = file_stamp(genome_path)
    key["opts"] = opts or ""
    cache = read_json(hf) if os.path.isfile(hf) else None
    if not cache or cache.get("key") != key:
        cache = {"key": key, "hits": {}}
    todo = dict((k, v) for k, v in proteins.items() if k not in cache["hits"])
    if todo:
        mpi = os.path.join(mdir, gname + ".mpi")
        stamp = mpi + ".stamp.json"
        if not (os.path.isfile(mpi) and read_json(stamp) == file_stamp(genome_path)):
            log("unique: miniprot: indexing %s" % gname)
            with open(os.path.join(mdir, gname + ".index.log"), "w") as fo:
                r = subprocess.run([exe, "-t", str(threads), "-d", mpi, genome_path], stdout=fo,
                                   stderr=subprocess.STDOUT)
            if r.returncode != 0 or not os.path.isfile(mpi):
                die("miniprot failed to index %s (see %s)" % (genome_path, os.path.join(mdir, gname + ".index.log")))
            write_json(stamp, file_stamp(genome_path))
        faa = os.path.join(mdir, "query_%s.faa" % gname)
        write_fasta(faa, sorted(todo.items()), 60)
        paf = os.path.join(mdir, "query_%s.paf" % gname)
        log("unique: miniprot: %d protein(s) against %s" % (len(todo), gname))
        with open(paf, "w") as fo, open(paf + ".log", "w") as fe:
            r = subprocess.run([exe, "-t", str(threads)] + shlex.split(opts or "") + [mpi, faa], stdout=fo, stderr=fe)
        if r.returncode != 0:
            die("miniprot failed (see %s.log)" % paf)
        best = dict((k, None) for k in todo)
        with open(paf) as f:
            for line in f:
                if line.startswith("#"):
                    continue
                t = line.rstrip("\n").split("\t")
                if len(t) < 12 or t[0] not in best:
                    continue
                try:
                    qlen, qs, qe = int(t[1]), int(t[2]), int(t[3])
                except ValueError:
                    continue
                alen = max(1, qe - qs)
                tags = dict((x[:2], x[5:]) for x in t[12:] if len(x) > 5 and x[2] == ":")
                pos = int(tags["np"]) / float(alen) if "np" in tags else int(t[9]) / float(max(1, int(t[10])))
                h = {"cov": round(alen / float(max(1, qlen)), 4), "pos": round(min(1.0, pos), 4), "seq": t[5],
                     "start": int(t[7]) + 1, "end": int(t[8]), "strand": t[4]}
                b = best[t[0]]
                if b is None or h["cov"] * h["pos"] > b["cov"] * b["pos"]:
                    best[t[0]] = h
        cache["hits"].update(best)
        write_json(hf, cache)
    return dict((k, cache["hits"].get(k)) for k in proteins)


def unique_config(out, args, names):
    """Annotations of the analysis: given now (--gff, --repeats), else saved
    by an earlier run (unique/config.json)"""
    if getattr(args, "no_unique", False):
        return None
    cf = os.path.join(out, "unique", "config.json")
    old = read_json(cf) if os.path.isfile(cf) else None
    gff, rep = getattr(args, "gff", None), getattr(args, "repeats", None)
    if not (getattr(args, "unique", False) or gff or rep):
        return old
    cfg = old or {"gff": {}, "repeats": {}, "softmask_only": False}
    if gff:
        cfg["gff"] = genome_file_spec(gff, names, "--gff", (".gff3", ".gff", ".gtf"))
        if not cfg["gff"]:
            die("--gff %s: no annotation found for %s" % (gff, ", ".join(names)))
    if rep:
        cfg["softmask_only"] = rep == "softmask"
        cfg["repeats"] = {} if rep == "softmask" else \
            genome_file_spec(rep, names, "--repeats", (".out", ".gff3", ".gff", ".bed"))
        if rep != "softmask" and not cfg["repeats"]:
            die("--repeats %s: no annotation found for %s" % (rep, ", ".join(names)))
    os.makedirs(os.path.dirname(cf), exist_ok=True)
    with open(cf, "w") as f:
        json.dump(cfg, f, indent=1)
    return cfg


def unique_analysis(out, state, results, order, args):
    """Genome-specific sequence of each genome from its alignments with the
    others: core / dispensable / private / novel bases, genome-specific
    genes (with the annotations), genome-specific repeats (annotations,
    soft-masking, de novo families)"""
    names = list(order)
    if not getattr(args, "no_unique", False) and (getattr(args, "unique", False) or getattr(args, "gff", None) or
                                                   getattr(args, "repeats", None)):
        need_fasta(state["genomes"], "the genome-specific sequence analysis")     # before saving the settings
    cfg = unique_config(out, args, names)
    if cfg is None:
        return None
    t0 = time.time()
    udir = os.path.join(out, "unique")
    os.makedirs(udir, exist_ok=True)
    for f in os.listdir(udir):                  # results of an earlier run
        if f != "config.json" and os.path.isfile(os.path.join(udir, f)):
            os.remove(os.path.join(udir, f))
    cache = unique_cache_dir(out)
    threads = max(1, getattr(args, "threads", 4) or 4)
    gby = dict((g["name"], g) for g in state["genomes"])
    # alignments of each genome with each partner: filtered (orthologous),
    # raw (all similar sequence found), synteny blocks
    part = defaultdict(dict)
    for key, r in results.items():
        a, b = r["stats"]["pair"]
        pre = pair_prefix(out, a, b)
        fr, fq = delta_aligned(pre + ".filter.delta")
        rr, rq = delta_aligned(pre + ".delta")
        for x, y, side, filt, raw in ((a, b, "r", fr, rr), (b, a, "q", fq, rq)):
            bl = [(z["r"], z["rs"], z["re"]) if side == "r" else (z["q"], z["qs"], z["qe"]) for z in r["blocks"]]
            part[x][y] = {"filt": merge_intervals(filt), "raw": merge_intervals(raw + filt),
                          "block": merge_intervals(bl), "side": side, "key": key,
                          "filter_delta": pre + ".filter.delta"}
    names = [nm for nm in names if part.get(nm)]
    if len(names) < 2:
        return None
    minlen = args.unique_min_len
    scans, gaps, cnt, zero = {}, {}, {}, {}
    for x in names:
        scans[x] = scan_genome(gby[x]["path"], cache, x)
        gaps[x] = merge_intervals([(s, a, b) for s, L in scans[x]["gaps"].items() for a, b in L])
        cnt[x] = count_cover(scans[x]["lens"], [part[x][y]["filt"] for y in sorted(part[x])])
        zero[x] = iv_subtract(cnt[x].get(0, {}), gaps[x])
    # similar sequence of the private segments the pairwise alignments missed
    hom = private_homology(names, gby, zero, cache, threads)
    if hom:
        for x in names:
            for y, iv in hom[x].items():
                if y in part[x]:
                    part[x][y]["raw"] = iv_union(part[x][y]["raw"], iv)
    comp, private, novel = {}, {}, {}
    for x in names:
        lens = scans[x]["lens"]
        others = sorted(part[x])
        k = len(others)
        raw_any = iv_union(*[part[x][y]["raw"] for y in others])
        nov = iv_subtract(zero[x], raw_any)
        core = iv_subtract(cnt[x].get(k, {}), gaps[x])
        disp = iv_subtract(merge_intervals([(s, a, b) for c, d in cnt[x].items() if 0 < c < k
                                            for s, L in d.items() for a, b in L]), gaps[x])
        glen = sum(lens.values())
        comp[x] = {"genome": x, "length": glen, "gaps": interval_len(gaps[x]),
                   "assembled": glen - interval_len(gaps[x]), "core": interval_len(core),
                   "dispensable": interval_len(disp), "private_homolog": interval_len(zero[x]) - interval_len(nov),
                   "novel": interval_len(nov), "partners": others, "soft_bp": scans[x]["soft_bp"]}
        private[x], novel[x] = zero[x], nov
        pr = iv_filter(zero[x], minlen)
        nv = IvSet(nov)
        comp[x]["private_regions"] = sum(len(L) for L in pr.values())
        comp[x]["private_regions_bp"] = interval_len(pr)
        comp[x]["novel_regions"] = sum(len(L) for L in iv_filter(nov, minlen).values())
        with open(os.path.join(udir, x + ".private.bed"), "w") as f:
            f.write("#seq\tstart\tend\tname\tnovel_fraction\n")
            n = 0
            for s in sorted(pr):
                for a, b in pr[s]:
                    n += 1
                    f.write("%s\t%d\t%d\t%s_private_%d\t%.3f\n" % (s, a - 1, b, x, n, nv.cover(s, a, b) / float(b - a + 1)))
    with open(os.path.join(udir, "composition.tsv"), "w") as f:
        f.write("genome\tlength\tgaps\tassembled\tcore_bp\tdispensable_bp\tprivate_homolog_bp\tnovel_bp\t"
                "private_regions\tprivate_regions_bp\tnovel_regions\tpartners\n")
        for x in names:
            c = comp[x]
            f.write("%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%s\n"
                    % (x, c["length"], c["gaps"], c["assembled"], c["core"], c["dispensable"], c["private_homolog"],
                       c["novel"], c["private_regions"], c["private_regions_bp"], c["novel_regions"],
                       ",".join(c["partners"])))
    # repeats of each genome: annotation, else soft-masking
    rep_copies, rep_iv, rep_src = {}, {}, {}
    for x in names:
        p = cfg["repeats"].get(x)
        if p:
            rc = parse_repeat_annotation(p)
            lens = scans[x]["lens"]
            rep_copies[x] = [c for c in rc if c[0] in lens]
            if len(rep_copies[x]) < 0.9 * len(rc):
                log("warning: %s: %d of %d repeat copies on sequences absent from genome %s (names differ?)"
                    % (p, len(rc) - len(rep_copies[x]), len(rc), x))
            rep_iv[x] = IvSet(merge_intervals([(c[0], c[1], c[2]) for c in rep_copies[x]]))
            rep_src[x] = "annotation"
            if not rep_copies[x]:
                log("warning: no repeat of genome %s in %s" % (x, p))
        elif scans[x]["soft_bp"] > (0 if cfg.get("softmask_only") else 0.01 * max(1, comp[x]["length"])):
            rep_iv[x] = IvSet(merge_intervals([(s, a, b) for s, L in scans[x]["soft"].items() for a, b in L]))
            rep_src[x] = "softmask"
    res = {"genomes": names, "composition": [comp[x] for x in names], "min_len": minlen,
           "homology_search": hom is not None,
           "config": {"gff": sorted(cfg["gff"]), "repeats": sorted(cfg["repeats"])},
           "present_cov": args.gene_present_cov, "absent_cov": args.gene_absent_cov,
           "min_copies": args.repeat_min_copies, "fold": args.repeat_fold, "private_frac": args.repeat_private_frac,
           "denovo_min_len": args.denovo_min_len, "denovo_min_idy": args.denovo_min_idy,
           "homology_min_cov": args.homology_min_cov, "homology_min_pos": args.homology_min_pos}
    res["genes"] = unique_genes(udir, cache, names, gby, part, results, cfg, rep_iv, args, threads)
    res["repeats"] = unique_repeats(udir, cache, names, gby, private, novel, rep_copies, rep_iv, rep_src, args,
                                    threads)
    res["seconds"] = round(time.time() - t0)
    with open(os.path.join(udir, "unique.json"), "w") as f:
        json.dump(json_clean(res), f, indent=1)
    gn = res["genes"] or {"by_genome": {}}
    log("unique: %s (%.0f s; %s/unique/)" % ("; ".join(
        "%s novel %s, private %s%s" % (x, fmt_bp(comp[x]["novel"]), fmt_bp(comp[x]["novel"] + comp[x]["private_homolog"]),
                                       (", %d specific gene(s)" % gn["by_genome"][x].get("specific", 0))
                                       if x in gn["by_genome"] else "")
        for x in names), time.time() - t0, out))
    return res


def ivset(info, what):
    k = "_iv_" + what
    if k not in info:
        info[k] = IvSet(info[what])
    return info[k]


def map_counterpart(gene, info, results, dindex):
    """Region of the partner genome aligned (filtered alignments) to the CDS
    of a gene -> [(seq, start, end)]"""
    key = info["key"]
    if key not in dindex:
        p = info["filter_delta"]
        al = parse_delta_full(p) if os.path.isfile(p) else []
        dindex[key] = (PosIndex(al, True), PosIndex(al, False))
    idx = dindex[key][0 if info["side"] == "r" else 1]
    hits = defaultdict(list)
    segs = gene["cds"] or [(a, b, 0) for a, b in gene["exons"]]
    big = max(segs, key=lambda t: t[1] - t[0])
    for p in (segs[0][0], segs[-1][1], (big[0] + big[1]) // 2):
        for seq, pos, strand, _ in idx.map(gene["seq"], p):
            hits[seq].append(pos)
    if hits:
        return [(seq, min(v), max(v)) for seq, v in hits.items()]
    # no alignment over the CDS itself: position projected through the block
    mid = (gene["start"] + gene["end"]) // 2
    half = max(1, (gene["end"] - gene["start"]) // 2)
    res = []
    for bl in results[key]["blocks"]:
        if info["side"] == "r" and bl["r"] == gene["seq"] and bl["rs"] <= mid <= bl["re"]:
            p = busco_expected(bl, mid)
            res.append((bl["q"], int(p - half), int(p + half)))
        elif info["side"] == "q" and bl["q"] == gene["seq"] and bl["qs"] <= mid <= bl["qe"]:
            f = (mid - bl["qs"]) / float(max(1, bl["qe"] - bl["qs"]))
            p = bl["rs"] + f * (bl["re"] - bl["rs"]) if bl["strand"] == "+" else bl["re"] - f * (bl["re"] - bl["rs"])
            res.append((bl["r"], int(p - half), int(p + half)))
    return res


def gene_class(st):
    v = list(st.values())
    if v and all(c in "US" for c in v) and "U" in v:
        return "denovo_candidate"
    if v and all(c == "N" for c in v):
        return "nonsyntenic"
    if all(c in "OUSN" for c in v):
        return "core"
    if all(c in "AP" for c in v):
        return "specific"
    if all(c in "APH" for c in v):
        return "specific_homolog"
    return "dispensable"


def unique_genes(udir, cache, names, gby, part, results, cfg, rep_iv, args, threads):
    """Every annotated gene against each other genome: syntenic ortholog,
    syntenic but unannotated there, non-syntenic homolog, partial, protein
    homolog only (miniprot), absent; then classes"""
    if not cfg["gff"]:
        return None
    genes = {}
    for x in names:
        p = cfg["gff"].get(x)
        if not p:
            continue
        gs = parse_gene_annotation(p)
        lens = gby[x].get("lens") or {}
        known = [g for g in gs if g["seq"] in lens] if lens else gs
        if gs and len(known) < 0.9 * len(gs):
            log("warning: %s: %d of %d genes on sequences absent from the genome (names differ?)"
                % (p, len(gs) - len(known), len(gs)))
        if gs and not known:
            die("%s: none of the gene sequences (%s, ...) is in genome %s" % (p, gs[0]["seq"], x))
        genes[x] = known
        log("unique: %s: %d genes (%d coding) in %s" % (x, len(known), sum(1 for g in known if g["coding"]), p))
    if not genes:
        return None
    gene_iv = dict((x, IntervalIndex([(g["seq"], g["start"], g["end"], k) for k, g in enumerate(genes[x])]))
                   for x in genes)
    pres, absc = args.gene_present_cov, args.gene_absent_cov
    dindex = {}
    rows = []
    for x in names:
        if x not in genes:
            continue
        for g in genes[x]:
            segs = [(s, e) for s, e, _ in g["cds"]] or g["exons"]
            L = float(sum(e - s + 1 for s, e in segs)) or 1.0
            st, cov = {}, {}
            for y in sorted(part[x]):
                info = part[x][y]
                raw = sum(ivset(info, "raw").cover(g["seq"], s, e) for s, e in segs) / L
                filt = sum(ivset(info, "filt").cover(g["seq"], s, e) for s, e in segs) / L
                blk = sum(ivset(info, "block").cover(g["seq"], s, e) for s, e in segs) / L
                if filt >= pres and blk >= pres:
                    if y in genes:
                        cp = map_counterpart(g, info, results, dindex)
                        code = "O" if any(gene_iv[y].hits(s2, a2, b2, 0.0) for s2, a2, b2 in cp) else "U"
                    else:
                        code = "S"
                elif raw >= pres:
                    code = "N"
                elif raw >= absc:
                    code = "P"
                else:
                    code = "A"
                st[y] = code
                cov[y] = (round(raw, 3), round(min(filt, blk), 3))
            rf = sum(rep_iv[x].cover(g["seq"], s, e) for s, e in segs) / L if x in rep_iv else 0.0
            rows.append({"genome": x, "gene": g, "status": st, "cov": cov, "repeat_frac": round(rf, 3)})
    # proteins of the genes without homologous DNA in some genome: miniprot
    mp = find_miniprot(args)
    need = [r for r in rows if r["gene"]["coding"] and any(c in "AP" for c in r["status"].values())]
    add_proteins(need, gby)
    checked = bool(mp and need)
    if checked:
        for y in names:
            q = {}
            for r in need:
                p = r.get("protein")
                if p and len(p) >= 30 and r["status"].get(y) in ("A", "P"):
                    q[hashlib.md5(p.encode()).hexdigest()] = p
            if not q:
                continue
            hits = miniprot_search(mp, q, gby[y].get("aln_path") or gby[y]["path"], cache, y, threads,
                                   args.miniprot_opts)
            for r in need:
                p = r.get("protein")
                if not p or len(p) < 30 or r["status"].get(y) not in ("A", "P"):
                    continue
                h = hits.get(hashlib.md5(p.encode()).hexdigest())
                if h and h["cov"] >= args.homology_min_cov and h["pos"] >= args.homology_min_pos:
                    r["status"][y] = "H"
                    r.setdefault("homologs", {})[y] = h
    elif need and not mp:
        log("unique: miniprot not used (not found, or --no-protein-check): the genes without homologous DNA in "
            "another genome are not checked at the protein level")
    for r in rows:
        r["class"] = gene_class(r["status"])
    special = ("specific", "specific_homolog", "denovo_candidate")
    add_proteins([r for r in rows if r["class"] in special], gby)
    by = dict((x, Counter(r["class"] for r in rows if r["genome"] == x)) for x in genes)
    # tables
    with open(os.path.join(udir, "genes.tsv"), "w") as f:
        f.write("genome\tgene\tname\tseq\tstart\tend\tstrand\tcds_bp\tprotein_aa\tclass\t%s\t%s\trepeat_fraction\t"
                "internal_stop\tprotein_homologs\n" % ("\t".join("status_" + y for y in names),
                                                       "\t".join("cov_%s(any,syntenic)" % y for y in names)))
        for r in rows:
            g = r["gene"]
            f.write("%s\t%s\t%s\t%s\t%d\t%d\t%s\t%d\t%s\t%s\t%s\t%s\t%.3f\t%s\t%s\n" % (
                r["genome"], g["id"], g["name"], g["seq"], g["start"], g["end"], g["strand"],
                sum(e - s + 1 for s, e, _ in g["cds"]), len(r["protein"]) if r.get("protein") else "", r["class"],
                "\t".join(r["status"].get(y, "-" if y == r["genome"] else "") for y in names),
                "\t".join("%.2f,%.2f" % r["cov"][y] if y in r["cov"] else "" for y in names), r["repeat_frac"],
                "yes" if r.get("internal_stop") else "",
                ";".join("%s:%s:%d-%d(cov %.2f, pos %.2f)" % (y, h["seq"], h["start"], h["end"], h["cov"], h["pos"])
                         for y, h in sorted(r.get("homologs", {}).items()))))
    with open(os.path.join(udir, "gene_pav.tsv"), "w") as f:
        f.write("genome\tgene\t%s\tclass\n" % "\t".join(names))
        val = {"O": "1", "U": "1", "S": "1", "N": "1", "P": "0.5", "H": "H", "A": "0"}
        for r in rows:
            f.write("%s\t%s\t%s\t%s\n" % (r["genome"], r["gene"]["id"], "\t".join(
                "1" if y == r["genome"] else val.get(r["status"].get(y, ""), "") for y in names), r["class"]))
    with open(os.path.join(udir, "gene_classes.tsv"), "w") as f:
        f.write("genome\tgenes\t%s\n" % "\t".join(k for k, _, _ in GENE_CLASSES))
        for x in names:
            if x in by:
                f.write("%s\t%d\t%s\n" % (x, len(genes[x]), "\t".join(str(by[x].get(k, 0)) for k, _, _ in GENE_CLASSES)))
    for x in genes:
        sel = [r for r in rows if r["genome"] == x and r["class"] in special]
        with open(os.path.join(udir, x + ".specific_genes.gff3"), "w") as f:
            f.write("##gff-version 3\n")
            for r in sel:
                g = r["gene"]
                f.write("%s\tmumsyn\tgene\t%d\t%d\t.\t%s\t.\tID=%s;Name=%s;class=%s;status=%s\n"
                        % (g["seq"], g["start"], g["end"], g["strand"], g["id"], g["name"], r["class"],
                           ",".join("%s:%s" % kv for kv in sorted(r["status"].items()))))
                f.write("%s\tmumsyn\tmRNA\t%d\t%d\t.\t%s\t.\tID=%s;Parent=%s\n"
                        % (g["seq"], g["start"], g["end"], g["strand"], g["tx"], g["id"]))
                for s, e in g["exons"]:
                    f.write("%s\tmumsyn\texon\t%d\t%d\t.\t%s\t.\tParent=%s\n" % (g["seq"], s, e, g["strand"], g["tx"]))
                for s, e, ph in g["cds"]:
                    f.write("%s\tmumsyn\tCDS\t%d\t%d\t.\t%s\t%d\tParent=%s\n" % (g["seq"], s, e, g["strand"], ph, g["tx"]))
        write_fasta(os.path.join(udir, x + ".specific_genes.faa"),
                    [("%s class=%s" % (r["gene"]["id"], r["class"]), r["protein"]) for r in sel if r.get("protein")], 60)
    top = defaultdict(list)
    for r in rows:
        if r["class"] in special:
            g = r["gene"]
            top[r["genome"]].append({"gene": g["id"], "name": g["name"], "class": r["class"],
                                     "loc": "%s:%d-%d%s" % (g["seq"], g["start"], g["end"], g["strand"]),
                                     "aa": len(r["protein"]) if r.get("protein") else 0,
                                     "repeat_frac": r["repeat_frac"], "status": r["status"],
                                     "homologs": r.get("homologs", {})})
    for x in top:
        top[x].sort(key=lambda d: (special.index(d["class"]), -d["aa"]))
    return {"by_genome": dict((x, dict(c)) for x, c in by.items()), "annotated": [x for x in names if x in genes],
            "n": dict((x, len(genes[x])) for x in genes), "protein_check": checked, "miniprot": mp or "",
            "top": dict((x, v[:40]) for x, v in top.items()),
            "positions": dict((x, [(r["gene"]["seq"], r["gene"]["start"], r["gene"]["end"], r["class"]) for r in rows
                                   if r["genome"] == x and r["class"] in special]) for x in genes)}


def repeat_status(n, n_priv, others, min_copies, fold):
    """specific / expanded / private_insertions / '' for a family with n
    copies (n_priv private) in a genome and the copies in the others"""
    mo = max(others) if others else 0
    if others and mo == 0 and n >= min_copies:
        return "specific"
    if others and n > mo and (n_priv >= min_copies or (n >= fold * max(1, mo) and n - mo >= min_copies)):
        return "expanded"
    if n_priv >= min_copies:
        return "private_insertions"
    return ""


def unique_repeats(udir, cache, names, gby, private, novel, rep_copies, rep_iv, rep_src, args, threads):
    """Repeat copies in the private regions, families specific to a genome or
    expanded, de novo families of the novel sequence"""
    res = {"source": rep_src, "genomes": {}, "families": [], "denovo": {}}
    piv = dict((x, IvSet(private[x])) for x in names)
    niv = dict((x, IvSet(novel[x])) for x in names)
    fam = defaultdict(lambda: defaultdict(lambda: {"copies": 0, "bp": 0, "private_copies": 0, "private_bp": 0,
                                                  "novel_bp": 0, "class": ""}))
    for x in names:
        st = {"source": rep_src.get(x, "none")}
        if x in rep_iv:
            st["repeat_bp"] = rep_iv[x].total()
            st["private_repeat_bp"] = sum(rep_iv[x].cover(s, a, b) for s, L in private[x].items() for a, b in L)
            st["novel_repeat_bp"] = sum(rep_iv[x].cover(s, a, b) for s, L in novel[x].items() for a, b in L)
        if x in rep_copies:
            with open(os.path.join(udir, x + ".repeat_copies.tsv"), "w") as f:
                f.write("seq\tstart\tend\tstrand\tfamily\tclass\tprivate_fraction\tnovel_fraction\n")
                for s, a, b, strand, fm, cl in rep_copies[x]:
                    ln = float(b - a + 1)
                    pf = piv[x].cover(s, a, b) / ln
                    nf = niv[x].cover(s, a, b) / ln
                    d = fam[fm][x]
                    d["copies"] += 1
                    d["bp"] += b - a + 1
                    d["class"] = cl
                    d["private_bp"] += int(round(pf * ln))
                    d["novel_bp"] += int(round(nf * ln))
                    if pf >= args.repeat_private_frac:
                        d["private_copies"] += 1
                    f.write("%s\t%d\t%d\t%s\t%s\t%s\t%.3f\t%.3f\n" % (s, a, b, strand, fm, cl, pf, nf))
        res["genomes"][x] = st
    annotated = [x for x in names if x in rep_copies]
    rows = []
    for fm, per in fam.items():
        for x in annotated:
            d = per.get(x)
            if not d or not d["copies"]:
                continue
            oth = [per[y]["copies"] if y in per else 0 for y in annotated if y != x]
            rows.append({"genome": x, "family": fm, "class": d["class"], "copies": d["copies"], "bp": d["bp"],
                         "private_copies": d["private_copies"], "private_bp": d["private_bp"],
                         "novel_bp": d["novel_bp"],
                         "copies_by_genome": dict((y, per[y]["copies"] if y in per else 0) for y in annotated),
                         "status": repeat_status(d["copies"], d["private_copies"], oth, args.repeat_min_copies,
                                                 args.repeat_fold)})
    order = [k for k, _ in REPEAT_STATUS] + [""]
    rows.sort(key=lambda r: (names.index(r["genome"]), order.index(r["status"]), -r["private_bp"], r["family"]))
    if rows:
        with open(os.path.join(udir, "repeat_families.tsv"), "w") as f:
            f.write("genome\tfamily\tclass\tcopies\tbp\tprivate_copies\tprivate_bp\tnovel_bp\tstatus\t%s\n"
                    % "\t".join("copies_" + y for y in annotated))
            for r in rows:
                f.write("%s\t%s\t%s\t%d\t%d\t%d\t%d\t%d\t%s\t%s\n" % (
                    r["genome"], r["family"], r["class"], r["copies"], r["bp"], r["private_copies"], r["private_bp"],
                    r["novel_bp"], r["status"], "\t".join(str(r["copies_by_genome"][y]) for y in annotated)))
    res["families"] = [r for r in rows if r["status"]][:300]
    res["counts"] = dict((x, dict(Counter(r["status"] for r in rows if r["genome"] == x and r["status"])))
                         for x in annotated)
    res["annotated"] = annotated
    if not getattr(args, "no_denovo_repeats", False):
        for x in names:
            d = denovo_repeats(x, novel[x], gby, [y for y in names if y != x], udir, cache, args, threads,
                               rep_copies.get(x))
            if d is not None:
                res["denovo"][x] = d
    return res


class UnionFind(object):
    def __init__(self):
        self.p = {}

    def find(self, x):
        root = x
        while self.p.setdefault(root, root) != root:
            root = self.p[root]
        while x != root:
            self.p[x], x = root, self.p[x]
        return root

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[ra] = rb


DENOVO_OPTS = "-N 100 -p 0.05 -f 5000"


def denovo_repeats(x, nov, gby, others, udir, cache, args, threads, annot):
    """Repeat families of the novel sequence of genome x (no similar sequence
    in the other genomes): self-alignment of the novel segments (minimap2
    engine of nucmer), copies linked by the alignments (union-find), then the
    copies of each family counted in the other genomes (nucmer --maxmatch)"""
    segs = sorted(((s, a, b) for s, L in nov.items() for a, b in L if b - a + 1 >= max(100, args.denovo_min_len)),
                  key=lambda t: -(t[2] - t[1]))
    keep, tot = [], 0
    for t in segs:
        if tot + t[2] - t[1] + 1 > args.denovo_max_bp:
            break
        keep.append(t)
        tot += t[2] - t[1] + 1
    if len(keep) < 2:
        return {"segments": len(keep), "bp": tot, "families": [], "n_families": 0, "n_specific": 0, "copies_bp": 0}
    if len(keep) < len(segs):
        log("unique: %s: de novo repeats on the %d longest novel segments (%s of %s, --denovo-max-bp)"
            % (x, len(keep), fmt_bp(tot), fmt_bp(sum(t[2] - t[1] + 1 for t in segs))))
    ddir = os.path.join(cache, "denovo")
    os.makedirs(ddir, exist_ok=True)
    regions = defaultdict(list)
    for k, (s, a, b) in enumerate(keep):
        regions[s].append((a, b, k))
    seqs = dict((k, v.upper()) for k, v in extract_regions(gby[x]["path"], regions).items())
    recs = [("S%d" % k, seqs[k]) for k in range(len(keep)) if k in seqs]
    text = "".join(">%s\n%s\n" % r for r in recs)
    h = hashlib.md5((text + DENOVO_OPTS).encode()).hexdigest()[:16]
    prefix = os.path.join(ddir, "%s.%s" % (x, h))
    segf = prefix + ".segments.fa"
    if not os.path.isfile(prefix + ".delta"):
        with open(segf, "w") as f:
            f.write(text)
        log("unique: %s: self-alignment of %d novel segments (%s)" % (x, len(recs), fmt_bp(tot)))
        if not nucmer_mm2(segf, segf, prefix, threads, DENOVO_OPTS):
            log("warning: %s: de novo repeats skipped (nucmer --aligner minimap2 failed, see %s.log)" % (x, prefix))
            return None
    alns = parse_delta(prefix + ".delta")
    ivs = defaultdict(list)
    links = []
    for z in alns:
        if z.r == z.q and z.strand == "+" and abs(z.rs - z.qs) < 10 and abs(z.re - z.qe) < 10:
            continue                      # a segment aligned to itself
        if z.idy < args.denovo_min_idy or min(z.re - z.rs, z.qe - z.qs) + 1 < args.denovo_min_len:
            continue
        ivs[z.r].append((z.rs, z.re))
        ivs[z.q].append((z.qs, z.qe))
        links.append((z.r, z.rs, z.re, z.q, z.qs, z.qe, z.idy))
    copies = {}
    for s, L in ivs.items():
        merged = merge_intervals([(s, a, b) for a, b in L])[s]
        copies[s] = ([a for a, _ in merged], merged)

    def copy_of(s, a, b):
        starts, L = copies[s]
        i = max(0, bisect.bisect_right(starts, (a + b) // 2) - 1)
        return (s, L[i][0], L[i][1])
    uf = UnionFind()
    idys = defaultdict(list)
    for r, rs, re_, q, qs, qe, idy in links:
        c1, c2 = copy_of(r, rs, re_), copy_of(q, qs, qe)
        uf.union(c1, c2)
        idys[c1].append(idy)
    comps = defaultdict(list)
    for s, (_, L) in copies.items():
        for a, b in L:
            comps[uf.find((s, a, b))].append((s, a, b))
    segpos = dict(("S%d" % k, t) for k, t in enumerate(keep))
    segseq = dict(recs)
    fams = []
    for members in comps.values():
        if len(members) < args.repeat_min_copies:
            continue
        rep = max(members, key=lambda m: m[2] - m[1])
        loci = []
        for s, a, b in members:
            gs, ga, _ = segpos[s]
            loci.append((gs, ga + a - 1, ga + b - 1))
        ids = [v for m in members for v in idys.get(m, [])]
        fams.append({"copies": len(members), "bp": sum(b - a + 1 for _, a, b in members),
                     "rep_len": rep[2] - rep[1] + 1, "rep": segseq[rep[0]][rep[1] - 1:rep[2]],
                     "identity": round(sum(ids) / len(ids), 2) if ids else None, "loci": sorted(loci)})
    fams.sort(key=lambda d: -d["bp"])
    for k, d in enumerate(fams):
        d["id"] = "%s_dnrep%d" % (x, k + 1)
    if annot:
        ai = IntervalIndex([(c[0], c[1], c[2], k) for k, c in enumerate(annot)])
        for d in fams:
            cnt = Counter()
            for s, a, b in d["loci"]:
                for k in ai.hits(s, a, b, 0.5):
                    cnt[annot[k][4]] += 1
            d["annotated_as"] = cnt.most_common(1)[0][0] if cnt else ""
    # copies of each family in the other genomes
    if fams and others:
        reps = os.path.join(ddir, "%s.%s.reps.fa" % (x, h))
        write_fasta(reps, [(d["id"], d["rep"]) for d in fams])
        nucmer = find_tool("nucmer")
        rl = dict((d["id"], d["rep_len"]) for d in fams)
        for y in others:
            yp = plain_genome(gby[y], cache)
            vp = os.path.join(ddir, "%s.%s.vs.%s" % (x, h, y))
            stamp = file_stamp(yp)
            if not (os.path.isfile(vp + ".delta") and read_json(vp + ".stamp.json") == stamp):
                with open(vp + ".log", "w") as fo:
                    r = subprocess.run([nucmer, "--maxmatch", "-l", "20", "-c", "65", "-t", str(threads), "-p", vp,
                                        reps, yp], stdout=fo, stderr=subprocess.STDOUT)
                if r.returncode != 0:
                    log("warning: copies of the de novo repeats of %s in %s not counted (see %s.log)" % (x, y, vp))
                    continue
                write_json(vp + ".stamp.json", stamp)
            loci = defaultdict(set)
            for z in parse_delta(vp + ".delta"):
                if z.re - z.rs + 1 >= 0.5 * rl.get(z.r, 1e18) and z.idy >= args.denovo_min_idy:
                    loci[z.r].add((z.q, z.qs // 1000))
            for d in fams:
                d.setdefault("copies_in", {})[y] = len(loci.get(d["id"], ()))
    for d in fams:
        d["status"] = "specific" if all(v == 0 for v in d.get("copies_in", {}).values()) else "copies_elsewhere"
    with open(os.path.join(udir, x + ".denovo_repeats.tsv"), "w") as f:
        f.write("family\tcopies\tbp\trep_len\tmean_identity\tstatus\t%sannotated_as\n"
                % "".join("copies_in_%s\t" % y for y in others))
        for d in fams:
            f.write("%s\t%d\t%d\t%d\t%s\t%s\t%s%s\n" % (d["id"], d["copies"], d["bp"], d["rep_len"],
                                                       d["identity"] if d["identity"] is not None else "", d["status"],
                                                       "".join("%s\t" % d.get("copies_in", {}).get(y, "")
                                                               for y in others), d.get("annotated_as", "")))
    write_fasta(os.path.join(udir, x + ".denovo_repeats.fa"), [(d["id"], d["rep"]) for d in fams])
    with open(os.path.join(udir, x + ".denovo_repeats.bed"), "w") as f:
        for d in fams:
            for s, a, b in d["loci"]:
                f.write("%s\t%d\t%d\t%s\n" % (s, a - 1, b, d["id"]))
    log("unique: %s: %d de novo repeat families in the novel sequence (%d specific)"
        % (x, len(fams), sum(1 for d in fams if d["status"] == "specific")))
    return {"segments": len(keep), "bp": tot,
            "families": [dict((k, v) for k, v in d.items() if k not in ("rep", "loci")) for d in fams[:100]],
            "n_families": len(fams), "n_specific": sum(1 for d in fams if d["status"] == "specific"),
            "copies_bp": sum(d["bp"] for d in fams)}


# figures of mumsyn unique
def wrap_legend(svg, x, y, items, width, size=11):
    """legend on as many lines as needed; returns the y of the last line"""
    cx = x
    for color, lab in items:
        w = 17 + text_w(lab, size) + 16
        if cx > x and cx + w - 16 > x + width:
            cx, y = x, y + 18
        svg.add('<rect x="%.1f" y="%.1f" width="12" height="12" rx="3" fill="%s"/>' % (cx, y - 10, color))
        svg.text(cx + 17, y, lab, size=size, color=INK2)
        cx += w
    return y


def plot_stacked_bars(path, title, subtitle, rows, cats, colors, fmt_total=None, right=None):
    """Horizontal 100% stacked bars: rows [(label, {cat: value})], legend
    above, percentages in the wide segments, total (or right(vals)) at the
    right"""
    lab = max([text_w(r[0], 12) for r in rows] + [40]) + 24
    left, bw = int(lab + 20), 560
    rtext = [right(v) if right else (fmt_total(sum(v.values())) if fmt_total else "n = %d" % sum(v.values()))
             for _, v in rows]
    W = left + bw + 30 + int(max(text_w(t, 11) for t in rtext))
    W = max(W, int(text_w(subtitle, 11)) + 40)
    probe = SVG(W, 100, title)
    ly = wrap_legend(probe, 20, 72, [(c, nm) for c, (_, nm) in zip(colors, cats)], W - 40)
    top, row = ly + 22, 30
    H = top + row * len(rows) + 16
    svg = SVG(W, H, title)
    svg.text(20, 26, title, size=16, color=INK, weight="600")
    svg.text(20, 46, subtitle, size=11, color=MUTED)
    wrap_legend(svg, 20, 72, [(c, nm) for c, (_, nm) in zip(colors, cats)], W - 40)
    for k, (label, vals) in enumerate(rows):
        y = top + k * row
        svg.text(left - 10, y + 15, label, size=12, anchor="end", color=INK2)
        tot = float(sum(vals.get(c, 0) for c, _ in cats))
        x = float(left)
        cid = "sb%d_%s" % (k, re.sub(r"\W", "", os.path.basename(path)))
        svg.add('<clipPath id="%s"><rect x="%d" y="%d" width="%d" height="20" rx="4"/></clipPath><g clip-path="url(#%s)">'
                % (cid, left, y, bw, cid))
        for (code, nm), col in zip(cats, colors):
            v = vals.get(code, 0)
            if not tot or not v:
                continue
            w = bw * v / tot
            pct = 100.0 * v / tot
            svg.add('<rect x="%.1f" y="%d" width="%.1f" height="20" fill="%s" stroke="%s" stroke-width="2">'
                    '<title>%s, %s: %s (%.1f%%)</title></rect>'
                    % (x, y, max(0.5, w), col, SURFACE, esc(label), esc(nm), fmt_total(v) if fmt_total else v, pct))
            ptxt = "%.0f%%" % pct if pct >= 1 else "%.1f%%" % pct
            if w >= text_w(ptxt, 11) + 10:
                svg.text(x + w / 2.0, y + 14.5, ptxt, size=11, anchor="middle", color=ink_on(col))
            x += w
        svg.add("</g>")
        svg.text(left + bw + 10, y + 15, rtext[k], size=11, color=MUTED)
    svg.save(path)


def plot_unique_map(path, u, state, max_genomes=8, max_chroms=12):
    """Chromosomes of each genome with the private regions (novel or with
    similar sequence elsewhere) and the genome-specific genes"""
    gby = dict((g["name"], g) for g in state["genomes"])
    names = list(u["genomes"])[:max_genomes]
    tracks = []
    for x in names:
        lens = sorted((gby[x].get("lens") or {}).items(), key=lambda kv: -kv[1])[:max_chroms]
        tracks.append((x, lens))
    maxlen = max([l for _, L in tracks for _, l in L] or [1])
    lab = max([text_w(c, 11) for _, L in tracks for c, _ in L] + [60]) + 20
    left, bw, ch = int(lab + 20), 640, 16
    title = "Genome-specific sequence along the chromosomes"
    sub = "private regions >= %s (no orthologous alignment with any other genome); triangles: genome-specific genes" \
        % fmt_bp(u["min_len"])
    W = max(left + bw + 40, int(text_w(sub, 11)) + 40)
    H = 98 + sum(26 + len(L) * (ch + 8) for _, L in tracks) + 10
    svg = SVG(W, H, title)
    svg.text(20, 26, title, size=16, color=INK, weight="600")
    svg.text(20, 46, sub, size=11, color=MUTED)
    legend(svg, 20, 72, [(SERIES[1], "mostly novel (no similar sequence elsewhere)"),
                         (COMPOSITION_COLORS[2], "mostly similar sequence elsewhere"), (INK, "genome-specific gene")],
           size=11)
    y = 98
    sx = bw / float(maxlen)
    for x, L in tracks:
        svg.text(20, y + 12, x, size=13, color=INK, weight="600")
        y += 22
        priv = defaultdict(list)
        bed = os.path.join(u["dir"], x + ".private.bed")
        if os.path.isfile(bed):
            with open(bed) as f:
                for line in f:
                    if line.startswith("#"):
                        continue
                    t = line.rstrip("\n").split("\t")
                    priv[t[0]].append((int(t[1]) + 1, int(t[2]), float(t[4])))
        genes = defaultdict(list)
        for g in (u.get("genes") or {}).get("positions", {}).get(x, []):
            if g[-1] == "specific":
                genes[g[0]].append((g[1] + g[2]) // 2)
        for c, l in L:
            svg.text(left - 8, y + 12, c, size=11, anchor="end", color=INK2)
            svg.add('<rect x="%d" y="%d" width="%.1f" height="%d" rx="4" fill="%s"><title>%s %s</title></rect>'
                    % (left, y, max(2.0, l * sx), ch, GRID, esc(c), fmt_bp(l)))
            for a, b, nf in priv.get(c, ()):
                col = SERIES[1] if nf >= 0.5 else COMPOSITION_COLORS[2]
                svg.add('<rect x="%.1f" y="%d" width="%.2f" height="%d" fill="%s"><title>%s:%d-%d (%s, novel %.0f%%)'
                        '</title></rect>' % (left + (a - 1) * sx, y, max(1.0, (b - a + 1) * sx), ch, col, esc(c), a, b,
                                             fmt_bp(b - a + 1), 100 * nf))
            for p in genes.get(c, ()):
                svg.add('<path d="M%.1f %dl-4 -7h8z" fill="%s"/>' % (left + p * sx, y - 1, INK))
            y += ch + 8
        y += 4
    svg.save(path)


def plot_repeat_heatmap(path, u, max_rows=30):
    """Copies of the genome-specific / expanded repeat families in every genome"""
    rp = u.get("repeats") or {}
    names = list(u["genomes"])
    st_en = {"specific": "specific to", "expanded": "expanded in", "private_insertions": "new insertions in"}
    rows = []
    for r in rp.get("families", []):
        rows.append(("%s (%s)" % (r["family"], r["class"]), "%s %s" % (st_en.get(r["status"], r["status"]), r["genome"]),
                     r["genome"], dict((y, r["copies_by_genome"].get(y)) for y in names)))
    for x, d in (rp.get("denovo") or {}).items():
        for f in d.get("families", []):
            if f["status"] != "specific":
                continue
            cp = dict((y, f.get("copies_in", {}).get(y)) for y in names)
            cp[x] = f["copies"]
            rows.append(("%s (de novo, %s)" % (f["id"], fmt_bp(f["rep_len"])), "specific to %s%s"
                         % (x, ", annotated %s" % f["annotated_as"] if f.get("annotated_as") else ""), x, cp))
    rows = rows[:max_rows]
    if not rows:
        return False
    vals = [v for _, _, _, cp in rows for v in cp.values() if v]
    lo, hi = math.log1p(min(vals or [1])), math.log1p(max(vals or [1]))
    lab = max(text_w(r[0], 11) for r in rows) + 30
    cw, rh = max(46, max(text_w(y, 11) for y in names) + 14), 22
    left = int(lab + 20)
    right = max(text_w(r[1], 11) for r in rows) + 30
    W = int(left + cw * len(names) + right)
    title = "Repeat families specific to a genome or expanded"
    sub = "copies per genome; outlined: where the family is specific or expanded"
    W = max(W, int(text_w(sub, 11)) + 40)
    top = 84
    H = top + rh * len(rows) + 20
    svg = SVG(W, H, title)
    svg.text(20, 26, title, size=16, color=INK, weight="600")
    svg.text(20, 46, sub, size=11, color=MUTED)
    for j, y in enumerate(names):
        svg.text(left + cw * j + cw / 2.0, top - 8, y, size=11, anchor="middle", color=INK2)
    for i, (label, status, focus, cp) in enumerate(rows):
        yy = top + rh * i
        svg.text(left - 10, yy + 15, label, size=11, anchor="end", color=INK2)
        for j, y in enumerate(names):
            v = cp.get(y)
            x0 = left + cw * j
            if v is None:
                svg.add('<rect x="%d" y="%d" width="%d" height="%d" rx="3" fill="none" stroke="%s"/>'
                        % (x0 + 2, yy + 2, cw - 4, rh - 4, GRID))
                svg.text(x0 + cw / 2.0, yy + 15, "n/a", size=10, anchor="middle", color=MUTED)
                continue
            if v:
                t = (math.log1p(v) - lo) / (hi - lo) if hi > lo else 1.0
                col = SEQ_RAMP[min(len(SEQ_RAMP) - 1, 2 + int(round(t * (len(SEQ_RAMP) - 3))))]
            else:
                col = SURFACE
            svg.add('<rect x="%d" y="%d" width="%d" height="%d" rx="3" fill="%s" stroke="%s" stroke-width="%s">'
                    '<title>%s in %s: %d copies</title></rect>'
                    % (x0 + 2, yy + 2, cw - 4, rh - 4, col, INK if y == focus else GRID, "2" if y == focus else "1",
                       esc(label), esc(y), v))
            svg.text(x0 + cw / 2.0, yy + 15, str(v), size=11, anchor="middle", color=ink_on(col) if v else MUTED)
        svg.text(left + cw * len(names) + 12, yy + 15, status, size=11, color=INK2)
    svg.save(path)
    return True


def unique_figures(out, u, state, emit):
    pdir = os.path.join(out, "plots")
    u["dir"] = os.path.join(out, "unique")
    rows = [(c["genome"], dict((k, c[k]) for k, _, _ in COMPOSITION)) for c in u["composition"]]
    p = os.path.join(pdir, "unique_composition.svg")
    plot_stacked_bars(p, "Shared and genome-specific sequence",
                      "assembled bases (gaps excluded): aligned with all, some or none of the other genomes%s"
                      % ("" if u.get("homology_search", True) else "; no search for similar sequence (minimap2 engine)"),
                      rows, [(k, nm) for k, nm, _ in COMPOSITION], COMPOSITION_COLORS, fmt_total=fmt_bp,
                      right=lambda v: "%s, novel %s" % (fmt_bp(sum(v.values())), fmt_bp(v["novel"])))
    emit(p, "unique_composition", "Shared and genome-specific sequence")
    gn = u.get("genes")
    if gn:
        rows = [(x, gn["by_genome"].get(x, {})) for x in gn["annotated"]]
        p = os.path.join(pdir, "unique_genes.svg")
        plot_stacked_bars(p, "Shared and genome-specific genes",
                          "annotated genes by their presence in the other genomes%s"
                          % ("" if gn["protein_check"] else " (no protein-level check: miniprot not used)"),
                          rows, [(k, nm) for k, nm, _ in GENE_CLASSES], GENE_COLORS,
                          right=lambda v: "%d genes, %d specific" % (sum(v.values()), v.get("specific", 0)))
        emit(p, "unique_genes", "Shared and genome-specific genes")
    p = os.path.join(pdir, "unique_map.svg")
    plot_unique_map(p, u, state)
    emit(p, "unique_map", "Genome-specific sequence along the chromosomes")
    p = os.path.join(pdir, "unique_repeats.svg")
    if plot_repeat_heatmap(p, u):
        emit(p, "unique_repeats", "Repeat families specific to a genome or expanded")
    elif os.path.isfile(p):
        os.remove(p)


def unique_report_html(u, figs):
    fig = dict((fg["kind"], f) for f, fg in figs)
    comp = "".join(
        "<tr><td>%s</td><td class=num>%s</td><td class=num>%s</td>%s<td class=num>%d / %d</td></tr>"
        % (esc(c["genome"]), fmt_bp(c["assembled"]), fmt_bp(c["gaps"]),
           "".join("<td class=num>%s（%.1f%%）</td>" % (fmt_bp(c[k]), 100.0 * c[k] / max(1, c["assembled"]))
                   for k, _, _ in COMPOSITION), c["private_regions"], c["novel_regions"])
        for c in u["composition"])
    h = ["<h2>独有序列：新基因与重复序列</h2>",
         "<p class=sub>根据两两比对把每个基因组的碱基（不含 N 缺口）分为四类：%s。独有区段（与任何其他基因组都没有直系比对、≥ %s）"
         "见 <code>unique/基因组.private.bed</code>（最后一列是其中 novel 的比例）。%s</p>"
         % ("；".join("<b>%s</b> %s" % (nm, zh) for _, nm, zh in COMPOSITION), fmt_bp(u["min_len"]),
            "独有区段在其他基因组中的相似序列用 nucmer 的 minimap2 引擎（保留高频 minimizer）另外搜索过。"
            if u.get("homology_search", True) else
            "<b>没有另外搜索独有区段的相似序列</b>（minimap2 引擎不可用），novel 只是两两比对中完全没有比对上的序列，可能包含重复序列拷贝。"),
         fig.get("unique_composition", ""),
         "<table><tr><th>基因组</th><th class=num>组装长度</th><th class=num>N 缺口</th>%s"
         "<th class=num>独有区段 / novel 区段数</th></tr>%s</table>"
         % ("".join("<th class=num>%s</th>" % esc(nm) for _, nm, _ in COMPOSITION), comp),
         fig.get("unique_map", "")]
    gn = u.get("genes")
    if gn:
        rows = "".join("<tr><td>%s</td><td class=num>%d</td>%s</tr>" % (
            esc(x), gn["n"][x], "".join("<td class=num>%d</td>" % gn["by_genome"][x].get(k, 0)
                                        for k, _, _ in GENE_CLASSES)) for x in gn["annotated"])
        h.append("<h3>独有基因</h3>%s<table><tr><th>基因组</th><th class=num>基因数</th>%s</tr>%s</table>"
                 % (fig.get("unique_genes", ""), "".join("<th class=num>%s</th>" % esc(nm) for _, nm, _ in GENE_CLASSES),
                    rows))
        h.append("<p class=sub>类别：%s。<br>每个基因在每个其他基因组中的状态：%s。判断用代表转录本（CDS 最长）的 CDS（非编码基因用外显子）："
                 "被比对覆盖 ≥ %.0f%% 为有同源序列，&lt; %.0f%% 为缺失，介于两者之间为部分。%s</p>"
                 % ("；".join("<b>%s</b>：%s" % (nm, zh) for _, nm, zh in GENE_CLASSES),
                    "；".join("<b>%s</b> %s" % (c, zh) for c, zh in GENE_STATUS), 100 * u.get("present_cov", 0.5),
                    100 * u.get("absent_cov", 0.2),
                    ("缺失的编码基因用 miniprot（<code>%s</code>）在其他基因组中找同源蛋白（蛋白覆盖 ≥ %.0f%%、正得分位点 ≥ %.0f%%）。"
                     % (esc(gn["miniprot"]), 100 * u.get("homology_min_cov", 0.5), 100 * u.get("homology_min_pos", 0.4)))
                    if gn["protein_check"] else
                    "<b>没有做蛋白水平的确认</b>（没有使用 miniprot），genome-specific 中可能包含高度分化的同源基因。"))
        top = []
        names = dict((k, nm) for k, nm, _ in GENE_CLASSES)
        for x in gn["annotated"]:
            for d in gn["top"].get(x, [])[:15]:
                top.append("<tr><td>%s</td><td>%s</td><td>%s</td><td class=path>%s</td><td class=num>%s</td>"
                           "<td class=num>%.0f%%</td><td>%s</td></tr>"
                           % (esc(x), esc(d["gene"]), esc(names[d["class"]]), esc(d["loc"]), d["aa"] or "-",
                              100 * d["repeat_frac"],
                              esc(" ".join("%s:%s" % (y, c) for y, c in sorted(d["status"].items())))))
        if top:
            h.append("<table><tr><th>基因组</th><th>基因</th><th>类别</th><th>位置</th><th class=num>蛋白 (aa)</th>"
                     "<th class=num>与重复重叠</th><th>各基因组中的状态</th></tr>%s</table>"
                     "<p class=sub>每个基因组最多列出 15 个；全部见 <code>unique/genes.tsv</code>、<code>unique/gene_pav.tsv</code>、"
                     "<code>unique/基因组.specific_genes.gff3</code> 和 <code>.faa</code>。与重复序列大量重叠的基因可能来自转座子。</p>"
                     % "".join(top))
    rp = u.get("repeats") or {}
    if rp.get("genomes"):
        rows = []
        for x in u["genomes"]:
            st = rp["genomes"].get(x, {})
            if "repeat_bp" not in st:
                rows.append("<tr><td>%s</td><td colspan=4>没有重复注释，基因组也没有软屏蔽</td></tr>" % esc(x))
                continue
            rows.append("<tr><td>%s</td><td>%s</td><td class=num>%s</td><td class=num>%s</td><td class=num>%s</td></tr>"
                        % (esc(x), {"annotation": "注释", "softmask": "软屏蔽（小写）"}.get(st["source"], st["source"]),
                           fmt_bp(st["repeat_bp"]), fmt_bp(st["private_repeat_bp"]), fmt_bp(st["novel_repeat_bp"])))
        h.append("<h3>独有重复序列</h3><table><tr><th>基因组</th><th>重复序列来源</th><th class=num>重复序列</th>"
                 "<th class=num>位于独有区段</th><th class=num>位于 novel 序列</th></tr>%s</table>" % "".join(rows))
        h.append(fig.get("unique_repeats", ""))
        fams = rp.get("families") or []
        if fams:
            st_zh = dict(REPEAT_STATUS)
            h.append("<table><tr><th>基因组</th><th>家族</th><th>类型</th><th>判断</th><th class=num>拷贝</th>"
                     "<th class=num>独有拷贝</th><th class=num>位于独有区段</th><th>各基因组拷贝数</th></tr>%s</table>"
                     % "".join("<tr><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td class=num>%d</td><td class=num>%d</td>"
                               "<td class=num>%s</td><td>%s</td></tr>"
                               % (esc(r["genome"]), esc(r["family"]), esc(r["class"]), st_zh.get(r["status"], r["status"]),
                                  r["copies"], r["private_copies"], fmt_bp(r["private_bp"]),
                                  esc(" ".join("%s:%d" % (y, r["copies_by_genome"][y]) for y in rp["annotated"])))
                               for r in fams[:40]))
        if rp.get("annotated"):
            h.append("<p class=sub>按注释中的家族名统计（%s）。只在该基因组中有拷贝（≥ %d 个）= 只在该基因组中；拷贝数多于其他基因组，"
                     "且独有拷贝 ≥ %d 个或拷贝数 ≥ 其他基因组最多者的 %g 倍 = 扩张；独有拷贝 ≥ %d 个但拷贝数不多于其他基因组 = 有独有插入。"
                     "独有拷贝：长度的 ≥ %.0f%% 位于独有区段（该基因组特有的插入）。全部见 <code>unique/repeat_families.tsv</code> 和 "
                     "<code>unique/基因组.repeat_copies.tsv</code>。</p>"
                     % ("、".join(esc(x) for x in rp["annotated"]), u.get("min_copies", 3), u.get("min_copies", 3),
                        u.get("fold", 2.0), u.get("min_copies", 3), 100 * u.get("private_frac", 0.8)))
    dn = rp.get("denovo") or {}
    if dn:
        rows = []
        for x, d in dn.items():
            for f in d.get("families", [])[:10]:
                rows.append("<tr><td>%s</td><td>%s</td><td class=num>%d</td><td class=num>%s</td><td class=num>%s</td>"
                            "<td class=num>%s</td><td>%s</td><td>%s</td><td>%s</td></tr>"
                            % (esc(x), esc(f["id"]), f["copies"], fmt_bp(f["bp"]), fmt_bp(f["rep_len"]),
                               "%.1f%%" % f["identity"] if f.get("identity") is not None else "-",
                               "只在该基因组中" if f["status"] == "specific" else "其他基因组中也有拷贝",
                               esc(" ".join("%s:%d" % kv for kv in sorted(f.get("copies_in", {}).items()))),
                               esc(f.get("annotated_as", ""))))
        h.append("<h3>从头发现的独有重复家族</h3><p class=sub>在 novel 序列（其他基因组中没有相似序列）内部做自比对（nucmer 的 minimap2 "
                 "引擎），相互比对上（≥ %d bp、identity ≥ %g%%）的片段归为一个家族，列出 ≥ %d 个拷贝的家族；再用 nucmer --maxmatch "
                 "统计每个家族的代表序列在其他基因组中的拷贝数（覆盖代表序列 ≥ 50%%）。%s。</p>%s"
                 % (u.get("denovo_min_len", 100), u.get("denovo_min_idy", 80), u.get("min_copies", 3),
                    "；".join("%s：%d 个家族（%d 个只在该基因组中）" % (esc(x), d.get("n_families", 0), d.get("n_specific", 0))
                             for x, d in dn.items()),
                    ("<table><tr><th>基因组</th><th>家族</th><th class=num>拷贝</th><th class=num>总长</th>"
                     "<th class=num>代表序列</th><th class=num>拷贝间 identity</th><th>判断</th><th>其他基因组中的拷贝</th>"
                     "<th>注释中的家族</th></tr>%s</table><p class=sub>全部见 <code>unique/基因组.denovo_repeats.tsv</code>、"
                     "<code>.fa</code> 和 <code>.bed</code>。</p>" % "".join(rows)) if rows else ""))
    return "".join(h)


# ---------------------------------------------------------------------------
# Newick parsing, rooting and drawing
# ---------------------------------------------------------------------------
class TNode(object):
    __slots__ = ("name", "length", "support", "children", "parent", "age", "hpd", "theta")

    def __init__(self):
        self.name, self.length, self.support, self.children, self.parent = "", 0.0, "", [], None
        self.age, self.hpd, self.theta = 0.0, None, None


def parse_newick(s):
    s = s.strip().rstrip(";")
    i = 0

    def label():
        nonlocal i
        if i < len(s) and s[i] == "'":
            j = s.index("'", i + 1)
            t = s[i + 1:j]
            i = j + 1
            return t
        j = i
        while j < len(s) and s[j] not in ",():;":
            j += 1
        t = s[i:j]
        i = j
        return t.strip()

    def skip():
        nonlocal i
        while i < len(s) and s[i] in " \t\r\n":
            i += 1

    def node():
        nonlocal i
        n = TNode()
        skip()
        if i < len(s) and s[i] == "(":
            i += 1
            while True:
                c = node()
                c.parent = n
                n.children.append(c)
                skip()
                if s[i] == ",":
                    i += 1
                    continue
                if s[i] == ")":
                    i += 1
                    break
            n.support = label()
        else:
            n.name = label()
        if i < len(s) and s[i] == ":":
            i += 1
            t = label()
            try:
                n.length = float(t)
            except ValueError:
                n.length = 0.0
        return n
    return node()


def reroot(root, outgroup=None):
    """Root at the middle of the branch of the outgroup, or at the midpoint
    of the longest tip to tip path. Supports stay on their branches."""
    # undirected graph: edges with length and support (support of the split)
    nodes = []

    def collect(n):
        nodes.append(n)
        for c in n.children:
            collect(c)
    collect(root)
    adj = dict((id(n), []) for n in nodes)
    byid = dict((id(n), n) for n in nodes)
    for n in nodes:
        for c in n.children:
            adj[id(n)].append((id(c), c.length, c.support))
            adj[id(c)].append((id(n), c.length, c.support))
    leaves = [n for n in nodes if not n.children]

    def dists(src):
        d = {src: 0.0}
        prev = {src: None}
        stack = [src]
        while stack:
            u = stack.pop()
            for v, l, _ in adj[u]:
                if v not in d:
                    d[v] = d[u] + l
                    prev[v] = u
                    stack.append(v)
        return d, prev
    edge = None
    if outgroup:
        og = [n for n in leaves if n.name == outgroup]
        if og:
            u = id(og[0])
            v, l, sup = adj[u][0]
            edge = (u, v, l / 2.0, l, sup)
    if edge is None:
        d0, _ = dists(id(leaves[0]))
        a = max((n for n in leaves), key=lambda n: d0[id(n)])
        da, prev = dists(id(a))
        b = max((n for n in leaves), key=lambda n: da[id(n)])
        half = da[id(b)] / 2.0
        path = []
        x = id(b)
        while x is not None:
            path.append(x)
            x = prev[x]
        path.reverse()  # a ... b
        for k in range(len(path) - 1):
            u, v = path[k], path[k + 1]
            if da[v] >= half:
                l = da[v] - da[u]
                sup = [e[2] for e in adj[u] if e[0] == v][0]
                edge = (u, v, half - da[u], l, sup)
                break
    if edge is None:
        return root
    u, v, t, l, sup = edge
    new = TNode()

    def build(x, frm, length, support):
        n = TNode()
        src = byid[x]
        n.name = src.name
        n.length = length
        n.support = support
        for y, ly, sy in adj[x]:
            if y == frm:
                continue
            c = build(y, x, ly, sy)
            c.parent = n
            n.children.append(c)
        return n
    cu = build(u, v, t, sup)
    cv = build(v, u, l - t, "")
    for c in (cu, cv):
        c.parent = new
        new.children.append(c)
    return new


def plot_tree(path, newick, info):
    """Concatenation tree (IQ-TREE), phylogram"""
    root = reroot(parse_newick(newick), info.get("outgroup"))
    draw_tree(path, root, "Species tree (%d loci x %d bp, concatenation, IQ-TREE)" % (info["loci"], info["locus_len"]),
              "%s%s; rooted %s" % (("model " + info["model"]) if info.get("model") else "",
                                   (", UFBoot %d" % info["bootstrap"]) if info.get("bootstrap") else "",
                                   ("on " + info["outgroup"]) if info.get("outgroup") else "at midpoint"))


def nice_ticks(vmax, n=5):
    if vmax <= 0:
        return [0.0]
    target = vmax / n
    p10 = 10 ** math.floor(math.log10(target))
    step = next(m * p10 for m in (1, 2, 2.5, 5, 10) if m * p10 >= target)
    return [k * step for k in range(int(vmax / step + 1e-9) + 1)]


def draw_tree(path, root, title, subtitle, kind="phylogram", unit="substitutions/site", age_scale=1.0):
    """kind: phylogram (branch lengths), cladogram (topology, leaves aligned)
    or chronogram (node ages n.age, 95% HPD bars n.hpd)"""
    nodes = tree_nodes(root)
    leaves = [n for n in nodes if not n.children]
    pos = {}
    offset = 0.0
    if kind == "phylogram":
        def depth(n, x):
            n_x = x + (n.length if n.parent is not None else 0.0)
            pos[id(n)] = [n_x, 0.0]
            for c in n.children:
                depth(c, n_x)
        depth(root, 0.0)
    elif kind == "cladogram":
        h = {}

        def height(n):
            h[id(n)] = 0 if not n.children else 1 + max(height(c) for c in n.children)
            return h[id(n)]
        height(root)
        for n in nodes:
            pos[id(n)] = [float(h[id(root)] - h[id(n)]), 0.0]
    else:
        top = max([root.age] + [n.hpd[1] for n in nodes if n.hpd])
        offset = top - root.age
        for n in nodes:
            pos[id(n)] = [offset + root.age - n.age, 0.0]
    for k, lf in enumerate(leaves):
        pos[id(lf)][1] = k

    def ycoord(n):
        if n.children:
            ys = [ycoord(c) for c in n.children]
            pos[id(n)][1] = (min(ys) + max(ys)) / 2.0
        return pos[id(n)][1]
    ycoord(root)
    maxx = max(p[0] for p in pos.values()) or 1.0
    lab = max(text_w(lf.name, 13) for lf in leaves)
    left, top_y, row = 30, 76, 34
    pw = 640
    W = int(left + pw + lab + 40)
    H = int(top_y + row * max(1, len(leaves) - 1) + (96 if kind == "chronogram" else 80))
    sx = pw / maxx
    X = lambda v: left + v * sx
    Y = lambda k: top_y + k * row
    svg = SVG(W, H, title)
    svg.text(left, 28, title, size=16, color=INK, weight="600")
    svg.text(left, 48, subtitle, size=11, color=MUTED)
    if kind == "chronogram":
        for n in nodes:
            if n.children and n.hpd:
                x1, x2 = X(offset + root.age - n.hpd[1]), X(offset + root.age - n.hpd[0])
                svg.add('<rect x="%.1f" y="%.1f" width="%.1f" height="8" rx="4" fill="%s" fill-opacity="0.28">'
                        '<title>%s: tau %.4g, 95%% HPD %.4g - %.4g</title></rect>'
                        % (x1, Y(pos[id(n)][1]) - 4, max(2.0, x2 - x1), FORWARD,
                           esc(",".join(sorted(tree_leaves(n)))), n.age, n.hpd[0], n.hpd[1]))
    svg.add('<g stroke="%s" stroke-width="1.6" fill="none" stroke-linecap="round">' % INK2)

    def draw(n):
        x, y = pos[id(n)]
        if n.parent is not None:
            px = pos[id(n.parent)][0]
            svg.add('<path d="M%.1f %.1fH%.1f"/>' % (X(px), Y(y), X(x)))
        if n.children:
            ys = [pos[id(c)][1] for c in n.children]
            svg.add('<path d="M%.1f %.1fV%.1f"/>' % (X(x), Y(min(ys)), Y(max(ys))))
        for c in n.children:
            draw(c)
    draw(root)
    svg.add("</g>")
    for n in nodes:
        x, y = pos[id(n)]
        if not n.children:
            svg.add('<circle cx="%.1f" cy="%.1f" r="3.5" fill="%s"/>' % (X(x), Y(y), FORWARD))
            svg.text(X(x) + 9, Y(y) + 4.5, n.name, size=13, color=INK)
        elif n.parent is not None and n.support:
            svg.text(X(x) - 4, Y(y) - 6, n.support, size=10, anchor="end", color=MUTED)
    sy = H - 26
    if kind == "phylogram":
        target = maxx / 5.0 if maxx > 0 else 0.01
        p10 = 10 ** math.floor(math.log10(target))
        unit_len = next(m * p10 for m in (1, 2, 5, 10) if m * p10 >= target)
        svg.add('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1.5"/>'
                % (left, sy, left + unit_len * sx, sy, INK2))
        svg.text(left + unit_len * sx + 8, sy + 4, "%g %s" % (float("%.3g" % unit_len), unit), size=10, color=MUTED)
    elif kind == "chronogram":
        ay = sy - 18
        x0 = X(offset + root.age)
        svg.add('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1"/>'
                % (X(0), ay, x0, ay, AXIS))
        for t in nice_ticks((offset + root.age) * age_scale):
            xt = x0 - t / age_scale * sx
            if xt < X(0) - 0.5:
                continue
            svg.add('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1"/>'
                    % (xt, ay, xt, ay + 5, AXIS))
            svg.text(xt, ay + 17, "%g" % float("%.3g" % t), size=10, anchor="middle", color=MUTED)
        svg.text(x0, ay + 33, unit, size=10, anchor="end", color=MUTED)
    svg.save(path)


def bpp_plot_tree(bpp):
    """Tree of the BPP results (tree.json) with node ages and HPD"""
    root = parse_newick(bpp["newick"])
    a00 = bpp.get("A00")
    if not a00:
        return root, "cladogram"
    taus = dict((p["clade"], p) for p in a00["params"] if p["param"] == "tau")

    def age(n):
        n.age = 0.0 if not n.children else max(age(c) + c.length for c in n.children)
        return n.age
    age(root)
    for n in tree_nodes(root):
        cl = ",".join(sorted(tree_leaves(n)))
        if n.children and cl in taus:
            n.age = taus[cl]["mean"]
            n.hpd = taus[cl]["hpd"]
    return root, "chronogram"


# ---------------------------------------------------------------------------
# Plot step (also the end of run)
# ---------------------------------------------------------------------------
def load_state(out):
    p = os.path.join(out, "mumsyn.json")
    if not os.path.isfile(p):
        die("%s not found: run 'mumsyn run' first" % p)
    with open(p) as f:
        return json.load(f)


def parse_chroms_arg(items):
    res = {}
    for it in items or []:
        if "=" not in it:
            die("--chroms expects GENOME=chr1,chr2,... (got '%s')" % it)
        g, cs = it.split("=", 1)
        res[g] = [c for c in cs.split(",") if c]
    return res


def do_plot(args, state):
    out = args.out
    args.coords_only = set(tuple(p) for p in (state.get("run") or {}).get("coords_only") or [])
    genomes = dict((g["name"], g) for g in state["genomes"])
    order = args.order.split(",") if args.order else [g["name"] for g in state["genomes"]]
    for nm in order:
        if nm not in genomes:
            die("--order: unknown genome '%s' (%s)" % (nm, ", ".join(genomes)))
    args.chroms = parse_chroms_arg(args.chroms_list)
    pdir = os.path.join(out, "plots")
    os.makedirs(pdir, exist_ok=True)

    # Alignments, blocks and statistics of the pairs
    results = {}
    tracks_by = dict((nm, Track(genomes[nm], select_chroms(genomes[nm], args))) for nm in genomes)
    for pr in state["pairs"]:
        a, b = pr
        fd = pair_prefix(out, a, b) + ".filter.delta"
        if not os.path.isfile(fd):
            log("warning: no alignment for %s vs %s" % (a, b))
            continue
        alns = parse_delta(fd)
        la = sum(l for _, l in genomes[a]["seqs"])
        lb = sum(l for _, l in genomes[b]["seqs"])
        mg, mb = auto_block_params(la, lb)
        max_gap = args.block_gap if args.block_gap else mg
        min_block = args.min_block if args.min_block is not None else mb
        blocks = build_blocks(alns, max_gap, min_block, args.min_block_alns)
        sa, sb = set(tracks_by[a].chroms), set(tracks_by[b].chroms)
        disp_a = sum(genomes[a]["lens"][c] for c in sa)
        disp_b = sum(genomes[b]["lens"][c] for c in sb)
        al_bp = sum(x.rlen for x in alns)
        st = {
            "pair": [a, b], "n_alns": len(alns),
            "aligned_a": coverage(alns, lambda x: x.r, lambda x: x.rs, lambda x: x.re),
            "aligned_b": coverage(alns, lambda x: x.q, lambda x: x.qs, lambda x: x.qe),
            "identity": round(sum(x.idy * x.rlen for x in alns) / al_bp, 2) if al_bp else 0.0,
            "n_blocks": len(blocks),
            "block_cov_a": coverage(blocks, lambda x: x["r"], lambda x: x["rs"], lambda x: x["re"], sa),
            "block_cov_b": coverage(blocks, lambda x: x["q"], lambda x: x["qs"], lambda x: x["qe"], sb),
            "inverted_blocks": sum(1 for x in blocks if x["strand"] == "-"),
            "inverted_bp": sum(x["re"] - x["rs"] + 1 for x in blocks if x["strand"] == "-"),
            "len_a": la, "len_b": lb, "disp_a": disp_a, "disp_b": disp_b,
            "max_gap": max_gap, "min_block": min_block,
        }
        st["block_cov_a_pct"] = round(100.0 * st["block_cov_a"] / disp_a, 2) if disp_a else 0.0
        st["block_cov_b_pct"] = round(100.0 * st["block_cov_b"] / disp_b, 2) if disp_b else 0.0
        results["%s__%s" % (a, b)] = {"blocks": blocks, "stats": st, "alns": alns}
        _write_blocks(pair_prefix(out, a, b) + ".blocks.tsv", a, b, blocks)
        bps = block_breakpoints(blocks)
        write_breakpoints(pair_prefix(out, a, b) + ".breakpoints.tsv", bps, a, b)
        st["breakpoints_a"] = sum(1 for x in bps if x["on"] == "A")
        wd = sorted(x["width"] for x in bps if x["on"] == "A")
        st["breakpoint_width_median"] = percentile(wd, 0.5) if wd else None
        with open(pair_prefix(out, a, b) + ".coords.tsv", "w") as f:
            f.write("#%s_seq\tstart\tend\t%s_seq\tstart\tend\tstrand\tidentity\n" % (a, b))
            for x in alns:
                f.write("%s\t%d\t%d\t%s\t%d\t%d\t%s\t%.2f\n" % (x.r, x.rs, x.re, x.q, x.qs, x.qe, x.strand, x.idy))

    tracks = [tracks_by[nm] for nm in order]
    if args.orient == "auto" or args.reorder == "auto":
        auto_orient_order(tracks, results, args)
    figures = []
    conv = svg_converter() if args.formats != "svg" else None
    fmts = [f for f in args.formats.split(",") if f in ("png", "pdf")]

    def emit(svgp, kind, caption, more=None):
        files = {"svg": svgp}
        for f in fmts:
            o = convert_svg(svgp, f, conv)
            if o:
                files[f] = o
        files.update(more or {})
        figures.append({"kind": kind, "caption": caption, "files": files})

    if len(tracks) >= 2:
        kp = os.path.join(pdir, "karyotype.svg")
        nr = plot_karyotype(kp, tracks, results, args)
        emit(kp, "karyotype", "Karyotype: %s (%d synteny ribbons)" % (" / ".join(t.name for t in tracks), nr))
    names = order
    cov, idy = {}, {}
    for r in results.values():
        st = r["stats"]
        a, b = st["pair"]
        cov[(a, b)] = st["block_cov_a_pct"]
        cov[(b, a)] = st["block_cov_b_pct"]
        idy[(a, b)] = idy[(b, a)] = st["identity"]
    if len(names) >= 2 and results:
        mp = os.path.join(pdir, "matrix.svg")
        plot_matrix(mp, names, cov, idy)
        emit(mp, "matrix", "Syntenic coverage matrix")
    jd = export_jcvi(out, tracks, results)

    # Summary
    stats = [r["stats"] for r in results.values()]
    with open(os.path.join(out, "summary.tsv"), "w") as f:
        cols = ["pair", "n_alns", "aligned_a", "aligned_b", "identity", "n_blocks", "block_cov_a_pct",
                "block_cov_b_pct", "inverted_blocks", "inverted_bp", "max_gap", "min_block"]
        f.write("\t".join(["genome_a", "genome_b"] + cols[1:]) + "\n")
        for st in stats:
            f.write("\t".join([st["pair"][0], st["pair"][1]] + [str(st[c]) for c in cols[1:]]) + "\n")
    # BUSCO genes in the synteny blocks (mumsyn run --busco-lineage / mumsyn busco)
    busco = busco_synteny(out, state, results, order, args)
    if busco:
        bp = os.path.join(out, "plots", "busco_synteny.svg")
        plot_busco_pairs(bp, busco)
        emit(bp, "busco", "BUSCO genes in the synteny blocks (%s)" % busco["dataset"])
        bn = [g["genome"] for g in busco["genomes"]]
        if len(bn) >= 3:
            bc = {}
            sh = {}
            for p in busco["pairs"]:
                a, b = p["pair"]
                bc[(a, b)] = bc[(b, a)] = p["collinear_pct"]
                sh[(a, b)] = sh[(b, a)] = p["shared_single"]
            mp = os.path.join(out, "plots", "busco_matrix.svg")
            plot_matrix(mp, bn, bc, {}, title="Collinear BUSCOs (%)",
                        subtitle="BUSCOs single-copy in both genomes found in the same synteny block",
                        tip=lambda a, b, v: "%s - %s: %.1f%% of %d shared single-copy BUSCOs collinear"
                                            % (a, b, v, sh[(a, b)]))
            emit(mp, "busco_matrix", "Collinear BUSCO matrix")
    # genome-specific sequence, genes and repeats (mumsyn unique, --gff, --repeats)
    uniq = unique_analysis(out, state, results, order, args)
    if uniq:
        unique_figures(out, uniq, state, emit)
    # dot plots of the pairs (private regions along the axes), all-vs-all grid
    pipeline_dotplots(out, pdir, results, tracks_by, order, args, uniq, emit)
    # species tree (mumsyn run --loci / mumsyn tree)
    tree = _current_tree(out, state)
    if tree:
        pdir = os.path.join(out, "phylo")
        tm = tree.get("methods")
        if tm is None:  # results of an earlier version
            tm = {"concat": {"newick": tree["newick"]}} if tree.get("newick") else {}
        if "concat" in tm:
            tp = os.path.join(pdir, "species_tree.svg")
            plot_tree(tp, tm["concat"]["newick"], tree)
            emit(tp, "tree", "Concatenation + IQ-TREE: %d loci x %d bp" % (tree["loci"], tree["locus_len"]))
        if "cf" in tm:
            tp = os.path.join(pdir, "concordance", "concordance.svg")
            draw_tree(tp, reroot(parse_newick(tm["cf"]["newick"]), tree.get("outgroup")),
                      "Concordance factors on the concatenation tree",
                      "branch labels: UFBoot / gCF / sCF (%%), %s" % (("rooted on " + tree["outgroup"])
                                                                      if tree.get("outgroup") else "midpoint root"))
            emit(tp, "tree_cf", "Gene and site concordance factors (IQ-TREE)")
        if "astral" in tm:
            a = tm["astral"]
            tp = os.path.join(pdir, "astral", "astral.svg")
            root = parse_newick(a["newick"])
            if tree.get("outgroup") and tree["outgroup"] in tree_leaves(root):
                root = reroot(root, tree["outgroup"])
            draw_tree(tp, root, "Species tree (ASTRAL, %d gene trees)" % a["gene_trees"],
                      "branch labels: local posterior probability; %s; %d of %d gene trees with this topology"
                      % ("rooted on " + tree["outgroup"] if tree.get("outgroup") else "unrooted, drawn as given",
                         a["identical_gene_trees"], a["gene_trees"]), kind="cladogram")
            emit(tp, "tree_astral", "Gene trees + ASTRAL (multispecies coalescent, summary method)")
        if "bpp" in tm:
            b = tm["bpp"]
            tp = os.path.join(pdir, "bpp", "bpp_species_tree.svg")
            root, kind = bpp_plot_tree(b)
            a00 = b.get("A00") or {}
            scale, unit = 1.0, "tau (substitutions/site)"
            if a00.get("rate"):
                scale, unit = 1.0 / a00["rate"] / 1e6, "million years (rate %g /site/year)" % a00["rate"]
            draw_tree(tp, root, "Species tree (BPP, multispecies coalescent, %d loci)" % b["loci"],
                      "%s%s" % ("node labels: posterior probability (A01); " if "A01" in b["modes"] else "",
                                "bars: 95% HPD of the node ages (A00)" if kind == "chronogram" else "topology only"),
                      kind=kind, unit=unit, age_scale=scale)
            emit(tp, "tree_bpp", "BPP: %s" % " + ".join(b["modes"]))
    write_report(out, state, tracks, stats, figures, args, jd, conv, tree, busco, uniq)
    log("results in %s (report.html, summary.tsv, plots/, pairs/, jcvi/%s%s%s)"
        % (out, ", busco/" if busco else "", ", unique/" if uniq else "", ", phylo/" if tree else ""))


# ---------------------------------------------------------------------------
# HTML report (Chinese)
# ---------------------------------------------------------------------------
def busco_report_html(bs, figs):
    """BUSCO section of the report"""
    fig = dict((fg["kind"], f) for f, fg in figs)
    n = bs["n"]
    rows = []
    for g in bs["genomes"]:
        c = g["counts"]
        rows.append("<tr><td>%s</td><td class=num>%d</td><td class=num>%.1f%%</td><td class=num>%d / %d / %d / %d</td>"
                    "<td class=num>%d（%.1f%%）</td><td class=num>%d</td><td class=num>%d</td><td class=num>%d</td></tr>"
                    % (esc(g["genome"]), g["n"], 100.0 * g["complete"] / max(1, g["n"]), c["S"], c["D"], c["F"], c["M"],
                       g["in_blocks_any"], 100.0 * g["in_blocks_any"] / max(1, g["n"]), g["in_blocks_all"],
                       g["collinear_any"], g["collinear_all"]))
    prow = []
    for p in bs["pairs"]:
        c = p["cats"]
        prow.append("<tr><td>%s</td><td>%s</td><td class=num>%d</td><td class=num>%d（%.1f%%）</td><td class=num>%d</td>"
                    "<td class=num>%d</td><td class=num>%d</td><td class=num>%d</td><td class=num>%.1f%% / %.1f%%</td></tr>"
                    % (esc(p["pair"][0]), esc(p["pair"][1]), p["shared_single"], c["C"], p["collinear_pct"], c["R"], c["H"],
                       c["O"], p["dup_collinear"], 100.0 * p["complete_a_in_blocks"] / max(1, p["complete_a"]),
                       100.0 * p["complete_b_in_blocks"] / max(1, p["complete_b"])))
    cats = "；".join("<b>%s</b>：%s" % (nm, zh) for _, nm, zh in BUSCO_CATS)
    return ("<h2>BUSCO 核心基因与共线性</h2>"
            "<p class=sub>数据集 <b>%s</b>（n = %d 个 BUSCO）；%s。%d 个 BUSCO 在全部 %d 个基因组中均为完整单拷贝，"
            "其中 <b>%d</b> 个在每一对基因组之间都位于同一共线性块内（核心共线性基因，见 <code>busco/core_syntenic.tsv</code>）。</p>"
            "<table><tr><th>基因组</th><th class=num>n</th><th class=num>完整 C</th><th class=num>S / D / F / M</th>"
            "<th class=num>完整 BUSCO 位于共线性块内（任一配对）</th><th class=num>与所有配对基因组都在块内</th>"
            "<th class=num>至少与一个基因组共线</th><th class=num>与所有基因组共线</th></tr>%s</table>"
            "%s%s"
            "<table><tr><th>A</th><th>B</th><th class=num>两者均单拷贝</th><th class=num>共线</th><th class=num>位置不一致</th>"
            "<th class=num>仅一侧在块内</th><th class=num>都在块外</th><th class=num>多拷贝中共线</th>"
            "<th class=num>完整 BUSCO 在块内 A / B</th></tr>%s</table>"
            "<p class=sub>类别（两个基因组中均为完整单拷贝的 BUSCO）：%s。“共线”要求两个拷贝落在同一共线性块内，"
            "且 B 中的位置与按该块线性换算的位置相差不超过 max(20 kb, 块长 5%%)；基因至少 %.0f%% 的长度在块内才算在块内。</p>"
            % (esc(bs["dataset"] or bs.get("lineage") or "?"), n, esc(bs.get("version") or "BUSCO 结果由用户提供"),
               bs["single_all"], len(bs["genomes"]), bs["core"], "".join(rows), fig.get("busco", ""),
               fig.get("busco_matrix", ""), "".join(prow), cats, 100 * bs["min_overlap"]))


def tree_report_html(tree, figs):
    """Species tree section of the report: loci, the trees of every method,
    their distances, the BPP estimates"""
    al = tree["alignment"]
    tm = tree.get("methods")
    if tm is None:
        tm = {"concat": {"newick": tree["newick"], "cmd": tree.get("iqtree_cmd", ""), "model": tree.get("model", "")}}
    fig = dict((fg["kind"], f) for f, fg in figs)
    h = ["<h2>系统发生分析</h2>",
         "<table><tr><th>参考物种</th><th class=num>位点数 × 长度</th><th class=num>串联比对长度</th>"
         "<th class=num>变异位点</th><th class=num>简约信息位点</th><th class=num>缺口 (%%)</th></tr>"
         "<tr><td>%s</td><td class=num>%d × %d bp</td><td class=num>%d</td><td class=num>%d</td><td class=num>%d</td>"
         "<td class=num>%.2f</td></tr></table>"
         % (esc(tree["ref"]), tree["loci"], tree["locus_len"], al["length"], al["variable"],
            al["parsimony_informative"], al["gap_pct"]),
         "<p class=sub>随机种子 %s；%s；<code>%s</code></p>"
         % (tree["seed"], "每个位点单独 MAFFT 比对" + ("后串联" if tree["msa"] == "locus" else "")
            if tree["msa"] == "locus" else "位点串联后 MAFFT 比对", esc(tree["mafft_cmd"]))]
    rows = []
    if "complete" in al:
        h.append("<p class=sub>全部物种均为 A/C/G/T 的列数 %d，筛选模式 %s，同一序列上最小间距 %d bp。</p>" %
                 (al["complete"], "严格" if tree.get("strict_loci") else "常规", tree.get("locus_min_gap", 0)))
    order = [m for m in ("concat", "astral", "bpp") if m in tm]
    rf = tree.get("rf", {})
    desc = {"concat": (TREE_METHOD_ZH["concat"], "UFBoot (%)"), "astral": (TREE_METHOD_ZH["astral"], "局部后验概率"),
            "bpp": (TREE_METHOD_ZH["bpp"], "后验概率")}
    for m in order:
        r = tm[m]
        rows.append("<tr><td>%s</td><td>%s</td><td class=path>%s</td>%s</tr>"
                    % (esc(desc[m][0]), esc(desc[m][1]), esc(r["newick"]),
                       "".join("<td class=num>%s</td>" % ("-" if rf.get("%s|%s" % (m, b)) is None else rf["%s|%s" % (m, b)])
                               for b in order)))
    h.append("<table><tr><th>方法</th><th>支持度</th><th>物种树（Newick）</th>%s</tr>%s</table>"
             % ("".join("<th class=num>RF vs %s</th>" % esc(b) for b in order), "".join(rows)))
    h.append("<p class=sub>RF：Robinson–Foulds 距离（无根拓扑，0 = 相同）。</p>")
    if "concat" in tm:
        c = tm["concat"]
        h.append("<h3>串联 + IQ-TREE</h3>%s<p class=sub>模型 %s；<code>%s</code></p>"
                 % (fig.get("tree", ""), esc(tree.get("model") or c.get("model") or "-"),
                    esc(tree.get("iqtree_cmd") or c.get("cmd", ""))))
    if "cf" in tm:
        c = tm["cf"]
        br = "".join("<tr><td>%s</td><td class=num>%s</td><td class=num>%s</td><td class=num>%s</td></tr>"
                     % (esc(b["clade"]), esc(b["bootstrap"]), fmt_cf(b["gCF"]), fmt_cf(b["sCF"]))
                     for b in c["branches"])
        h.append("<h3>基因 / 位点一致性因子</h3>%s<table><tr><th>分支（一侧的物种）</th><th class=num>UFBoot</th>"
                 "<th class=num>gCF (%%)</th><th class=num>sCF (%%)</th></tr>%s</table>"
                 "<p class=sub>gCF：支持该分支的基因树比例；sCF：支持该分支的位点比例。<code>%s</code>；<code>%s</code></p>"
                 % (fig.get("tree_cf", ""), br, esc(c["cmd_gcf"]), esc(c["cmd_scf"])))
    if "astral" in tm:
        a = tm["astral"]
        h.append("<h3>基因树 + ASTRAL</h3>%s<p class=sub>%d 棵基因树（IQ-TREE，每个位点一棵），其中 %d 棵与物种树拓扑相同；"
                 "%s；<code>%s</code>；<code>%s</code></p>"
                 % (fig.get("tree_astral", ""), a["gene_trees"], a["identical_gene_trees"], esc(a["version"]),
                    esc(tree.get("gene_trees", {}).get("cmd", "")), esc(a["cmd"])))
    if "bpp" in tm:
        b = tm["bpp"]
        h.append("<h3>BPP（多物种溯祖模型）</h3>%s" % fig.get("tree_bpp", ""))
        h.append("<p class=sub>%s；%d 个位点；%d 条独立链 × %d 次迭代（burn-in %d，每 %d 次取样，共 %d 个样本）；"
                 "先验 thetaprior = %s，tauprior = %s%s；起始/固定树：%s%s</p>"
                 % (esc(b["version"]), b["loci"], b["runs"],
                    b["mcmc"]["burnin"] + b["mcmc"]["nsample"] * b["mcmc"]["sampfreq"], b["mcmc"]["burnin"],
                    b["mcmc"]["sampfreq"], b["mcmc"]["nsample"], esc(b["thetaprior"]), esc(b["tauprior"]),
                    "（按物种间距离自动设定）" if b.get("auto_priors") else "", esc(b["guide_tree"]),
                    ("；物种划分：" + esc(", ".join("%s→%s" % kv for kv in sorted(b["species_map"].items()))))
                    if b.get("species_map") else ""))
        a01 = b.get("A01")
        if a01:
            runs = "".join("<tr><td>%s</td><td class=path>%s</td><td class=num>%.3f</td></tr>"
                           % (esc(r["dir"]), esc(r["map_tree"]), r["map_pp"]) for r in a01["runs"])
            top = "".join("<tr><td class=path>%s</td><td class=num>%.3f</td></tr>" % (esc(t), p) for t, p in a01["trees"][:5])
            h.append("<p><b>A01 物种树</b>：MAP 树 <code>%s</code>，后验概率 %.3f；%s</p>"
                     "<table><tr><th>运行</th><th>MAP 树</th><th class=num>后验概率</th></tr>%s</table>"
                     "<table><tr><th>后验概率最高的树（合并各条链）</th><th class=num>后验概率</th></tr>%s</table>"
                     % (esc(a01["map_tree"]), a01["map_pp"],
                        "<b>单链无法评估链间一致性</b>" if b.get("runs") == 1 else
                        ("各条链结果一致（分支后验概率最大差异 %.3f）" % a01["max_clade_pp_diff"]) if a01["converged"] else
                        ("<b>警告：各条链结果不一致（分支后验概率最大差异 %.3f），请增加迭代次数</b>" % a01["max_clade_pp_diff"]),
                        runs, top))
        a00 = b.get("A00")
        if a00:
            rate = a00.get("rate")
            prow = []
            for p in a00["params"]:
                extra = ""
                if rate:
                    if "age_myr" in p:
                        extra = "<td class=num>%.3g (%.3g–%.3g)</td>" % tuple(p["age_myr"])
                    elif "ne" in p:
                        extra = "<td class=num>Ne %.3g (%.3g–%.3g)</td>" % tuple(p["ne"])
                    else:
                        extra = "<td></td>"
                prow.append("<tr><td>%s</td><td>%s</td><td class=num>%.5g</td><td class=num>%.5g – %.5g</td>"
                            "<td class=num>%.0f</td><td class=num>%.1f%%</td>%s</tr>"
                            % ("τ（分化时间）" if p["param"] == "tau" else "θ（群体大小）", esc(p["clade"]), p["mean"],
                               p["hpd"][0], p["hpd"][1], p["ess"], 100 * p["run_diff"], extra))
            h.append("<p><b>A00 参数估计</b>（树：%s）：%s</p><table><tr><th>参数</th><th>节点（所含物种）</th>"
                     "<th class=num>后验均值</th><th class=num>95%% HPD</th><th class=num>最小 ESS</th>"
                     "<th class=num>链间差异</th>%s</tr>%s</table>"
                     "<p class=sub>τ：节点年龄（每位点替换数）；θ = 4Nμ。%s</p>"
                     % (esc(a00["tree"]), "<b>单链无法评估链间一致性</b>" if b.get("runs") == 1 else
                        ("收敛良好（最小 ESS %d）" % a00["min_ess"]) if a00["converged"] else
                        "<b>警告：ESS 低于 200 或链间差异大于 10%，请增加迭代次数</b>",
                        ("<th class=num>年龄 Myr / Ne</th>" if rate else ""), "".join(prow),
                        ("年龄按 %g 替换/位点/年换算%s。" % (rate, "，Ne 按世代时间 %g 年换算" % a00["gen_time"]
                                                       if a00.get("gen_time") else "")) if rate else
                        "给出 --bpp-rate（与 --gen-time）可换算为年代与有效群体大小。"))
        h.append("<p class=sub>文件：<code>phylo/bpp/</code>（loci.txt、imap.txt、各次运行的 bpp.ctl 与输出、A01_trees.tsv、"
                 "A00_parameters.tsv、bpp_species_tree.tre / .nex）</p>")
    return "".join(h)


def write_report(out, state, tracks, stats, figures, args, jd, conv, tree=None, busco=None, uniq=None):
    def rel(p):
        return os.path.relpath(p, out)

    def inline(svgp):
        with open(svgp, encoding="utf-8") as f:
            s = f.read()
        return s[s.index("<svg"):]

    rows_g = []
    for g in state["genomes"]:
        t = [t for t in tracks if t.name == g["name"]]
        shown = t[0].chroms if t else []
        tot = sum(l for _, l in g["seqs"])
        disp = sum(g["lens"][c] for c in shown)
        rows_g.append("<tr><td>%s</td><td class=num>%s</td><td class=num>%d</td><td class=num>%d (%.1f%%)</td><td class=path>%s</td></tr>"
                      % (esc(g["name"]), fmt_bp(tot), len(g["seqs"]), len(shown), 100.0 * disp / tot if tot else 0,
                         esc(g["path"] or "（没有 FASTA 文件：比对文件中的序列）")))
    rows_p = []
    for st in stats:
        a, b = st["pair"]
        rows_p.append("<tr><td>%s</td><td>%s</td><td class=num>%d</td><td class=num>%s / %s</td><td class=num>%.2f</td>"
                      "<td class=num>%d</td><td class=num>%.1f / %.1f</td><td class=num>%d (%s)</td></tr>"
                      % (esc(a), esc(b), st["n_alns"], fmt_bp(st["aligned_a"]), fmt_bp(st["aligned_b"]), st["identity"],
                         st["n_blocks"], st["block_cov_a_pct"], st["block_cov_b_pct"], st["inverted_blocks"],
                         fmt_bp(st["inverted_bp"])))
    figs = []
    for fg in figures:
        links = " ".join('<a href="%s">%s</a>' % (esc(rel(p)), "交互式 HTML" if k == "html" else k.upper())
                         for k, p in sorted(fg["files"].items()))
        figs.append('<figure class="%s"><figcaption>%s <span class=links>%s</span></figcaption>'
                    '<div class="fig">%s</div></figure>' % (fg["kind"], esc(fg["caption"]), links, inline(fg["files"]["svg"])))
    tree_html = ""
    if tree:
        tree_html = tree_report_html(tree, [(f, fg) for f, fg in zip(figs, figures) if fg["kind"].startswith("tree")])
    if uniq:
        tree_html = unique_report_html(uniq, [(f, fg) for f, fg in zip(figs, figures)
                                              if fg["kind"].startswith("unique")]) + tree_html
    if busco:
        tree_html = busco_report_html(busco, [(f, fg) for f, fg in zip(figs, figures)
                                              if fg["kind"].startswith("busco")]) + tree_html
    run = state.get("run", {})
    params = ("比对方法 <b>%s</b>%s%s，过滤 delta-filter <b>%s</b>，最小 identity %s%%，最小比对长度 %s bp；"
              "共线性块：最大间隔 %s，最小长度 %s（%s）"
              % (esc(run.get("method", run.get("aligner", "?"))), (" 预设 " + esc(run["preset"])) if run.get("preset") else "",
                 " GPU" if run.get("gpu") else "", esc(run.get("filter", "?")), run.get("min_identity", 0),
                 run.get("min_aln_len", 0), fmt_bp(args.block_gap) if args.block_gap else "自动",
                 fmt_bp(args.min_block) if args.min_block is not None else "自动",
                 "按基因组大小自动选择" if not args.block_gap or args.min_block is None else "用户指定"))
    page = """<!DOCTYPE html>
<html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>mumsyn 共线性分析报告</title>
<style>
:root { color-scheme: light; --page:#f9f9f7; --card:#fcfcfb; --ink:#0b0b0b; --ink2:#52514e; --muted:#898781;
        --line:#e1e0d9; --accent:#2a78d6; }
@media (prefers-color-scheme: dark) {
  :root { color-scheme: dark; --page:#0d0d0d; --card:#1a1a19; --ink:#f0efec; --ink2:#c3c2b7; --muted:#898781;
          --line:#2c2c2a; --accent:#3987e5; } }
body { margin:0; background:var(--page); color:var(--ink); font-family:system-ui,-apple-system,"Segoe UI",sans-serif;
       line-height:1.5; }
main { max-width:1280px; margin:0 auto; padding:24px; }
h1 { font-size:22px; margin:0 0 4px; } h2 { font-size:17px; margin:28px 0 10px; }
h3 { font-size:15px; margin:22px 0 8px; }
.sub { color:var(--ink2); font-size:14px; }
table { border-collapse:collapse; width:100%%; background:var(--card); font-size:13px; margin-bottom:10px; }
th, td { padding:6px 10px; border-bottom:1px solid var(--line); text-align:left; }
th { color:var(--ink2); font-weight:600; }
th.num { text-align:right; }
td.num { text-align:right; font-variant-numeric:tabular-nums; white-space:nowrap; }
td.path { color:var(--muted); font-size:12px; word-break:break-all; }
figure { margin:16px 0; background:var(--card); border:1px solid var(--line); border-radius:8px; padding:12px; }
figcaption { font-size:14px; color:var(--ink2); margin-bottom:8px; }
.links a { color:var(--accent); margin-left:8px; font-size:13px; }
.fig { overflow-x:auto; background:#fcfcfb; border-radius:4px; }
.fig svg { max-width:100%%; height:auto; display:block; }
.dots { display:grid; grid-template-columns:repeat(auto-fill, minmax(420px, 1fr)); gap:12px; }
.dots figure { margin:0; }
#tip { position:fixed; pointer-events:none; background:var(--card); color:var(--ink); border:1px solid var(--line);
       border-radius:6px; padding:6px 9px; font-size:12px; max-width:420px; box-shadow:0 2px 8px rgba(0,0,0,.12);
       display:none; z-index:10; }
code { font-size:12px; }
details > summary { cursor:pointer; color:var(--ink2); font-size:15px; margin:18px 0 10px; }
</style></head><body><main>
<h1>mumsyn 多基因组共线性分析</h1>
<div class="sub">%s 个基因组，%s 对两两比对 · %s · GenoAstra %s</div>
<h2>基因组</h2>
<table><tr><th>基因组</th><th class=num>大小</th><th class=num>序列数</th><th class=num>展示的染色体</th><th>文件</th></tr>%s</table>
<h2>两两比对</h2>
<table><tr><th>A</th><th>B</th><th class=num>比对数</th><th class=num>比对覆盖 A / B</th><th class=num>平均 identity (%%)</th><th class=num>共线性块</th>
<th class=num>块覆盖 A / B (%%)</th><th class=num>倒位块</th></tr>%s</table>
<p class="sub">%s</p>
%s
<h2>共线性图</h2>
%s
<details %s><summary>点图（%d 对）</summary><div class="dots">%s</div></details>
%s
<h2>文件</h2>
<p class="sub"><code>summary.tsv</code> 汇总；<code>pairs/A__B.delta</code>（原始）、<code>.filter.delta</code>（过滤后，可用 show-coords / mummerplot 等）、
<code>.coords.tsv</code>、<code>.blocks.tsv</code>（共线性块）；<code>plots/dotplot_A__B.*</code> 每对基因组的点图（<code>.html</code> 为交互式点图：局部放大、导出当前视图的矢量 PDF）、<code>dotplot_grid.*</code> 所有基因组两两点图（可用 <code>mumsyn dotplot -o 本目录</code> 按区域、identity 着色等重画）；<code>jcvi/</code>：JCVI karyotype 输入（<code>python -m jcvi.graphics.karyotype seqids layout</code>）；
<code>phylo/</code>（建树时）：<code>loci.tsv</code> 位点坐标、<code>loci/</code> 每个位点的序列与比对、<code>concat.aln.fa</code> 串联比对、<code>partitions.nex</code>、<code>species_tree.treefile</code> 等 IQ-TREE 结果、<code>genetrees/</code> 基因树、<code>astral/</code>、<code>concordance/</code>、<code>bpp/</code>、<code>tree_methods.tsv</code>（各方法的树与 RF 距离）。
<code>busco/</code>（BUSCO 分析时）：<code>genomes.tsv</code>、<code>pairs.tsv</code>、<code>busco_synteny.tsv</code>（每个 BUSCO 在各基因组中的状态、位置和每对基因组中的类别）、<code>core_syntenic.tsv</code>（所有基因组单拷贝且两两共线的核心 BUSCO）、<code>基因组.syntenic_busco.bed</code>、<code>runs/</code> BUSCO 原始结果。
%s</p>
</main><div id="tip"></div>
<script>
(function(){
  var tip=document.getElementById('tip');
  document.querySelectorAll('.fig svg [title], .fig svg title').forEach(function(t){
    var el=t.parentNode; if(!el || el.tagName==='svg') return;
    var txt=t.textContent; el.setAttribute('data-tip', txt); el.removeChild(t);
    el.setAttribute('tabindex','0');
  });
  function show(e, el){ tip.textContent=el.getAttribute('data-tip'); tip.style.display='block';
    var x=(e.clientX||0)+14, y=(e.clientY||0)+14; if(x+430>innerWidth) x=innerWidth-440; tip.style.left=x+'px'; tip.style.top=y+'px'; }
  document.addEventListener('mousemove', function(e){ var el=e.target.closest && e.target.closest('[data-tip]');
    if(el) show(e, el); else tip.style.display='none'; });
  document.addEventListener('focusin', function(e){ var el=e.target.closest && e.target.closest('[data-tip]');
    if(el){ var r=el.getBoundingClientRect(); show({clientX:r.left, clientY:r.bottom}, el);} });
})();
</script></body></html>
""" % (len(state["genomes"]), len(state["pairs"]), esc("方法 " + run.get("method", run.get("aligner", "?"))), esc(VERSION),
       "".join(rows_g), "".join(rows_p), params, tree_html,
       "".join(f for f, fg in zip(figs, figures) if fg["kind"] in ("karyotype", "dotplot_grid")),
       "open" if sum(1 for fg in figures if fg["kind"] == "dotplot") <= 6 else "",
       sum(1 for fg in figures if fg["kind"] == "dotplot"),
       "".join(f for f, fg in zip(figs, figures) if fg["kind"] == "dotplot"),
       "".join(f for f, fg in zip(figs, figures) if fg["kind"] == "matrix"),
       "" if conv else "（未找到 rsvg-convert 或 cairosvg，只输出了 SVG。）")
    with open(os.path.join(out, "report.html"), "w", encoding="utf-8", newline="\n") as f:
        f.write(page)


# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------
def add_diff_args(p):
    d = p.add_argument_group("differences between the alignment methods (several --aligner / --chain)")
    d.add_argument("--no-diff", action="store_true", help="do not compare the results of the alignment methods")
    d.add_argument("--diff-samples", type=int, default=50000,
                   help="positions sampled on each genome of each pair (default 50000)")
    d.add_argument("--diff-tolerance", type=int, default=10,
                   help="two methods map a position to the same place if within this distance (bp, default 10)")
    d.add_argument("--diff-window", type=int, default=0,
                   help="window of the block bootstrap (bp; default: genome size / 300, at least 50 kb, but at "
                        "least 20 windows per genome)")
    d.add_argument("--diff-bootstrap", type=int, default=0,
                   help="bootstrap resamples (default 1000 with numpy, 200 without)")
    d.add_argument("--diff-bp-tolerance", type=int, default=20000,
                   help="two block breakpoints agree if within this distance (bp, default 20000)")
    d.add_argument("--diff-seed", type=int, default=1, help="random seed of the sampling and of the bootstrap")
    d.add_argument("--diff-delta", choices=["filtered", "raw"], default="filtered",
                   help="alignments compared: after delta-filter (default) or raw")
    d.add_argument("--diff-loci", type=int, default=20,
                   help="divergence loci listed for each direction of each pair (default 20)")


def add_unique_args(p):
    u = p.add_argument_group("genome-specific sequence: new genes and repeats (mumsyn unique)")
    u.add_argument("--unique", action="store_true",
                   help="find the genome-specific sequence (also with --gff or --repeats): core / dispensable / private "
                        "/ novel bases of each genome, private regions, de novo repeat families of the novel sequence")
    u.add_argument("--gff", help="gene annotations: a directory (GENOME.gff3 / .gff / .gtf[.gz]) or GENOME=PATH,...; "
                                 "every gene is classified as core, dispensable, de novo candidate, specific with a "
                                 "protein homolog elsewhere, or genome-specific")
    u.add_argument("--repeats", help="repeat annotations: a directory (GENOME.out / .gff3 / .gff / .bed) or GENOME=PATH,... "
                                     "(RepeatMasker .out, EDTA or RepeatMasker GFF3, BED), or 'softmask' (lower case "
                                     "bases; the default for soft-masked genomes without annotation)")
    u.add_argument("--no-unique", action="store_true",
                   help="no genome-specific sequence analysis (even if an earlier run did it)")
    u.add_argument("--unique-min-len", type=int, default=500,
                   help="minimum length of the private / novel regions reported (default 500)")
    u.add_argument("--gene-present-cov", type=float, default=0.5,
                   help="fraction of the CDS aligned for a gene to be present in another genome (default 0.5)")
    u.add_argument("--gene-absent-cov", type=float, default=0.2,
                   help="below this fraction of the CDS aligned, the gene is absent (default 0.2; between: partial)")
    u.add_argument("--miniprot", help="miniprot executable, to look for the proteins of the absent genes in the other "
                                      "genomes (default: miniprot in the PATH)")
    u.add_argument("--miniprot-opts", default="", help="other miniprot options")
    u.add_argument("--no-protein-check", action="store_true", help="do not run miniprot")
    u.add_argument("--homology-min-cov", type=float, default=0.5,
                   help="fraction of the protein aligned by miniprot for a homolog (default 0.5)")
    u.add_argument("--homology-min-pos", type=float, default=0.4,
                   help="fraction of positive amino acid matches for a homolog (default 0.4)")
    u.add_argument("--repeat-private-frac", type=float, default=0.8,
                   help="fraction of a repeat copy in the private regions for a private copy (default 0.8)")
    u.add_argument("--repeat-min-copies", type=int, default=3,
                   help="minimum number of copies of a specific / expanded / de novo family (default 3)")
    u.add_argument("--repeat-fold", type=float, default=2.0,
                   help="copies relative to the other genomes for an expanded family (default 2)")
    u.add_argument("--no-denovo-repeats", action="store_true",
                   help="no de novo repeat families in the novel sequence")
    u.add_argument("--denovo-max-bp", type=int, default=100000000,
                   help="novel sequence of a genome used for the de novo repeats, longest segments first "
                        "(default 100000000)")
    u.add_argument("--denovo-min-len", type=int, default=100,
                   help="minimum length of the alignments between repeat copies (default 100)")
    u.add_argument("--denovo-min-idy", type=float, default=80.0,
                   help="minimum identity of the alignments between repeat copies (default 80)")


def add_block_args(p):
    g = p.add_argument_group("synteny blocks")
    g.add_argument("--block-gap", type=int, default=0,
                   help="max gap (bp) between consecutive alignments of a block (default: auto, 0.2%% of the smaller genome, 20 kb - 1 Mb)")
    g.add_argument("--min-block", type=int, default=None,
                   help="min block length (bp) in both genomes (default: auto, 0.05%% of the smaller genome, 5 - 200 kb)")
    g.add_argument("--min-block-alns", type=int, default=1, help="min number of alignments in a block (default 1)")


def add_seq_args(d):
    d.add_argument("--chroms", dest="chroms_list", action="append", metavar="GENOME=chr1,chr2,...",
                   help="sequences to show for a genome, in order (repeatable)")
    d.add_argument("--max-chroms", type=int, default=40, help="max sequences shown per genome, longest first (default 40)")
    d.add_argument("--min-chrom-len", type=int, default=0, help="min length of the sequences shown (bp)")
    d.add_argument("--min-chrom-frac", type=float, default=0.01,
                   help="min length of the sequences shown, as a fraction of the longest (default 0.01)")
    d.add_argument("--sort-chroms", choices=["file", "length", "name"], default="file",
                   help="order of the sequences in a track (default: as in the FASTA file)")


def add_plot_args(p):
    add_diff_args(p)
    add_unique_args(p)
    p.add_argument("--busco-min-overlap", type=float, default=0.5,
                   help="fraction of a BUSCO gene inside a synteny block to count it in the block (default 0.5)")
    add_block_args(p)
    d = p.add_argument_group("display")
    d.add_argument("--order", help="order of the genome tracks, comma separated (default: input order)")
    add_seq_args(d)
    d.add_argument("--reorder", choices=["none", "auto"], default="none",
                   help="auto: order the sequences of each track after their synteny with the track above")
    d.add_argument("--orient", choices=["none", "auto"], default="none",
                   help="auto: show reverse complemented the sequences mostly inverted relative to the track above")
    d.add_argument("--color-by", choices=["strand", "chrom", "label"], default="strand",
                   help="ribbons by displayed strand, first-track chromosome, or matching sequence labels "
                        "and strand (chr01 and 1 match; other non-numeric IDs match literally)")
    d.add_argument("--ribbon-palette", choices=tuple(RIBBON_PALETTES), default="classic",
                   help="synteny ribbon palette (default: classic). Does not change dot plots or alignments.")
    d.add_argument("--highlight", action="append", metavar="SEQ", help="highlight the ribbons of these sequences (repeatable)")
    d.add_argument("--same-scale", action="store_true", help="same bp/pixel scale for all the tracks")
    d.add_argument("--title", help="title of the karyotype plot")
    d.add_argument("--width", type=int, default=1200, help="width of the karyotype plot (px, default 1200)")
    d.add_argument("--track-gap", type=int, default=150, help="vertical distance between tracks (px, default 150)")
    d.add_argument("--chrom-gap", type=float, default=10, help="gap between sequences in a track (px, default 10)")
    d.add_argument("--ribbon-opacity", type=float, default=0.55, help="ribbon opacity (default 0.55)")
    d.add_argument("--formats", default="svg,png,pdf", help="figure formats: svg, png, pdf (default svg,png,pdf)")
    dg = p.add_argument_group("dot plots")
    add_dot_args(dg)
    dg.add_argument("--dot-grid", choices=["auto", "none"], default="auto",
                    help="all-vs-all grid of dot plots (auto: 3 to 12 genomes)")


def add_dot_args(g):
    g.add_argument("--dot-size", type=int, default=720, help="dot plot size (px, default 720)")
    g.add_argument("--dot-line", type=float, default=1.6, help="dot plot line width (px, default 1.6)")
    g.add_argument("--dot-aspect", action="store_true", help="dot plot axes proportional to the genome sizes")
    g.add_argument("--dot-color", choices=["identity", "strand"], default="identity",
                   help="color of the alignments: identity (blue forward / orange reverse as drawn, darker = higher "
                        "identity; default) or strand (two colors)")
    g.add_argument("--dot-panel", choices=["identity", "none"], default="identity",
                   help="identity panel under the dot plot: identity of each alignment along the horizontal genome "
                        "and its distribution (default identity)")
    g.add_argument("--dot-identity", choices=["auto", "local", "alignment"], default="auto",
                   help="identity shown: local (in windows along the alignments, computed from the sequences of "
                        "the FASTA files), alignment (one value per alignment), auto (local when the two genomes "
                        "shown total <= 500 Mb and the FASTA files are readable; default)")
    g.add_argument("--dot-window", type=int, default=0,
                   help="window of the local identity (bp; default: about 3 pixels of the dot plot)")
    g.add_argument("--dot-html", choices=["auto", "none"], default="auto",
                   help="also an interactive dot plot (PREFIX.html: zoom, tooltips, PDF / SVG / PNG of the view; "
                        "default auto)")
    g.add_argument("--dot-hover", type=int, default=2000,
                   help="tooltip (coordinates, length, identity) on the N longest alignments (default 2000, 0: none)")
    g.add_argument("--dot-min-len", type=int, default=0, help="dot plots: minimum alignment length (bp, default 0)")
    g.add_argument("--dot-min-idy", type=float, default=0.0, help="dot plots: minimum alignment identity (%%, default 0)")
    g.add_argument("--dot-layout", choices=["none", "auto"], default="none",
                   help="auto: order and orient the sequences of the vertical genome after their alignments with the "
                        "horizontal one (draft assemblies, scaffolds)")
    g.add_argument("--dot-alignments", choices=["filtered", "raw"], default="filtered",
                   help="alignments drawn: after delta-filter (default) or all (raw: repeats, paralogs)")
    g.add_argument("--dot-blocks", action="store_true", help="outline the synteny blocks on the dot plots")
    g.add_argument("--dot-tracks", choices=["auto", "none"], default="auto",
                   help="private regions (mumsyn unique) along the axes when available (default auto)")


def add_busco_args(p):
    b = p.add_argument_group("BUSCO: core genes of the lineage in the synteny blocks")
    b.add_argument("--busco-lineage", help="BUSCO lineage dataset (name, e.g. embryophyta_odb10, or the path of a "
                                           "downloaded dataset): BUSCO (genome mode) is run on every genome after the "
                                           "alignments and its genes are located in the synteny blocks")
    b.add_argument("--busco-results", help="existing BUSCO results instead of running BUSCO: a directory (one BUSCO "
                                           "output directory or full_table per genome, named after the genome) or "
                                           "GENOME=PATH,... (PATH: full_table.tsv or a BUSCO output directory)")
    b.add_argument("--busco", help="BUSCO executable (default: busco in the PATH)")
    b.add_argument("--busco-opts", default="", help="other BUSCO options, e.g. \"--miniprot\" or \"--augustus\"")
    b.add_argument("--busco-download-path", help="BUSCO --download_path (datasets directory)")
    b.add_argument("--busco-offline", action="store_true", help="BUSCO --offline (datasets already downloaded)")
    b.add_argument("--busco-jobs", type=int, default=0,
                   help="genomes analysed in parallel by BUSCO (default: threads / 8); the threads are shared")
    b.add_argument("--busco-force", action="store_true",
                   help="run BUSCO again (default: reuse the BUSCO results of the same genome and lineage)")


def add_tree_args(p, audit=False):
    t = p.add_argument_group("interval selection" if audit else
                             "species tree (random orthologous loci -> MAFFT -> IQ-TREE)")
    t.add_argument("--loci", type=int, default=0,
                   help="number of candidate windows to sample" if audit else
                        "number of random loci for the species tree (default 0: no tree; at least 3 genomes)")
    t.add_argument("--locus-len", type=int, default=1000, help="length of each locus in the reference species (bp, default 1000)")
    t.add_argument("--tree-ref", help="species on which the loci are drawn (default: first genome)")
    t.add_argument("--seed", type=int, default=1, help="random seed (default 1: same loci at each run)")
    t.add_argument("--max-n-frac", type=float, default=0.05,
                   help="max fraction of N / ambiguous bases in a locus of any species (default 0.05)")
    t.add_argument("--strict-loci", action="store_true",
                   help="also require paired bases at both ends of each unique full-span hit")
    modes = ["auto", "reciprocal", "synteny", "flanked"]
    t.add_argument("--orthology", choices=modes if audit else ["off"] + modes,
                   default="auto" if audit else "off",
                   help="BLAST+ screen with strict endpoints. auto checks adaptive competition, "
                        "chain membership and both flanks (default: %(default)s)")
    t.add_argument("--orthology-fasta", action="append", default=[], metavar="NAME=FILE",
                   help="FASTA superset including unplaced records for one genome (repeatable, gzip allowed)")
    t.add_argument("--orthology-min-loci", type=int, default=0 if audit else 1, metavar="N",
                   help="abort safely below N retained loci (default %(default)s)")
    t.add_argument("--orthology-coverage", type=float, default=80, metavar="PCT",
                   help="minimum coverage of query and expected interval (50-100, default 80)")
    t.add_argument("--copy-identity", type=float, default=80, metavar="PCT",
                   help="competing identity threshold (70-100, default 80), adaptive ceiling in auto")
    t.add_argument("--flank-bp", type=int, default=1000,
                   help="minimum paired bases on each side in auto/flanked mode (default 1000)")
    t.add_argument("--flank-radius", type=int, default=50000,
                   help="maximum distance on each axis in flanked mode (default 50000)")
    t.add_argument("--locus-min-gap", type=int, default=0, metavar="BP",
                   help="minimum separation of loci on each sequence, in bases (default 0, no overlap)")
    if audit:
        return
    t.add_argument("--tree-msa", choices=["locus", "concat"], default="locus",
                   help="locus: MAFFT on each locus, then concatenation (default); concat: concatenation, then MAFFT")
    t.add_argument("--mafft", help="MAFFT executable (default: mafft in the PATH)")
    t.add_argument("--mafft-opts", default="--auto --quiet", help="MAFFT options (default \"--auto --quiet\")")
    t.add_argument("--iqtree", help="IQ-TREE executable (default: iqtree3, iqtree2 or iqtree in the PATH)")
    t.add_argument("--iqtree-model", default="MFP", help="IQ-TREE -m (default MFP: ModelFinder)")
    t.add_argument("--bootstrap", type=int, default=1000, help="IQ-TREE ultrafast bootstrap replicates (default 1000, 0: none)")
    t.add_argument("--tree-partition", action="store_true", help="IQ-TREE partition model, one partition per locus")
    t.add_argument("--outgroup", help="outgroup species (IQ-TREE -o, and root of the tree plot; default: midpoint root)")
    t.add_argument("--iqtree-opts", default="", help="other IQ-TREE options")
    m = p.add_argument_group("phylogenetic methods applied to the loci")
    m.add_argument("--tree-methods", default="concat",
                   help="comma separated, or all: concat (concatenation + IQ-TREE, default), astral (one IQ-TREE "
                        "gene tree per locus + ASTRAL), bpp (BPP, multispecies coalescent: A01 species tree and A00 "
                        "divergence times / population sizes), cf (gene and site concordance factors of the "
                        "concatenation tree, IQ-TREE). ASTRAL and cf need at least 4 genomes")
    m.add_argument("--genetree-model", default="MFP", help="IQ-TREE -m of the gene trees (default MFP)")
    m.add_argument("--genetree-opts", default="", help="other IQ-TREE options of the gene trees")
    m.add_argument("--astral", help="ASTRAL executable: astral4 / astral (ASTER, ASTRAL-IV) or astral.N.jar "
                                    "(ASTRAL-III, run with java; default: astral4, astral or wastral in the PATH)")
    m.add_argument("--astral-opts", default="", help="other ASTRAL options")
    m.add_argument("--bpp", help="BPP executable (default: bpp in the PATH; BPP 4.x)")
    m.add_argument("--bpp-mode", default="A01,A00",
                   help="BPP analyses: A01 (species tree), A00 (tau and theta on the MAP tree of A01, or on "
                        "--bpp-tree), comma separated (default A01,A00)")
    m.add_argument("--bpp-loci", type=int, default=0, help="number of loci given to BPP (default 0: all)")
    m.add_argument("--bpp-burnin", type=int, default=20000, help="BPP burnin (default 20000)")
    m.add_argument("--bpp-sampfreq", type=int, default=2, help="BPP sampfreq (default 2)")
    m.add_argument("--bpp-nsample", type=int, default=50000, help="BPP nsample (default 50000)")
    m.add_argument("--bpp-runs", type=int, default=2,
                   help="independent BPP runs (chains with different seeds, run in parallel, compared for "
                        "convergence, then pooled; default 2)")
    m.add_argument("--bpp-thetaprior", help="BPP thetaprior, e.g. \"invgamma 3 0.004\" (default: automatic, "
                                            "inverse gamma a = 3 with the mean a third of the smallest distance "
                                            "between species)")
    m.add_argument("--bpp-tauprior", help="BPP tauprior, e.g. \"invgamma 3 0.03\" (default: automatic, mean = half "
                                          "of the largest distance between species)")
    m.add_argument("--bpp-model", help="BPP substitution model (model = ..., e.g. GTR; default: BPP's default)")
    m.add_argument("--bpp-opts", default="", help="other lines of the BPP control file, ';' separated, e.g. "
                                                  "\"alphaprior = 1 1 4; locusrate = 1 0 0 5 iid\"")
    m.add_argument("--bpp-tree", help="rooted species tree (Newick string or file) for A00 without A01, and the "
                                      "starting tree of A01")
    m.add_argument("--bpp-rate", type=float, default=0,
                   help="substitution rate (per site per year) to convert tau into ages (million years)")
    m.add_argument("--gen-time", type=float, default=0,
                   help="generation time (years) to convert theta into effective population sizes (with --bpp-rate)")
    m.add_argument("--species-map",
                   help="genomes of the same species, for BPP: file GENOME<TAB>SPECIES, or GENOME=SPECIES,... "
                        "(default: each genome is a species)")


def alignment_kind(path):
    """'delta' or 'paf' from the content of a file"""
    with open_text(path) as f:
        head = [f.readline() for _ in range(3)]
    if len(head) > 1 and head[1].strip() in ("NUCMER", "PROMER"):
        return "delta"
    t = head[0].rstrip("\n").split("\t")
    if len(t) >= 12 and t[1].isdigit() and t[2].isdigit() and t[4] in ("+", "-"):
        return "paf"
    die("%s: not a delta (nucmer) or PAF (minimap2) file" % path)


def read_delta_dot(path):
    """alignments, sequence lengths (in the order of the file) and the FASTA
    files of a delta file"""
    alns = parse_delta(path)
    lr, lq = {}, {}
    with open(path) as f:
        files = f.readline().split()
        for line in f:
            if line.startswith(">"):
                t = line[1:].split()
                lr.setdefault(t[0], int(t[2]))
                lq.setdefault(t[1], int(t[3]))
    return alns, lr, lq, files


def read_paf(path, base=None):
    """alignments (target = reference) and sequence lengths of a PAF file (base: a list, gets for each alignment
    whether it has a base-level path, a cg:Z CIGAR spanning it)"""
    alns, lr, lq = [], {}, {}
    with open_text(path) as f:
        for line in f:
            t = line.rstrip("\n").split("\t")
            if len(t) < 12 or line.startswith("#"):
                continue
            try:
                ql, qs, qe, tl, ts, te, nm, al = (int(t[1]), int(t[2]), int(t[3]), int(t[6]), int(t[7]), int(t[8]),
                                                  int(t[9]), int(t[10]))
            except ValueError:
                continue
            if qe <= qs or te <= ts:
                continue
            lr.setdefault(t[5], tl)
            lq.setdefault(t[0], ql)
            alns.append(Aln(t[5], t[0], ts + 1, te, qs + 1, qe, "-" if t[4] == "-" else "+",
                            round(100.0 * nm / max(1, al), 2)))
            if base is not None:
                ok = False
                for x in t[12:]:
                    if x.startswith("cg:Z:"):
                        try:
                            rsp, qsp, _, _ = cigar_spans(parse_cigar(x[5:]))
                            ok = rsp == te - ts and qsp == qe - qs
                        except ValueError:
                            ok = False
                base.append(ok)
    return alns, lr, lq


# ---------------------------------------------------------------------------
# Alignment files of other programs: delta (nucmer, promer), PAF (minimap2,
# wfmash ...), SAM / BAM (minimap2 -a ...), MAF (LAST, lastz, multiz,
# Cactus), BLAST tabular (-outfmt 6 / 7). They are read into ImpAln records
# (1-based coordinates, query on the forward strand, errors, the indels in the
# delta encoding when the file has the base-level alignment) and written as
# delta files: mumsyn import runs the synteny pipeline on them without
# aligning, mumsyn dotplot draws them.
# ---------------------------------------------------------------------------
ALN_FORMATS = ("delta", "paf", "sam", "bam", "maf", "blast")
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


class ImpAln(object):
    __slots__ = ("r", "q", "rs", "re", "qs", "qe", "strand", "err", "indels", "raw")

    def __init__(self, r, q, rs, re_, qs, qe, strand, err, indels, raw=None):
        self.r, self.q, self.rs, self.re, self.qs, self.qe = r, q, rs, re_, qs, qe
        self.strand, self.err, self.raw = strand, err, raw
        self.indels = array.array("i", indels) if indels is not None else None     # 4 bytes per indel


class AlnSet(object):
    """alignments of one pair of genomes read from a file"""

    def __init__(self, kind="NUCMER"):
        self.alns = []
        self.rlens, self.qlens = {}, {}
        self.base_level = True          # every alignment has its indels
        self.estimated = False          # sequence lengths estimated from the coordinates
        self.files = []                 # FASTA files named by the file (delta header)
        self.kind = kind                # delta type
        self.notes = []


def sniff_alignment(path):
    """format of an alignment file from its content: delta, paf, sam, bam, maf or blast"""
    with open(path, "rb") as f:
        magic = f.read(2)
    if magic == b"\x1f\x8b":
        try:
            with gzip.open(path, "rb") as f:
                if f.read(4) == b"BAM\x01":
                    return "bam"
        except (OSError, EOFError):
            raise ValueError("compressed file that can not be read")
    lines = []
    with open_text(path) as f:
        try:
            for line in f:
                if line.strip():
                    lines.append(line.rstrip("\r\n"))
                if len(lines) >= 50:
                    break
        except UnicodeDecodeError:
            raise ValueError("binary file: not an alignment file")
    if not lines:
        raise ValueError("empty file")
    if len(lines) >= 2 and lines[1].strip() in ("NUCMER", "PROMER"):
        return "delta"
    if lines[0].startswith("##maf") or (any(l.split()[0] == "a" for l in lines[:20] if l.split()) and
                                        any(l.startswith("s ") for l in lines)):
        return "maf"
    if re.match(r"^@(HD|SQ|RG|PG|CO)\t", lines[0]):
        return "sam"
    if any(l.startswith("# BLAST") or l.startswith("# Fields:") for l in lines[:10]):
        return "blast"
    for l in lines:
        if l.startswith("#"):
            continue
        t = l.split("\t")
        if len(t) >= 12 and t[4] in ("+", "-") and all(x.isdigit() for x in (t[1], t[2], t[3], t[6], t[7], t[8], t[9], t[10])):
            return "paf"
        if len(t) >= 11 and t[1].isdigit() and t[3].isdigit() and re.match(r"^(\*|(\d+[MIDNSHP=X])+)$", t[5]):
            return "sam"
        if len(t) >= 12 and re.match(r"^[\d.]+$", t[2]) and all(re.match(r"^-?\d+$", x) for x in t[3:10]):
            return "blast"
        break
    raise ValueError("unknown format (delta, PAF, SAM, BAM, MAF or BLAST tabular -outfmt 6)")


def parse_cigar(c):
    ops = [(int(n), op) for n, op in CIGAR_RE.findall(c)]
    if sum(len(n) + 1 for n, _ in CIGAR_RE.findall(c)) != len(c):
        raise ValueError("bad CIGAR %s" % c[:40])
    return ops


def cigar_indels(ops):
    """CIGAR -> indels of a delta alignment: d > 0 a base of the reference against a gap after d-1 aligned
    columns, d < 0 a base of the query against a gap"""
    res, since = [], 0
    for n, op in ops:
        if op in "M=X":
            since += n
        elif op in "DN":
            for _ in range(n):
                res.append(since + 1)
                since = 0
        elif op == "I":
            for _ in range(n):
                res.append(-(since + 1))
                since = 0
    return res


def cigar_spans(ops):
    """(reference span, aligned query span, query length with the clips, leading clip)"""
    rsp = sum(n for n, op in ops if op in "MDN=X")
    qsp = sum(n for n, op in ops if op in "MI=X")
    qlen = sum(n for n, op in ops if op in "MIS=XH")
    lead = 0
    for n, op in ops:
        if op in "SH":
            lead += n
        else:
            break
    return rsp, qsp, qlen, lead


def synth_indels(rl, ql):
    """alignments without their base-level alignment: the difference of the two spans as gaps at the end (keeps
    the delta file consistent; the pairs are marked coordinates only)"""
    if rl == ql:
        return []
    if rl > ql:
        return [ql + 1] + [1] * (rl - ql - 1)
    return [-(rl + 1)] + [-1] * (ql - rl - 1)


def read_delta_imp(path):
    s = AlnSet()
    with open(path) as f:
        s.files = f.readline().split()[:2]
        s.kind = f.readline().strip()
        r = q = None
        cur, ind = None, []
        for line in f:
            if line.startswith(">"):
                p = line[1:].split()
                r, q = p[0], p[1]
                s.rlens.setdefault(r, int(p[2]))
                s.qlens.setdefault(q, int(p[3]))
                continue
            p = line.split()
            if len(p) == 7:
                cur, ind = [int(x) for x in p], []
            elif len(p) == 1 and cur is not None:
                d = int(p[0])
                if d:
                    ind.append(d)
                    continue
                s1, e1, s2, e2 = cur[:4]
                s.alns.append(ImpAln(r, q, min(s1, e1), max(s1, e1), min(s2, e2), max(s2, e2),
                                     "+" if (s2 <= e2) == (s1 <= e1) else "-", cur[4], ind, tuple(cur)))
                cur = None
    names = [genome_label(x) if x else None for x in (s.files + [None, None])[:2]]
    return [(names[0], names[1], s)]


def read_paf_imp(path):
    s, n_cg = AlnSet(), 0
    with open_text(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            t = line.rstrip("\r\n").split("\t")
            if len(t) < 12:
                continue
            try:
                ql, qs, qe, tl, ts, te, nm, bl = (int(t[1]), int(t[2]), int(t[3]), int(t[6]), int(t[7]), int(t[8]),
                                                  int(t[9]), int(t[10]))
            except ValueError:
                continue
            if qe <= qs or te <= ts:
                continue
            tags = dict((x[:2], x[5:]) for x in t[12:] if len(x) > 5 and x[2] == ":" and x[4] == ":")
            ind = None
            if "cg" in tags:
                try:
                    ops = parse_cigar(tags["cg"])
                    rsp, qsp, _, _ = cigar_spans(ops)
                    if rsp == te - ts and qsp == qe - qs:
                        ind, n_cg = cigar_indels(ops), n_cg + 1
                except ValueError:
                    ind = None
            err = int(tags["NM"]) if "NM" in tags and tags["NM"].isdigit() else max(0, bl - nm)
            if ind is None:
                s.base_level = False
            s.rlens.setdefault(t[5], tl)
            s.qlens.setdefault(t[0], ql)
            s.alns.append(ImpAln(t[5], t[0], ts + 1, te, qs + 1, qe, "-" if t[4] == "-" else "+", err, ind))
    if not s.base_level:
        s.notes.append("PAF without the cg:Z tag for %d of %d alignments (minimap2 -c adds it): coordinates only"
                       % (len(s.alns) - n_cg, len(s.alns)))
    return [(None, None, s)]


def sam_aln(s, rname, pos, qname, flag, ops, tags):
    """one mapped SAM / BAM record -> alignment"""
    rsp, qsp, qlen, lead = cigar_spans(ops)
    if rsp <= 0 or qsp <= 0:
        return
    if flag & 16:                                # query reverse complemented: back to its forward strand
        qs, qe = qlen - lead - qsp + 1, qlen - lead
    else:
        qs, qe = lead + 1, lead + qsp
    if qlen > s.qlens.get(qname, 0):
        s.qlens[qname] = qlen
    ind = cigar_indels(ops)
    if "NM" in tags and tags["NM"] is not None:
        err = int(tags["NM"])
    elif any(op in "=X" for _, op in ops):
        err = sum(n for n, op in ops if op in "XID")
    else:
        err = sum(n for n, op in ops if op in "ID")
        s.no_nm = getattr(s, "no_nm", 0) + 1
    s.alns.append(ImpAln(rname, qname, pos, pos + rsp - 1, qs, qe, "-" if flag & 16 else "+", err, ind))


def read_sam_imp(path):
    s = AlnSet()
    with open_text(path) as f:
        for line in f:
            if line.startswith("@"):
                if line.startswith("@SQ"):
                    d = dict((x[:2], x[3:]) for x in line.rstrip("\r\n").split("\t")[1:])
                    if "SN" in d and "LN" in d:
                        s.rlens[d["SN"]] = int(d["LN"])
                continue
            t = line.rstrip("\r\n").split("\t")
            if len(t) < 11:
                continue
            try:
                flag, pos = int(t[1]), int(t[3])
            except ValueError:
                continue
            if flag & 4 or t[2] == "*" or t[5] == "*":
                continue
            tags = {}
            for x in t[11:]:
                if x.startswith("NM:i:"):
                    tags["NM"] = int(x[5:])
            sam_aln(s, t[2], pos, t[0], flag, parse_cigar(t[5]), tags)
    sam_notes(s)
    return [(None, None, s)]


def sam_notes(s):
    for a in s.alns:                     # references without @SQ lines: lengths from the coordinates
        if a.r not in s.rlens:
            s.estimated = True
            s.rlens[a.r] = a.re
        elif a.re > s.rlens[a.r]:
            s.rlens[a.r] = a.re
    if getattr(s, "no_nm", 0):
        s.notes.append("%d alignments without the NM tag: mismatches unknown (identity from the indels only)" % s.no_nm)


BAM_TAG = {"c": ("<b", 1), "C": ("<B", 1), "s": ("<h", 2), "S": ("<H", 2), "i": ("<i", 4), "I": ("<I", 4), "f": ("<f", 4)}


def bam_tags(rec, off, want):
    res = {}
    n = len(rec)
    while off + 3 <= n:
        tag, typ = rec[off:off + 2].decode("ascii", "replace"), chr(rec[off + 2])
        off += 3
        if typ in BAM_TAG:
            fmt, size = BAM_TAG[typ]
            if tag in want:
                res[tag] = struct.unpack_from(fmt, rec, off)[0]
            off += size
        elif typ == "A":
            off += 1
        elif typ in "ZH":
            off = rec.index(b"\0", off) + 1
        elif typ == "B":
            sub = chr(rec[off])
            cnt = struct.unpack_from("<i", rec, off + 1)[0]
            off += 5
            fmt, size = BAM_TAG[sub]
            if tag in want:
                res[tag] = struct.unpack_from("<%d%s" % (cnt, fmt[1]), rec, off)
            off += cnt * size
        else:
            break
    return res


def read_bam_imp(path):
    s = AlnSet()
    with gzip.open(path, "rb") as f:
        if f.read(4) != b"BAM\x01":
            raise ValueError("not a BAM file")
        lt = struct.unpack("<i", f.read(4))[0]
        f.read(lt)
        refs = []
        for _ in range(struct.unpack("<i", f.read(4))[0]):
            ln = struct.unpack("<i", f.read(4))[0]
            name = f.read(ln)[:-1].decode("utf-8", "replace")
            s.rlens[name] = struct.unpack("<i", f.read(4))[0]
            refs.append(name)
        while True:
            b = f.read(4)
            if len(b) < 4:
                break
            rec = f.read(struct.unpack("<i", b)[0])
            refid, pos, lrn, _, _, ncig, flag, lseq = struct.unpack_from("<iiBBHHHi", rec, 0)
            off = 32
            qname = rec[off:off + lrn - 1].decode("utf-8", "replace")
            off += lrn
            cig = struct.unpack_from("<%dI" % ncig, rec, off)
            off += 4 * ncig + (lseq + 1) // 2 + lseq
            if flag & 4 or refid < 0 or not ncig:
                continue
            tags = bam_tags(rec, off, ("NM", "CG"))
            ops = [(c >> 4, "MIDNSHP=X"[c & 15]) for c in cig]
            if "CG" in tags and len(ops) == 2 and ops[0][1] == "S" and ops[1][1] == "N":
                ops = [(c >> 4, "MIDNSHP=X"[c & 15]) for c in tags["CG"]]     # long CIGAR (> 65535 operations)
            sam_aln(s, refs[refid], pos + 1, qname, flag, ops, tags)
    sam_notes(s)
    return [(None, None, s)]


def maf_pair(sets, ref, row, split):
    """one row of a MAF block against the first (reference) row"""
    rsrc, rst, rsz, rstr, rlen, rt = ref[1], int(ref[2]), int(ref[3]), ref[4], int(ref[5]), ref[6]
    qsrc, qst, qsz, qstr, qlen, qt = row[1], int(row[2]), int(row[3]), row[4], int(row[5]), row[6]
    if rstr == "-":                      # the reference on its forward strand
        rt, qt = rt[::-1], qt[::-1]
        rstr, qstr = "+", "+" if qstr == "-" else "-"
        rst, qst = rlen - rst - rsz, qlen - qst - qsz
    if split:
        gr, rn = rsrc.split(".", 1) if "." in rsrc else (rsrc, rsrc)
        gq, qn = qsrc.split(".", 1) if "." in qsrc else (qsrc, qsrc)
    else:
        gr = gq = None
        rn, qn = rsrc, qsrc
    s = sets.get((gr, gq))
    if s is None:
        s = sets[(gr, gq)] = AlnSet()
    s.rlens.setdefault(rn, rlen)
    s.qlens.setdefault(qn, qlen)
    ind, since, err, nr, nq = [], 0, 0, 0, 0
    first = last = None
    for k in range(len(rt)):             # the aligned part: from the first to the last column with both bases
        if rt[k] != "-" and qt[k] != "-":
            if first is None:
                first = k
            last = k
    if first is None:
        return
    for k in range(first, last + 1):
        a, b = rt[k], qt[k]
        if a == "-" and b == "-":
            continue
        if a == "-":
            ind.append(-(since + 1))
            since, err, nq = 0, err + 1, nq + 1
        elif b == "-":
            ind.append(since + 1)
            since, err, nr = 0, err + 1, nr + 1
        else:
            since, nr, nq = since + 1, nr + 1, nq + 1
            if a.upper() != b.upper() or a in "Nn":
                err += 1
    r0 = rst + sum(1 for c in rt[:first] if c != "-")
    q0 = qst + sum(1 for c in qt[:first] if c != "-")
    rs, re_ = r0 + 1, r0 + nr
    if qstr == "+":
        qs, qe = q0 + 1, q0 + nq
    else:
        qs, qe = qlen - (q0 + nq) + 1, qlen - q0
    s.alns.append(ImpAln(rn, qn, rs, re_, qs, qe, "+" if qstr == "+" else "-", err, ind))


def read_maf_imp(path, split=None):
    """MAF: each row of a block against its first row. Several genomes in the blocks (more than 2 rows, or split):
    source names GENOME.SEQUENCE (multiz, Cactus)"""
    sets = {}
    blocks = []
    with open_text(path) as f:
        rows = []
        for line in f:
            if line.startswith("s "):
                rows.append(line.split())
            elif line.startswith("a") or not line.strip():
                if rows:
                    blocks.append(rows)
                rows = []
        if rows:
            blocks.append(rows)
    if split is None:
        split = any(len(b) > 2 for b in blocks)
    for rows in blocks:
        for row in rows[1:]:
            maf_pair(sets, rows[0], row, split)
    return [(gr, gq, s) for (gr, gq), s in sets.items()]


def read_blast_imp(path):
    s = AlnSet()
    s.base_level = False
    with open_text(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            t = line.rstrip("\r\n").split("\t")
            if len(t) < 12:
                continue
            try:
                pid, ln, qs, qe, ss, se = float(t[2]), int(t[3]), int(t[6]), int(t[7]), int(t[8]), int(t[9])
            except ValueError:
                continue
            strand = "+" if (ss <= se) == (qs <= qe) else "-"
            a = ImpAln(t[1], t[0], min(ss, se), max(ss, se), min(qs, qe), max(qs, qe), strand,
                       int(round(ln * (1 - pid / 100.0))), None)
            s.alns.append(a)
            s.rlens[a.r] = max(s.rlens.get(a.r, 0), a.re)
            s.qlens[a.q] = max(s.qlens.get(a.q, 0), a.qe)
    s.estimated = True
    s.notes.append("BLAST tabular: coordinates only; sequence lengths from the FASTA files (--genome), or estimated")
    return [(None, None, s)]


def read_alignments(path, fmt=None):
    """(format, [(reference genome, query genome, AlnSet)]); genome names None when the file does not tell"""
    fmt = fmt or sniff_alignment(path)
    reader = {"delta": read_delta_imp, "paf": read_paf_imp, "sam": read_sam_imp, "bam": read_bam_imp,
              "maf": read_maf_imp, "blast": read_blast_imp}.get(fmt)
    if reader is None:
        raise ValueError("unknown format %s" % fmt)
    return fmt, reader(path)


def names_from_file(path):
    """genome names from an alignment file name: A_vs_B.paf, A-vs-B.sam, A.vs.B.maf, A__B.delta, A_to_B.bam"""
    b = os.path.basename(path)
    b = re.sub(r"(\.gz)?$", "", b)
    b = re.sub(r"\.(delta|paf|sam|bam|maf|m8|blast\w*|tsv|txt|out|filter)$", "", b, flags=re.I)
    b = re.sub(r"\.(delta|paf|sam|bam|maf|filter)$", "", b, flags=re.I)
    m = re.match(r"^(.+?)(?:[._-]vs[._-]|__|[._-]to[._-]|[._-]on[._-])(.+)$", b, flags=re.I)
    if not m:
        return None, None
    clean = lambda x: re.sub(r"[^A-Za-z0-9_.-]", "_", x).strip("._") or None
    return clean(m.group(1)), clean(m.group(2))


def imp_to_aln(a):
    ln = max(a.re - a.rs + 1, a.qe - a.qs + 1)
    return Aln(a.r, a.q, a.rs, a.re, a.qs, a.qe, a.strand, 100.0 * (1.0 - float(a.err) / ln) if ln > 0 else 0.0)


def write_delta(path, sets, rfa, qfa, rlens, qlens):
    """delta file of the alignments of a pair (several sets: merged)"""
    kinds = set(s.kind for s in sets)
    if len(kinds) > 1:
        raise ValueError("NUCMER and PROMER alignments of the same pair")
    by = {}
    order = []
    for s in sets:
        for a in s.alns:
            k = (a.r, a.q)
            if k not in by:
                by[k] = []
                order.append(k)
            by[k].append(a)
    with open(path + ".tmp", "w") as f:
        f.write("%s %s\n%s\n" % (rfa, qfa, kinds.pop() if kinds else "NUCMER"))
        for k in order:
            f.write(">%s %s %d %d\n" % (k[0], k[1], rlens[k[0]], qlens[k[1]]))
            for a in by[k]:
                if a.raw:
                    f.write("%d %d %d %d %d %d %d\n" % a.raw)
                else:
                    s2, e2 = (a.qs, a.qe) if a.strand == "+" else (a.qe, a.qs)
                    f.write("%d %d %d %d %d %d 0\n" % (a.rs, a.re, s2, e2, a.err, a.err))
                ind = a.indels if a.indels is not None else synth_indels(a.re - a.rs + 1, a.qe - a.qs + 1)
                if ind:
                    f.write("\n".join(str(d) for d in ind))
                    f.write("\n")
                f.write("0\n")
    os.replace(path + ".tmp", path)


def parse_import_items(items):
    """FILE or REF:QRY=FILE -> [(file, ref name or None, qry name or None)]"""
    res = []
    for it in items:
        m = re.match(r"^([A-Za-z0-9_.-]+):([A-Za-z0-9_.-]+)=(.+)$", it)
        if m and not os.path.exists(it):
            res.append((m.group(3), m.group(1), m.group(2)))
        else:
            res.append((it, None, None))
    for f, _, _ in res:
        if not os.path.isfile(f):
            die("%s not found" % f)
    return res


def inspect_alignments(items, fmt=None):
    """mumsyn import --inspect: what a file holds (JSON, for the graphical interface)"""
    out = []
    for path, gr, gq in parse_import_items(items):
        rec = {"path": os.path.abspath(path)}
        try:
            fmt1, sets = read_alignments(path, fmt)
            fr, fq = names_from_file(path)
            rec["format"] = fmt1
            rec["pairs"] = []
            for r, q, s in sets:
                rec["pairs"].append({"ref": gr or r or fr, "qry": gq or q or fq, "alignments": len(s.alns),
                                     "ref_seqs": len(s.rlens), "qry_seqs": len(s.qlens), "base_level": s.base_level,
                                     "lengths": "estimated" if s.estimated else "file", "notes": s.notes,
                                     "kind": s.kind, "fasta": [f if f and os.path.isfile(f) else None
                                                               for f in (s.files + [None, None])[:2]]})
        except (ValueError, OSError, EOFError, struct.error, IndexError, UnicodeDecodeError) as e:
            rec["error"] = str(e) or e.__class__.__name__
        out.append(rec)
    return out


def do_import(args):
    """mumsyn import: synteny plots, dot plots and report from alignment files, without aligning"""
    if args.inspect:
        json.dump(inspect_alignments(args.alignments, None if args.format == "auto" else args.format), sys.stdout,
                  ensure_ascii=False)
        sys.stdout.write("\n")
        return 0
    if not args.out:
        die("-o OUT_DIR is required")
    items = parse_import_items(args.alignments)
    fastas = {}
    for g in args.genome or []:
        if "=" not in g:
            die("--genome NAME=FASTA (or NAME=FASTA.fai): %s" % g)
        n, p = g.split("=", 1)
        if not os.path.isfile(p):
            die("--genome %s: %s not found" % (n, p))
        fastas[n] = os.path.abspath(p)
    pairs = {}                                   # (ref genome, query genome) -> [AlnSet]
    porder, gorder = [], []
    for path, gr, gq in items:
        fmt, sets = read_alignments(path, None if args.format == "auto" else args.format)
        fr, fq = names_from_file(path)
        n = sum(len(s.alns) for _, _, s in sets)
        log("%s: %s, %d alignment%s" % (path, fmt, n, "" if n == 1 else "s"))
        for r, q, s in sets:
            a, b = gr or r or fr, gq or q or fq
            if not a or not b:
                die("%s: the genome names are not in the file: give them as REF:QRY=%s (REF the reference / target "
                    "genome of the alignments, QRY the query)" % (path, path))
            if a == b:
                die("%s: the same name %s for both genomes: give them as REF:QRY=%s" % (path, a, path))
            for note in s.notes:
                log("%s (%s vs %s): %s" % (path, a, b, note))
            if not s.alns:
                log("warning: %s: no alignment of %s vs %s" % (path, a, b))
                continue
            if (a, b) not in pairs:
                pairs[(a, b)] = []
                porder.append((a, b))
            pairs[(a, b)].append(s)
            for nm, ff in ((a, (s.files + [None, None])[0]), (b, (s.files + [None, None])[1])):
                if nm not in gorder:
                    gorder.append(nm)
                if nm not in fastas and ff and os.path.isfile(ff) and fmt == "delta":
                    fastas[nm] = os.path.abspath(ff)       # the FASTA file named in the delta header
    if not pairs:
        die("no alignment in the files")
    for n in fastas:
        if n not in gorder:
            die("--genome %s: no alignment file of this genome (%s)" % (n, ", ".join(gorder)))
    # the sequences of each genome: FASTA (or .fai) when given, else the ones of the alignment files
    genomes = []
    for nm in gorder:
        seen = {}
        est = False
        for (a, b), L in pairs.items():
            for s in L:
                if a == nm:
                    for k, v in s.rlens.items():
                        seen[k] = max(seen.get(k, 0), v)
                    est = est or s.estimated
                if b == nm:
                    for k, v in s.qlens.items():
                        seen[k] = max(seen.get(k, 0), v)
                    est = est or s.estimated
        g = {"name": nm, "path": None}
        if nm in fastas:
            p = fastas[nm]
            if p.endswith(".fai"):
                with open(p) as f:
                    g["seqs"] = [(t[0], int(t[1])) for t in (l.split("\t") for l in f) if len(t) >= 2]
                fa = p[:-4]
                g["path"] = fa if os.path.isfile(fa) else None
            else:
                g["path"] = p
                g["seqs"] = index_fasta(p)
            have = dict(g["seqs"])
            miss = [k for k in seen if k not in have]
            if miss:
                die("%s: %d sequence%s of the alignments not in %s (e.g. %s): wrong FASTA file?"
                    % (nm, len(miss), "" if len(miss) == 1 else "s", p, ", ".join(miss[:3])))
            bad = [k for k in seen if not est and seen[k] != have[k]]
            if bad:
                log("warning: %s: lengths of %d sequences differ between the alignments and %s (e.g. %s: %d / %d)"
                    % (nm, len(bad), p, bad[0], seen[bad[0]], have[bad[0]]))
        else:
            g["seqs"] = sorted(seen.items(), key=lambda t: natural_key(t[0]))
            log("%s: no FASTA file: the %d sequence%s of the alignment files%s" % (
                nm, len(seen), "" if len(seen) == 1 else "s", ", lengths estimated from the coordinates" if est else ""))
        g["lens"] = dict(g["seqs"])
        genomes.append(g)
    out = os.path.abspath(args.out)
    os.makedirs(os.path.join(out, "pairs"), exist_ok=True)
    known = known_files(out)
    inputs = [dict(file_record(p, known.get(os.path.abspath(p))), kind="alignments") for p, _, _ in items]
    for g in genomes:
        if g.get("path") and os.path.isfile(g["path"]):
            g["file"] = file_record(g["path"], known.get(os.path.abspath(g["path"])))
            inputs.append(dict(g["file"], genome=g["name"]))
    man = RunManifest(out, "import", inputs, run_options(args))
    try:
        gby = dict((g["name"], g) for g in genomes)
        coords_only = []
        cfg = {"filter": args.filter, "min_identity": args.min_identity, "min_aln_len": args.min_aln_len,
               "delta_filter": find_tool("delta-filter")}
        for a, b in porder:
            sets = pairs[(a, b)]
            pre = pair_prefix(out, a, b)
            for s in sets:                       # sequences shown with their full length
                for k in s.rlens:
                    s.rlens[k] = gby[a]["lens"].get(k, s.rlens[k])
                for k in s.qlens:
                    s.qlens[k] = gby[b]["lens"].get(k, s.qlens[k])
            rl, ql = {}, {}
            for s in sets:
                rl.update(s.rlens)
                ql.update(s.qlens)
            write_delta(pre + ".delta", sets, gby[a]["path"] or a, gby[b]["path"] or b, rl, ql)
            if not all(s.base_level for s in sets):
                coords_only.append([a, b])
                with open(pre + ".coords_only", "w") as f:
                    f.write("alignments without base-level path: positions inside them are estimated\n")
            elif os.path.isfile(pre + ".coords_only"):
                os.remove(pre + ".coords_only")
            steps = []
            with open(pre + ".log", "w") as lf:
                rc = run_filter(cfg, pre + ".delta", pre + ".filter.delta", lf, steps)
            write_pair_record(pre, {"pair": [a, b], "method": "import", "status": "done" if rc == 0 else "failed",
                                    "inputs": [x for x in inputs if x.get("kind") == "alignments"], "steps": steps,
                                    "coords_only": not all(s.base_level for s in sets)})
            if rc != 0:
                die("delta-filter failed for %s vs %s (see %s.log)" % (a, b, pre))
            n0 = sum(len(s.alns) for s in sets)
            n1 = len(parse_delta(pre + ".filter.delta"))
            log("%s vs %s: %d alignment%s, %d after delta-filter%s" % (a, b, n0, "" if n0 == 1 else "s", n1,
                                                                        " -" + args.filter if args.filter != "none" else ""))
        order = args.order.split(",") if args.order else gorder
        state = {"version": VERSION, "method": "import", "genomes": genomes, "pairs": [list(p) for p in porder],
                 "run": {"imported": [os.path.abspath(p) for p, _, _ in items], "filter": args.filter,
                         "min_identity": args.min_identity, "min_aln_len": args.min_aln_len, "coords_only": coords_only}}
        with open(os.path.join(out, "mumsyn.json"), "w") as f:
            json.dump(state, f, indent=1)
        args.out = out
        if not args.order:
            args.order = ",".join(order)
        with man.stage("plots"):
            do_plot(args, state)
    except BaseException as e:
        man.finish("interrupted" if isinstance(e, KeyboardInterrupt) else "failed", [("", out)])
        raise
    man.finish("done", [("", out)])
    return 0


# ---------------------------------------------------------------------------
# Syntenic regions (mumsyn extract): a region of one genome (or a synteny
# block), its counterparts in the other genomes through the filtered
# alignments of the pairs (positions with the indels), through a third genome
# when two genomes were not aligned together, and their sequences.
# ---------------------------------------------------------------------------
class DotSource(object):
    """the alignments of a delta file for the window queries of the dot plot pages served by mumsyn-gui (pages
    holding only some of the alignments): sorted by start on each sequence of each genome"""

    def __init__(self, path):
        self.alns = parse_delta(path)
        self._by = {}

    def _side(self, ref):
        if ref not in self._by:
            by = defaultdict(list)
            for a in self.alns:
                by[a.r if ref else a.q].append(a)
            idx = {}
            for seq, L in by.items():
                L.sort(key=(lambda a: a.rs) if ref else (lambda a: a.qs))
                idx[seq] = ([a.rs if ref else a.qs for a in L], L, max((a.rlen if ref else a.qlen) for a in L))
            self._by[ref] = idx
        return self._by[ref]

    def query(self, xr, yr, swap=False, min_len=0, min_idy=0.0, limit=400000):
        """the alignments crossing the sequence ranges xr of the x axis and yr of the y axis ([(seq, start, end)],
        1-based; x: the reference, the query when swap) and passing the filters of the plot (dot_segments):
        {"names", "recs": [r, rs, re, q, qs, qe, forward, identity x 100] for each}, or {"over": count} when more
        than limit"""
        X = self._side(not swap)
        ywant = defaultdict(list)
        for seq, s0, e0 in yr:
            ywant[seq].append((int(s0), int(e0)))
        seen, out = set(), []
        for seq, s0, e0 in xr:
            if seq not in X:
                continue
            s0, e0 = int(s0), int(e0)
            starts, L, mx = X[seq]
            for a in L[bisect.bisect_left(starts, s0 - mx):bisect.bisect_right(starts, e0)]:
                xe = a.qe if swap else a.re
                if xe < s0 or a.rlen < min_len or a.idy < min_idy or id(a) in seen:
                    continue
                ys, ye, ysq = (a.rs, a.re, a.r) if swap else (a.qs, a.qe, a.q)
                if not any(ys <= e1 and ye >= s1 for s1, e1 in ywant.get(ysq, ())):
                    continue
                seen.add(id(a))
                out.append(a)
        if len(out) > limit:
            return {"over": len(out)}
        names, nid, recs = [], {}, []

        def ni(n):
            if n not in nid:
                nid[n] = len(names)
                names.append(n)
            return nid[n]
        for a in out:
            recs += [ni(a.r), a.rs, a.re, ni(a.q), a.qs, a.qe, 1 if a.strand == "+" else 0, int(round(a.idy * 100))]
        return {"names": names, "recs": recs, "n": len(out)}


def delta_is_approx(path):
    """the alignments of a delta file have no base-level path (imported coordinates: positions inside them are
    estimated): a PAIR.coords_only file next to it, or the coords_only pairs of the mumsyn.json of its result"""
    pre = re.sub(r"(\.filter)?\.delta$", "", path)
    if os.path.isfile(pre + ".coords_only"):
        return True
    st = read_json(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(path))), "mumsyn.json"))
    name = os.path.basename(pre)
    for p in ((st or {}).get("run") or {}).get("coords_only") or [] if isinstance(st, dict) else []:
        if len(p) == 2 and "%s__%s" % tuple(p) == name:
            return True
    return False


class PairMap(object):
    """the alignments of a delta file indexed on both genomes; the indels of an alignment are read the first
    time it is used (DeltaAln)"""

    def __init__(self, path):
        self.path = path
        self.approx = delta_is_approx(path)     # no base-level path: positions inside the alignments are estimated
        self.heads = []                         # (r, q, s1, e1, s2, e2, err, offset of its first delta)
        self.lens = ({}, {})
        self.full = {}
        by = ({}, {})
        r = q = None
        with open(path, "rb") as f:
            off = len(f.readline())
            off += len(f.readline())
            for line in f:
                n = len(line)
                if line[:1] == b">":
                    p = line[1:].split()
                    r, q = p[0].decode("utf-8", "replace"), p[1].decode("utf-8", "replace")
                    if len(p) >= 4:
                        self.lens[0][r], self.lens[1][q] = int(p[2]), int(p[3])
                elif b" " in line:
                    p = line.split()
                    if len(p) == 7:
                        s1, e1, s2, e2, err = int(p[0]), int(p[1]), int(p[2]), int(p[3]), int(p[4])
                        i = len(self.heads)
                        self.heads.append((r, q, s1, e1, s2, e2, err, off + n))
                        by[0].setdefault(r, []).append((min(s1, e1), max(s1, e1), i))
                        by[1].setdefault(q, []).append((min(s2, e2), max(s2, e2), i))
                off += n
        self.by = ({}, {})
        for side in (0, 1):
            for s, L in by[side].items():
                L.sort()
                pm, m = [], 0
                for t in L:
                    m = max(m, t[1])
                    pm.append(m)
                self.by[side][s] = ([t[0] for t in L], L, pm)

    def overlapping(self, on_ref, seq, x0, x1):
        """indexes of the alignments overlapping seq:x0-x1 (reference side or query side)"""
        e = self.by[0 if on_ref else 1].get(seq)
        if not e:
            return []
        starts, L, pm = e
        i = bisect.bisect_right(starts, x1) - 1
        res = []
        while i >= 0 and pm[i] >= x0:
            if L[i][1] >= x0:
                res.append(L[i][2])
            i -= 1
        res.reverse()
        return res

    def alns(self, idx):
        """DeltaAln of these alignments"""
        need = [i for i in idx if i not in self.full]
        if need:
            if len(self.full) > 50000:
                self.full.clear()
            with open(self.path, "rb") as f:
                for i in sorted(need):
                    r, q, s1, e1, s2, e2, err, off = self.heads[i]
                    f.seek(off)
                    ds = []
                    while True:
                        line = f.readline()
                        if not line:
                            break
                        d = int(line)
                        if d == 0:
                            break
                        ds.append(d)
                    self.full[i] = DeltaAln(r, q, s1, e1, s2, e2, err, ds)
        return [self.full[i] for i in idx]

    def links(self, ra, rb):
        """alignments between the window ra = (seq, start, end) of the reference genome and the window rb of
        the query genome, clipped to both (positions through the indels): [(rs, re, qs, qe, strand,
        identity)], qs the query position facing rs (qs > qe on the other strand)"""
        idx = [i for i in self.overlapping(True, ra[0], ra[1], ra[2])
               if self.heads[i][1] == rb[0] and max(self.heads[i][4:6]) >= rb[1] and min(self.heads[i][4:6]) <= rb[2]]
        res = []
        for a in self.alns(idx):
            x0, x1 = max(a.s1, ra[1]), min(a.e1, ra[2])
            if x1 < x0:
                continue
            y0, y1 = a.ref_to_qry(x0), a.ref_to_qry(x1)
            lo, hi = rb[1], rb[2]
            if not a.reverse():
                if y0 < lo:
                    x0, y0 = a.qry_to_ref(lo), lo
                if y1 > hi:
                    x1, y1 = a.qry_to_ref(hi), hi
            else:
                if y0 > hi:
                    x0, y0 = a.qry_to_ref(hi), hi
                if y1 < lo:
                    x1, y1 = a.qry_to_ref(lo), lo
            if x1 < x0 or min(y0, y1) > hi or max(y0, y1) < lo:
                continue
            res.append((x0, x1, y0, y1, "-" if a.reverse() else "+", round(a.idy, 2)))
        return res


def map_interval(pm, on_ref, seq, x0, x1, gap=None):
    """counterparts of seq:x0-x1 in the other genome of a pair (PairMap): the alignments clipped to the
    interval, positions mapped through their indels, grouped by sequence and strand (a new group after a gap
    larger than max(20 kb, half the interval)), most aligned bases first:
    [{seq, start, end, strand, aligned, identity, alignments}]"""
    gap = gap if gap is not None else max(20000, (x1 - x0 + 1) // 2)
    parts = defaultdict(list)
    idx = pm.overlapping(on_ref, seq, x0, x1)
    for i, a in zip(idx, pm.alns(idx)):
        lo, hi = (a.s1, a.e1) if on_ref else (min(a.s2, a.e2), max(a.s2, a.e2))
        c0, c1 = max(x0, lo), min(x1, hi)
        if c1 < c0:
            continue
        y0, y1 = (a.ref_to_qry(c0), a.ref_to_qry(c1)) if on_ref else (a.qry_to_ref(c0), a.qry_to_ref(c1))
        parts[(a.q if on_ref else a.r, "-" if a.reverse() else "+")].append(
            (min(y0, y1), max(y0, y1), c1 - c0 + 1, a.idy, i))
    res = []
    for (sq, strand), L in parts.items():
        L.sort()
        cur = None
        for lo, hi, n, idy, i in L:
            if cur is None or lo - cur["end"] > gap:
                cur = {"seq": sq, "strand": strand, "start": lo, "end": hi, "aligned": 0, "wid": 0.0,
                       "alignments": 0, "_idx": []}
                res.append(cur)
            cur["end"] = max(cur["end"], hi)
            cur["aligned"] += n
            cur["wid"] += n * idy
            cur["alignments"] += 1
            cur["_idx"].append(i)
    for r in res:
        r["identity"] = round(r.pop("wid") / r["aligned"], 2) if r["aligned"] else 0.0
    res.sort(key=lambda r: -r["aligned"])
    return res


def run_pairs(out, state, raw=False):
    """{(A, B): filtered delta file} of a result directory (raw: the delta files before delta-filter, with all the
    copies of duplicated and repeated segments)"""
    res = {}
    for a, b in state["pairs"]:
        f = pair_prefix(out, a, b) + ".filter.delta"
        if raw and os.path.isfile(pair_prefix(out, a, b) + ".delta"):
            f = pair_prefix(out, a, b) + ".delta"
        if os.path.isfile(f):
            res[(a, b)] = f
    return res


AMBIGUOUS_FRAC = 0.9      # another counterpart with this fraction of the aligned bases of the main one: ambiguous


def flank_anchors(pm, on_ref, seq, x0, x1, F):
    """the unique anchors of the two flanks (F bases on each side) of seq:x0-x1 in the other genome of a pair:
    {"left"|"right": main counterpart of the flank, if it holds at least 20%% of the flank and twice the aligned
    bases of the next one; None: no unique anchor; missing: no flank (end of the sequence)}"""
    ln = pm.lens[0 if on_ref else 1].get(seq)
    res = {}
    for side, lo, hi in (("left", max(1, x0 - F), x0 - 1), ("right", x1 + 1, min(ln, x1 + F) if ln else x1 + F)):
        if hi < lo:
            continue
        h = map_interval(pm, on_ref, seq, lo, hi)
        res[side] = h[0] if h and h[0]["aligned"] >= 0.2 * (hi - lo + 1) and \
            (len(h) == 1 or h[1]["aligned"] * 2 <= h[0]["aligned"]) else None
    return res


def flank_support(h, anchors, gap):
    """the flanks whose unique anchor lies next to the counterpart h (same sequence and strand, on the side the
    strand expects, at most gap bases away): both, left, right, none ("-" when the region has no flank)"""
    if not anchors:
        return "-"
    ok = []
    for side in ("left", "right"):
        a = anchors.get(side)
        if not a or a["seq"] != h["seq"] or a["strand"] != h["raw_strand"]:
            continue
        before = (side == "left") == (h["raw_strand"] == "+")       # the anchor is expected before h
        d = h["start"] - a["end"] if before else a["start"] - h["end"]
        if -gap <= d <= gap:
            ok.append(side)
    return "both" if len(ok) == 2 else ok[0] if ok else "none"


def project_region(pairs, names, sources, min_frac=0.1, maps=None, keep_idx=False, flank=None):
    """the counterparts of the source regions [{genome, seq, start, end, strand}] in the other genomes
    (names): from genome to genome through the alignments of the pairs {(A, B): delta}, each genome from the
    genome already placed with the most aligned bases; the main counterpart of a genome is the one with the
    most aligned bases, the others are kept when they have min_frac of its aligned bases.
    -> [{genome, seq, start, end, strand (relative to the first source), aligned, coverage (%% of the region
    it was mapped from), identity, alignments, role (source, main, other), via (genomes in between),
    from, approx (positions estimated: alignments without base-level path on the way), status (of the genome:
    unique, split: other counterparts, ambiguous: another one with AMBIGUOUS_FRAC of the aligned bases of the main
    one), flanks (counterparts of the source genome: the flanks of the region anchored next to it: both, left,
    right, none)}] in the order of names, and the genomes without counterpart. keep_idx: the counterparts keep the
    alignments they come from (_f: delta file, _on_ref: mapped from its reference genome, _idx: alignments).
    flank: length of the flanks (default: the region length, 10 kb to 50 kb)"""
    maps = {} if maps is None else maps
    nbr = defaultdict(list)
    for (a, b), f in pairs.items():
        nbr[a].append((b, f, True))
        nbr[b].append((a, f, False))
    res, seen, level = [], set(), []
    for s in sources:
        r = dict(s)
        r.setdefault("strand", "+")
        r.update(role="source", via=[], coverage=None, alignments=None, approx=False, status=None, flanks=None)
        r.setdefault("aligned", None)
        r.setdefault("identity", None)
        r["from"] = None
        res.append(r)
        seen.add(r["genome"])
        level.append((r["genome"], r["seq"], r["start"], r["end"], r["strand"], [], False))
    while level:
        cand = {}
        for g, sq, x0, x1, st, path, apx in level:
            for y, f, on_ref in nbr[g]:
                if y in seen:
                    continue
                if f not in maps:
                    maps[f] = PairMap(f)
                hits = map_interval(maps[f], on_ref, sq, x0, x1)
                if not hits:
                    continue
                if y in cand and cand[y][0][0]["aligned"] >= hits[0]["aligned"]:
                    continue
                top = hits[0]["aligned"]
                hits = [h for h in hits if h["aligned"] >= min_frac * top]
                anchors = None
                if not path:                    # flanks of the source region, anchored in this genome
                    F = flank or max(10000, min(50000, x1 - x0 + 1))
                    anchors = flank_anchors(maps[f], on_ref, sq, x0, x1, F)
                for k, h in enumerate(hits):
                    h["raw_strand"] = h["strand"]
                    h["flanks"] = flank_support(h, anchors, (flank or max(10000, min(50000, x1 - x0 + 1))) + 5000) \
                        if anchors is not None else "-"
                    h["strand"] = "+" if (h["strand"] == "+") == (st == "+") else "-"
                    h.update(genome=y, role="main" if k == 0 else "other", via=list(path), coverage=round(
                        100.0 * h["aligned"] / (x1 - x0 + 1), 1), _f=f, _on_ref=on_ref, approx=apx or maps[f].approx)
                    h["from"] = g
                cand[y] = (hits, path)
        level = []
        for y in sorted(cand, key=lambda n: names.index(n) if n in names else len(names)):
            hits, path = cand[y]
            st = "unique" if len(hits) == 1 else "ambiguous" if any(
                h["aligned"] >= AMBIGUOUS_FRAC * hits[0]["aligned"] for h in hits[1:]) else "split"
            for h in hits:
                h["status"] = st
                h.pop("raw_strand", None)
            res.extend(hits)
            seen.add(y)
            m = hits[0]
            level.append((y, m["seq"], m["start"], m["end"], m["strand"], path + [y], m["approx"]))
    pos = dict((n, i) for i, n in enumerate(names))
    rank = {"source": 0, "main": 1, "other": 2}
    res.sort(key=lambda r: (pos.get(r["genome"], len(names)), rank[r["role"]], -(r["aligned"] or 0)))
    for r in res:
        r["length"] = r["end"] - r["start"] + 1
        if not keep_idx:
            for k in ("_idx", "_f", "_on_ref"):
                r.pop(k, None)
    return res, [n for n in names if n not in seen]


def read_block(path, k):
    """K-th synteny block (1-based) of a blocks.tsv file"""
    rows = []
    if os.path.isfile(path):
        with open(path) as fh:
            rows = [l.rstrip("\n").split("\t") for l in fh if not l.startswith("#") and l.strip()]
    if not 1 <= k <= len(rows):
        raise ValueError("block %d: %d blocks in %s" % (k, len(rows), path))
    return rows[k - 1]


def block_sources(a, b, t):
    """the two sides of a synteny block (a row of blocks.tsv) as source regions"""
    al = int(t[8]) if len(t) > 8 else None
    idy = float(t[9]) if len(t) > 9 else None
    return [{"genome": a, "seq": t[0], "start": int(t[1]), "end": int(t[2]), "strand": "+", "aligned": al,
             "identity": idy},
            {"genome": b, "seq": t[3], "start": int(t[4]), "end": int(t[5]), "strand": t[6], "aligned": al,
             "identity": idy}]


def parse_region(spec, lens_of):
    """GENOME:SEQ:START-END or GENOME:SEQ (a sequence name may contain ':') -> (genome, seq, start, end)"""
    if ":" not in spec:
        raise ValueError("GENOME:SEQ:START-END")
    g, rest = spec.split(":", 1)
    lens = lens_of(g)
    if lens is None:
        raise ValueError("no genome %s" % g)
    if rest in lens:
        return g, rest, 1, lens[rest]
    if ":" not in rest:
        raise ValueError("no sequence %s in %s" % (rest, g))
    seq, rg = rest.rsplit(":", 1)
    if seq not in lens:
        raise ValueError("no sequence %s in %s" % (seq, g))
    m = re.match(r"^\s*([0-9.,_]+[kKmMgG]?[bB]?)\s*(?:-|\.\.)\s*([0-9.,_]+[kKmMgG]?[bB]?)?\s*$", rg)
    if not m:
        raise ValueError("bad range %s (START-END)" % rg)
    a = parse_pos(m.group(1).replace(",", ""))
    b = parse_pos(m.group(2).replace(",", "")) if m.group(2) else lens[seq]
    a, b = min(a, b), max(a, b)
    a, b = max(1, a), min(lens[seq], b)
    if b < a:
        raise ValueError("%s: outside of %s (%d bp)" % (rg, seq, lens[seq]))
    return g, seq, a, b


def region_fasta(regs, fasta_of, flank=0, orient=True, lens_of=None):
    """FASTA records of the regions: header >GENOME|SEQ:START-END(STRAND) role ...; sequences read once per
    file (extract_regions); flank added on both sides; reverse complement of the regions on the other strand
    when orient"""
    req = defaultdict(lambda: defaultdict(list))
    spans = []
    for i, r in enumerate(regs):
        ln = (lens_of(r["genome"]) or {}).get(r["seq"]) if lens_of else None
        s0 = max(1, r["start"] - flank)
        e0 = r["end"] + flank if ln is None else min(ln, r["end"] + flank)
        spans.append((s0, e0))
        req[fasta_of(r["genome"])][r["seq"]].append((s0, e0, i))
    got = {}
    for src, rq in req.items():
        got.update(extract_regions(src, rq))
    out = []
    for i, r in enumerate(regs):
        sq = got.get(i, "")
        rc = orient and r.get("strand") == "-"
        if rc:
            sq = revcomp(sq)
        out.append((region_header(r, spans[i], rc), sq))
    return out


def region_header(r, span, rc):
    info = [r.get("role") or "region"]
    if r.get("coverage") is not None:
        info.append("coverage=%.1f%%" % r["coverage"])
    if r.get("identity") is not None:
        info.append("identity=%.2f" % r["identity"])
    if r.get("via"):
        info.append("via=" + ",".join(r["via"]))
    if rc:
        info.append("reverse_complement")
    return "%s|%s:%d-%d(%s) %s" % (r["genome"], r["seq"], span[0], span[1], "-" if rc else "+", " ".join(info))


def do_extract(args):
    """mumsyn extract: the counterparts of a region in the other genomes, and their sequences"""
    out = os.path.abspath(args.out)
    top = load_state(out)
    method = None
    if "methods" in top:
        method = args.method or top["methods"][0]
        if method not in top["methods"]:
            die("--method: no method %s (%s)" % (method, ", ".join(top["methods"])))
        out = os.path.join(out, method)
    state = load_state(out)
    gby = dict((g["name"], g) for g in state["genomes"])
    for spec in args.genome or []:
        if "=" not in spec or spec.split("=", 1)[0] not in gby:
            die("--genome NAME=FASTA (genomes: %s)" % ", ".join(gby))
        n, p = spec.split("=", 1)
        if not os.path.isfile(p):
            die("--genome %s: no file %s" % (n, p))
        gby[n] = dict(gby[n], path=os.path.abspath(p))
        gby[n].pop("aln_path", None)
    names = [g["name"] for g in state["genomes"]]
    lens = dict((n, dict(g["seqs"])) for n, g in gby.items())
    pairs = run_pairs(out, state, getattr(args, "all_alignments", False))
    if args.regions or len(args.region or []) > 1 or args.dest or args.aligned or args.by_genome or args.genome_ids:
        if args.block:
            die("--block: one synteny block at a time (not with --regions, --dest, --aligned ...)")
        if args.fasta:
            die("--fasta: a single region; the sequences of several regions go to the folder --dest "
                "(default RUN/extracted/NAME)")
        if not args.region and not args.regions:
            die("--regions FILE or --region GENOME:SEQ:START-END")
        return do_extract_batch(args, os.path.abspath(args.out), out, method, state, gby, names, lens, pairs)
    try:
        if args.block:
            m = re.match(r"^(.+):(.+):(\d+)$", args.block)
            if not m or (m.group(1), m.group(2)) not in pairs:
                die("--block A:B:K, the K-th synteny block of pairs/A__B.blocks.tsv (pairs: %s)"
                    % ", ".join("%s:%s" % p for p in pairs))
            a, b = m.group(1), m.group(2)
            sources = block_sources(a, b, read_block(pair_prefix(out, a, b) + ".blocks.tsv", int(m.group(3))))
        elif args.region:
            g, seq, s, e = parse_region(args.region[0], lens.get)
            sources = [{"genome": g, "seq": seq, "start": s, "end": e, "strand": "+"}]
        else:
            die("--region GENOME:SEQ:START-END, --regions FILE or --block A:B:K")
    except ValueError as e:
        die(("--block: %s" if args.block else "--region: %s") % e)
    regs, unreached = project_region(pairs, names, sources, args.min_frac)
    if args.fasta:
        want = [r for r in regs if r["role"] != "other" or args.all_hits]
        need_fasta([gby[n] for n in names if any(r["genome"] == n for r in want)], "--fasta",
                   "--genome NAME=FASTA")
        recs = region_fasta(want, lambda n: gby[n].get("aln_path") or gby[n]["path"], args.flank, args.orient,
                            lens.get)
        with open(args.fasta, "w") as f:
            for hd, sq in recs:
                f.write(">" + hd + "\n")
                for k in range(0, len(sq), 60):
                    f.write(sq[k:k + 60] + "\n")
        log("%d sequence%s, %s bp -> %s" % (len(recs), "" if len(recs) == 1 else "s",
                                             sum(len(s) for _, s in recs), args.fasta))
    if args.json:
        json.dump({"method": method, "sources": sources, "regions": regs, "unreached": unreached},
                  sys.stdout, ensure_ascii=False)
        sys.stdout.write("\n")
    elif not args.fasta or args.table:
        print("#genome\tseq\tstart\tend\tlength\tstrand\trole\tcoverage\tidentity\tvia\tprecision\tstatus\tflanks")
        for r in regs:
            print("\t".join(str(x) for x in (
                r["genome"], r["seq"], r["start"], r["end"], r["length"], r["strand"], r["role"],
                "-" if r["coverage"] is None else "%.1f" % r["coverage"],
                "-" if r["identity"] is None else "%.2f" % r["identity"], ",".join(r["via"]) or "-",
                "-" if r["role"] == "source" else "approximate" if r.get("approx") else "exact",
                r.get("status") or "-", r.get("flanks") or "-")))
    for n in unreached:
        log("%s: no counterpart%s" % (n, "" if any(n in p for p in pairs) else " (not aligned)"))
    return 0


# ---------------------------------------------------------------------------
# Batch extraction (mumsyn extract --regions): the regions of a list (BED, GFF3 / GTF, SEQ:START-END lines),
# the counterparts of each one in the other genomes, one FASTA file per region; with --aligned, the
# counterparts aligned to the region, the columns taken from the pairwise alignments of the result (through
# a third genome when two genomes were not aligned together; the region's bases in every column, the bases a
# genome has in more between two aligned bases as inserted columns).
# ---------------------------------------------------------------------------
GFF_NAME_KEYS = ("ID", "Name", "gene_id", "transcript_id", "gene_name", "gene", "locus_tag")
BATCH_DEFAULTS = {"min_frac": 0.1, "min_cov": 0.0, "all_hits": False, "flank": 0, "orient": True, "aligned": False,
                  "by_genome": False, "genome_ids": False, "max_bases": None, "chunk": 200 * 1000 * 1000}
TABLE_HEAD = set(["chrom", "chr", "seq", "seqid", "seqname", "sequence", "start", "end", "begin", "chromstart",
                  "chromend", "name", "region", "#chrom"])
WIN_RESERVED = set(["CON", "PRN", "AUX", "NUL"] + ["COM%d" % i for i in range(1, 10)] + ["LPT%d" % i for i in range(1, 10)])


def gff_name(col9):
    """name of a GFF3 (key=value;) or GTF (key "value";) feature: ID, Name, gene_id ..."""
    from urllib.parse import unquote
    d = {}
    for it in col9.split(";"):
        it = it.strip()
        if "=" in it:
            k, v = it.split("=", 1)
        else:
            p = it.split(None, 1)
            if len(p) < 2:
                continue
            k, v = p
        v = unquote(v.strip().strip('"'))
        if v:
            d.setdefault(k.strip(), v)
    return next((d[k] for k in GFF_NAME_KEYS if k in d), None)


def is_uint(s):
    return s.isdigit()


def open_list(path):
    """a text file of the user (gzip or not), lines decoded as UTF-8 (with or without BOM), else GB18030 (Windows in
    Chinese), else Latin-1"""
    import codecs
    import io
    with open(path, "rb") as f:
        gz = f.read(2) == b"\x1f\x8b"
    opener = gzip.open if gz else open
    with opener(path, "rb") as f:
        head = f.read(1 << 20)
    enc = "latin-1"
    for e in ("utf-8-sig", "gb18030"):
        try:
            codecs.getincrementaldecoder(e)().decode(head, final=False)
            enc = e
            break
        except UnicodeDecodeError:
            pass
    return io.TextIOWrapper(opener(path, "rb"), encoding=enc, errors="replace")


def parse_region_lines(lines, lens_of, source=None, features=("gene",), max_errors=8, allow_empty=False):
    """regions of a list, one per line:
         GENOME:SEQ:START-END [NAME]   SEQ:START-END [NAME] (genome: source)   GENOME:SEQ   SEQ
           (1-based, inclusive; 2.5M, 300k accepted; (+) / (-) after the range: strand)
         GENOME|SEQ:START-END(STRAND) ...   the FASTA headers of mumsyn extract
         SEQ START END [NAME [SCORE [STRAND]]]   BED (0-based start), genome: source
         GFF3 / GTF lines: the features of these types (default gene; all: every feature), named by their ID,
           Name, gene_id ...; genome: source
       '#' comments, track and browser lines skipped; strand -: the sequences in the orientation of the feature.
    -> [{name, genome, seq, start, end, strand, line}]; ValueError listing the bad lines"""
    feats = None if not features or "all" in features or "*" in features else set(features)
    res, errs, nerr, types, bad_seqs = [], [], 0, Counter(), Counter()

    def need_source():
        if source is None:
            raise ValueError("BED / GFF line: give the genome of the regions (--source GENOME)")
        if lens_of(source) is None:
            raise ValueError("no genome %s" % source)
        return source

    def spec_region(spec):
        if "|" in spec and lens_of(spec.split("|", 1)[0]) is not None:
            spec = spec.replace("|", ":", 1)
        first = None
        if ":" in spec and lens_of(spec.split(":", 1)[0]) is not None:
            try:
                return parse_region(spec, lens_of)
            except ValueError as e:
                first = e
        if source is None:
            raise first or ValueError("%s: write GENOME:SEQ:START-END, or give the genome of the regions (--source)"
                                      % spec)
        try:
            return parse_region(need_source() + ":" + spec, lens_of)
        except ValueError as e:
            raise first or e

    for k, line in enumerate(lines, 1):
        t = line.strip().lstrip("\ufeff")
        if t.startswith("##FASTA"):
            break
        if not t or t[0] == "#" or t.startswith(("track ", "track\t", "browser ")):
            continue
        cols = t.split("\t") if "\t" in t else t.split()
        try:
            if len(cols) >= 8 and is_uint(cols[3]) and is_uint(cols[4]) and cols[6] in ("+", "-", ".", "?"):
                types[cols[2]] += 1
                if feats is not None and cols[2] not in feats:
                    continue
                g, seq, s, e = need_source(), cols[0], int(cols[3]), int(cols[4])
                name = gff_name(cols[8]) if len(cols) > 8 else None
                strand = "-" if cols[6] == "-" else "+"
            elif len(cols) >= 3 and is_uint(cols[1]) and is_uint(cols[2]):
                g, seq, s, e = need_source(), cols[0], int(cols[1]) + 1, int(cols[2])
                name = cols[3] if len(cols) > 3 and cols[3] not in (".", "") else None
                strand = "-" if len(cols) > 5 and cols[5] == "-" else "+"
            else:
                spec, strand = cols[0].lstrip(">"), "+"
                m = re.match(r"^(.*)\(([+-])\)$", spec)
                if m:
                    spec, strand = m.group(1), m.group(2)
                try:
                    g, seq, s, e = spec_region(spec)
                except ValueError:
                    if not res and not errs and any(c.lower() in TABLE_HEAD for c in cols):
                        continue             # the header line of a table
                    raise
                name = " ".join(cols[1:]).strip() or None
                if name and "|" in spec:     # a FASTA header of mumsyn extract: its description
                    m = re.search(r"(?:^|\s)region=(\S+)", name)
                    name = m.group(1) if m else None
            lens = lens_of(g)
            if seq not in lens:
                raise ValueError("no sequence %s in %s" % (seq, g))
            if e < s:
                raise ValueError("empty interval")
            if s > lens[seq]:
                raise ValueError("%s:%d-%d: after the end of %s (%d bp)" % (seq, s, e, seq, lens[seq]))
            e = min(e, lens[seq])
            res.append({"name": name or "%s_%s_%d-%d" % (g, seq, s, e), "genome": g, "seq": seq, "start": s,
                        "end": e, "strand": strand, "line": k})
        except ValueError as ex:
            nerr += 1
            m = re.search(r"no sequence \S+ in (\S+)$", str(ex))
            if m and lens_of(m.group(1)) is not None:
                bad_seqs[m.group(1)] += 1
            if len(errs) < max_errors:
                errs.append("line %d: %s" % (k, ex))
    if nerr:
        if nerr > len(errs):
            errs.append("... %d more line%s" % (nerr - len(errs), "s" if nerr - len(errs) > 1 else ""))
        for g in bad_seqs:
            ls = list(lens_of(g))
            errs.append("sequences of %s: %s%s" % (g, ", ".join(ls[:6]), ", ..." if len(ls) > 6 else ""))
        raise ValueError("; ".join(errs))
    if not res and not (allow_empty and not types):
        if types and feats is not None:
            raise ValueError("no %s feature (types of the file: %s)" % (
                "/".join(sorted(feats)), ", ".join("%s %d" % t for t in types.most_common(6))))
        raise ValueError("no region")
    return res


def batch_file_names(names):
    """file names (without extension) of the regions: letters, digits, _ . -; unique, case ignored"""
    used, res = set(), []
    for n in names:
        b = re.sub(r"[^\w.-]+", "_", n).strip("._")[:80] or "region"
        if b.split(".")[0].upper() in WIN_RESERVED:
            b += "_"
        x, k = b, 1
        while x.lower() in used:
            k += 1
            x = "%s_%d" % (b, k)
        used.add(x.lower())
        res.append(x)
    return res


# alignment of the counterparts to a region: maps of the region's positions, as segments (s, t, n, d): the
# positions s .. s+n-1 face t, t+d, ... t+d(n-1) (d = 1 or -1)
def aln_segments(a, from_ref, lo=None, hi=None):
    """the aligned (match / mismatch) runs of a DeltaAln as segments from its reference (from_ref) or from its
    query to the other genome; only the runs overlapping lo..hi of that genome when given"""
    rev, res = a.reverse(), []
    i0, i1 = 0, len(a.rseg)
    if lo is not None:
        if from_ref:
            k0, k1, key = lo, hi, a.rseg
        elif rev:
            k0, k1, key = a.s2 - hi, a.s2 - lo, a.qseg
        else:
            k0, k1, key = lo - a.s2, hi - a.s2, a.qseg
        i0 = max(0, bisect.bisect_right(key, k0) - 1)
        i1 = bisect.bisect_right(key, k1)
    for rs, qo, n in zip(a.rseg[i0:i1], a.qseg[i0:i1], a.lens[i0:i1]):
        q0 = a.s2 - qo if rev else a.s2 + qo
        if from_ref:
            res.append((rs, q0, n, -1 if rev else 1))
        elif rev:
            res.append((q0 - n + 1, rs + n - 1, n, -1))
        else:
            res.append((q0, rs, n, 1))
    return res


def seg_norm(segs):
    """sorted by start, the overlaps cut off the later segment"""
    out, last = [], None
    for u, v, m, d in sorted(segs):
        if last is not None and u <= last:
            cut = last - u + 1
            if cut >= m:
                continue
            u, v, m = u + cut, v + d * cut, m - cut
        out.append((u, v, m, d))
        last = u + m - 1
    return out


def seg_compose(M, P):
    """M: region -> genome X, P: X -> genome Y  =>  region -> Y"""
    P = seg_norm(P)
    ends = [u + m - 1 for u, v, m, d in P]
    res = []
    for s, t, n, d in M:
        gl, gh = (t, t + n - 1) if d > 0 else (t - n + 1, t)
        i = bisect.bisect_left(ends, gl)
        while i < len(P) and P[i][0] <= gh:
            u, v, m, d2 = P[i]
            x0, x1 = max(gl, u), min(gh, u + m - 1)
            if x0 <= x1:
                if d > 0:
                    res.append((s + x0 - t, v + d2 * (x0 - u), x1 - x0 + 1, d2))
                else:
                    res.append((s + t - x1, v + d2 * (x1 - u), x1 - x0 + 1, -d2))
            i += 1
    res.sort()
    return res


def seg_chain(segs):
    """the segments of the main direction, colinear: region and genome positions both increasing (the genome
    read backwards for d = -1), overlaps cut. -> (direction, [(s, t, n)])"""
    w = {1: 0, -1: 0}
    for s, t, n, d in segs:
        w[d] += n
    sg = 1 if w[1] >= w[-1] else -1
    out, ls, lo = [], None, None
    for s, t, n, d in segs:
        if d != sg:
            continue
        o = t if sg > 0 else -t
        cut = 0
        if ls is not None:
            cut = max(0, ls - s + 1, lo - o + 1)
        if cut >= n:
            continue
        s, t, o, n = s + cut, t + sg * cut, o + cut, n - cut
        out.append((s, t, n))
        ls, lo = s + n - 1, o + n - 1
    return sg, out


def region_aln_maps(regs, maps, window):
    """for each counterpart of a region (project_region with keep_idx; regs[0] the source), the map of the
    window (seq, start, end) of the source: {index in regs: (direction, [(s, t, n)])}"""
    src = next(i for i, h in enumerate(regs) if h["role"] == "source")
    M = {regs[src]["genome"]: [(window[0], window[0], window[1] - window[0] + 1, 1)]}
    res, todo = {}, [i for i, h in enumerate(regs) if h["role"] != "source"]
    while todo:
        later = []
        for i in todo:
            h = regs[i]
            if h["from"] not in M:
                later.append(i)
                continue
            pm, Mg = maps[h["_f"]], M[h["from"]]
            lo = min(t if d > 0 else t - n + 1 for s, t, n, d in Mg) if Mg else 0
            hi = max(t + n - 1 if d > 0 else t for s, t, n, d in Mg) if Mg else -1
            P = []
            for a in pm.alns(h["_idx"]):
                P.extend(aln_segments(a, h["_on_ref"], lo, hi))
            sg, segs = seg_chain(seg_compose(Mg, P))
            if h["role"] == "main":
                M[h["genome"]] = [(s, t, n, sg) for s, t, n in segs]
            if segs:
                res[i] = (sg, segs)
        if len(later) == len(todo):
            break                 # mapped from a genome that has no map
        todo = later
    return res


def aln_span(sg, segs):
    """(lo, hi) of the bases of the genome in the alignment"""
    if sg > 0:
        return segs[0][1], segs[-1][1] + segs[-1][2] - 1
    return segs[-1][1] - segs[-1][2] + 1, segs[0][1]


def aligned_rows(w0, w1, src, rows):
    """rows of the alignment: the source window w0..w1 (bases src, forward strand) and the counterparts rows
    [(direction, [(s, t, n)], bases lo..hi of the counterpart's sequence)] -> gapped strings, the source first.
    Bases of a counterpart between two aligned bases: columns inserted after the source position, shared by
    the rows (the longest insertion; the others padded with '-')."""
    prep, I = [], {}
    for sg, segs, raw in rows:
        lo, hi = aln_span(sg, segs)
        O = raw if sg > 0 else revcomp(raw)
        o0 = lo if sg > 0 else -hi
        os_ = [(s, (t if sg > 0 else -t) - o0, n) for s, t, n in segs]
        ins = {}
        for (s, oi, n), (s2, oi2, n2) in zip(os_, os_[1:]):
            if oi2 > oi + n:
                p = s + n - 1
                ins[p] = O[oi + n:oi2]
                if oi2 - oi - n > I.get(p, 0):
                    I[p] = oi2 - oi - n
        prep.append((os_, O, ins))
    pts = sorted(I)
    out, pieces, pos = [], [], w0
    for p in pts:
        pieces.append(src[pos - w0:p - w0 + 1])
        pieces.append("-" * I[p])
        pos = p + 1
    pieces.append(src[pos - w0:])
    out.append("".join(pieces))
    for segs, O, ins in prep:
        pieces, k = [], [0]

        def emit(a, b):
            while a <= b:
                while k[0] < len(segs) and segs[k[0]][0] + segs[k[0]][2] - 1 < a:
                    k[0] += 1
                if k[0] < len(segs) and segs[k[0]][0] <= a:
                    s, oi, n = segs[k[0]]
                    e = min(b, s + n - 1)
                    pieces.append(O[oi + a - s:oi + e - s + 1])
                else:
                    e = min(b, (segs[k[0]][0] if k[0] < len(segs) else b + 1) - 1)
                    pieces.append("-" * (e - a + 1))
                a = e + 1
        pos = w0
        for p in pts:
            emit(pos, p)
            x = ins.get(p, "")
            pieces.append(x + "-" * (I[p] - len(x)))
            pos = p + 1
        emit(pos, w1)
        out.append("".join(pieces))
    return out


def batch_filter(regs, o):
    """the counterparts kept: --all-hits, --min-coverage; a counterpart reached through a genome whose main
    counterpart was dropped is dropped too"""
    keep = [h for h in regs if h["role"] == "source" or
            ((o["all_hits"] or h["role"] == "main") and (h["coverage"] or 0) >= o["min_cov"])]
    while True:
        ok = set(h["genome"] for h in keep if h["role"] in ("source", "main"))
        k2 = [h for h in keep if h["role"] == "source" or h["from"] in ok]
        if len(k2) == len(keep):
            return k2
        keep = k2


def write_fa(f, header, sq, width=60):
    f.write(">" + header + "\n")
    for k in range(0, len(sq), width):
        f.write(sq[k:k + width] + "\n")


class MissingFasta(ValueError):
    def __init__(self, genomes):
        ValueError.__init__(self, "no FASTA file for %s" % ", ".join(genomes))
        self.genomes = genomes


def batch_extract(pairs, names, regions, dest, lens, fetch_many, has_fasta, opts=None, maps=None, progress=None,
                  cancel=None):
    """the counterparts of the regions [{name, genome, seq, start, end, strand}] (parse_region_lines) and their
    sequences -> DEST/regions.tsv, DEST/fasta/NAME.fa (the region first, then its counterparts in the order of
    the genomes), DEST/aligned/NAME.fa (opts aligned), DEST/by_genome/GENOME.fa (opts by_genome).
    lens {genome: {seq: length}}; fetch_many(genome, {seq: [(start, end, key)]}) -> {key: bases};
    has_fasta(genome); opts: BATCH_DEFAULTS; progress(phase, done, total); cancel(): True to stop.
    -> summary {dest, regions, sequences, bases, genomes, missing, files, rows: per region}"""
    o = dict(BATCH_DEFAULTS, **(opts or {}))
    maps = {} if maps is None else maps
    N = len(regions)
    stop = cancel or (lambda: False)
    files = batch_file_names([r["name"] for r in regions])
    proj = []
    for i, r in enumerate(regions):
        if stop():
            raise ValueError("cancelled")
        src = dict((k, r[k]) for k in ("genome", "seq", "start", "end"))
        src["strand"] = r.get("strand") or "+"
        regs, _ = project_region(pairs, names, [src], o["min_frac"], maps, keep_idx=o["aligned"])
        regs = batch_filter(regs, o)
        si = next(k for k, h in enumerate(regs) if h["role"] == "source")
        regs.insert(0, regs.pop(si))                           # the region first
        fl = o["flank"]
        for h in regs:
            ln = lens[h["genome"]].get(h["seq"])
            h["_span"] = (max(1, h["start"] - fl), h["end"] + fl if ln is None else min(ln, h["end"] + fl))
        proj.append(regs)
        if progress and (i % 20 == 0 or i + 1 == N):
            progress("project", i + 1, N)
    used = set(h["genome"] for regs in proj for h in regs)
    miss = [g for g in names if g in used and not has_fasta(g)]
    if miss:
        raise MissingFasta(miss)
    size = [sum(h["_span"][1] - h["_span"][0] + 1 for h in regs) for regs in proj]
    total = sum(size)
    if o["max_bases"] and total > o["max_bases"]:
        raise ValueError("%s bp to extract, more than %s" % (format(total, ","), format(o["max_bases"], ",")))
    for d in ["fasta"] + (["aligned"] if o["aligned"] else []) + (["by_genome"] if o["by_genome"] else []):
        os.makedirs(os.path.join(dest, d), exist_ok=True)
    byg, rows, nseq, gcount = {}, [], 0, Counter()
    tsv_path = os.path.join(dest, "regions.tsv")
    with open(tsv_path + ".part", "w") as tsv:
        tsv.write("#region\tgenome\tseq\tstart\tend\tlength\tstrand\trole\tcoverage\tidentity\tvia\tid\tprecision\t"
                  "status\tflanks\n")
        i = 0
        while i < N:
            j, sz = i + 1, size[i]
            while j < N and sz + size[j] <= o["chunk"]:
                sz += size[j]
                j += 1
            req = defaultdict(lambda: defaultdict(list))
            amaps = {}
            for k in range(i, j):
                for x, h in enumerate(proj[k]):
                    req[h["genome"]][h["seq"]].append((h["_span"][0], h["_span"][1], ("s", k, x)))
                if o["aligned"]:
                    src = proj[k][0]
                    am = region_aln_maps(proj[k], maps, src["_span"])
                    amaps[k] = am
                    for x, (sg, segs) in am.items():
                        lo, hi = aln_span(sg, segs)
                        req[proj[k][x]["genome"]][proj[k][x]["seq"]].append((lo, hi, ("a", k, x)))
            got = {}
            for g in [n for n in names if n in req]:
                if stop():
                    raise ValueError("cancelled")
                got.update(fetch_many(g, dict(req[g])))
                lost = sorted(set(sq for sq, L in req[g].items() for t in L if t[2] not in got))
                if lost:
                    raise ValueError("%s: no sequence %s in its FASTA file" % (g, ", ".join(lost[:5])))
            for k in range(i, j):
                rg, regs = regions[k], proj[k]
                rname = re.sub(r"\s+", "_", rg["name"])
                ids, seen = [], Counter()
                for h in regs:
                    seen[h["genome"]] += 1
                    ids.append(h["genome"] if seen[h["genome"]] == 1 else "%s_%d" % (h["genome"], seen[h["genome"]]))
                recs = []
                for x, h in enumerate(regs):
                    sq = got.get(("s", k, x), "")
                    rc = o["orient"] and h["strand"] == "-"
                    if rc:
                        sq = revcomp(sq)
                    full = region_header(h, h["_span"], rc)
                    if o["genome_ids"]:
                        fid, desc = full.split(" ", 1)
                        hd = "%s %s %s region=%s" % (ids[x], fid.split("|", 1)[1], desc, rname)
                    else:
                        hd = "%s region=%s" % (full, rname)
                    recs.append((hd, sq))
                    h["id"] = hd.split(" ", 1)[0]
                fa = os.path.join(dest, "fasta", files[k] + ".fa")
                with open(fa, "w") as f:
                    for hd, sq in recs:
                        write_fa(f, hd, sq)
                nseq += len(recs)
                if o["by_genome"]:
                    for (hd, sq), h in zip(recs, regs):
                        if h["genome"] not in byg:
                            byg[h["genome"]] = open(os.path.join(dest, "by_genome", files_safe(h["genome"]) + ".fa"), "w")
                        write_fa(byg[h["genome"]], hd, sq)
                afile = None
                if o["aligned"]:
                    src = regs[0]
                    w0, w1 = src["_span"]
                    xs = sorted(amaps[k])
                    al = aligned_rows(w0, w1, got.get(("s", k, 0), ""),
                                      [(amaps[k][x][0], amaps[k][x][1], got.get(("a", k, x), "")) for x in xs])
                    if o["orient"] and src["strand"] == "-":
                        al = [revcomp(a) for a in al]
                    afile = os.path.join(dest, "aligned", files[k] + ".fa")
                    wl = w1 - w0 + 1
                    with open(afile, "w") as f:
                        write_fa(f, "%s %s:%d-%d(%s) source region=%s" % (
                            ids[0], src["seq"], w0, w1, "-" if o["orient"] and src["strand"] == "-" else "+",
                            rname), al[0])
                        for x, a in zip(xs, al[1:]):
                            h = regs[x]
                            nal = sum(n for s, t, n in amaps[k][x][1])
                            lo, hi = aln_span(*amaps[k][x])
                            write_fa(f, "%s %s:%d-%d(%s) %s aligned=%.1f%% region=%s" % (
                                ids[x], h["seq"], lo, hi, "-" if (amaps[k][x][0] < 0) != (o["orient"] and
                                src["strand"] == "-") else "+", h["role"], 100.0 * nal / wl, rname), a)
                hits = {}
                for x, h in enumerate(regs):
                    if h["role"] in ("source", "main"):
                        gcount[h["genome"]] += 1
                    if h["role"] == "main":
                        hits[h["genome"]] = {"seq": h["seq"], "start": h["start"], "end": h["end"],
                                             "strand": h["strand"], "coverage": h["coverage"],
                                             "identity": h["identity"], "via": h["via"],
                                             "others": sum(1 for y in regs if y["genome"] == h["genome"] and
                                                           y["role"] == "other"),
                                             "approx": bool(h.get("approx")), "status": h.get("status"),
                                             "flanks": h.get("flanks")}
                    tsv.write("\t".join(str(v) for v in (
                        rname, h["genome"], h["seq"], h["start"], h["end"], h["end"] - h["start"] + 1, h["strand"],
                        h["role"], "-" if h["coverage"] is None else "%.1f" % h["coverage"],
                        "-" if h["identity"] is None else "%.2f" % h["identity"], ",".join(h["via"]) or "-",
                        h["id"], "-" if h["role"] == "source" else "approximate" if h.get("approx") else "exact",
                        h.get("status") or "-", h.get("flanks") or "-")) + "\n")
                for g in names:
                    if g not in hits and g != rg["genome"]:
                        tsv.write("%s\t%s\t-\t-\t-\t-\t-\tnone\t-\t-\t-\t-\t-\tunmapped\t-\n" % (rname, g))
                rows.append({"name": rg["name"], "file": os.path.relpath(fa, dest),
                             "aligned_file": os.path.relpath(afile, dest) if afile else None,
                             "genome": rg["genome"], "seq": rg["seq"], "start": rg["start"], "end": rg["end"],
                             "strand": rg.get("strand") or "+", "sequences": len(recs), "hits": hits})
                for h in regs:
                    for key in ("_idx", "_f", "_on_ref", "_span"):
                        h.pop(key, None)
                if progress:
                    progress("write", k + 1, N)
            i = j
    for f in byg.values():
        f.close()
    os.replace(tsv_path + ".part", tsv_path)
    srcg = sorted(set(r["genome"] for r in regions), key=lambda g: names.index(g) if g in names else len(names))
    return {"dest": dest, "regions": N, "sequences": nseq, "bases": total, "source": srcg,
            "found": dict((g, gcount[g]) for g in names),
            "files": {"tsv": "regions.tsv", "fasta": "fasta", "aligned": "aligned" if o["aligned"] else None,
                      "by_genome": sorted("by_genome/" + files_safe(g) + ".fa" for g in byg)},
            "rows": rows}


def files_safe(name):
    return batch_file_names([name])[0]


def batch_dest(top, base):
    """TOP/extracted/BASE, or BASE_2, BASE_3 ... when it exists"""
    d0 = os.path.join(top, "extracted", files_safe(base))
    d, k = d0, 1
    while os.path.exists(d):
        k += 1
        d = "%s_%d" % (d0, k)
    return d


def do_extract_batch(args, top, out, method, state, gby, names, lens, pairs):
    """mumsyn extract --regions FILE / several --region / --dest: one FASTA file per region"""
    base = "regions"
    if args.source and args.source not in gby:
        die("--source: no genome %s (%s)" % (args.source, ", ".join(names)))
    feats = [x.strip() for x in (args.feature or "gene").split(",") if x.strip()]
    regions = []
    for spec in args.region or []:
        try:
            regions.extend(parse_region_lines([spec], lens.get, args.source, feats))
        except ValueError as e:
            die("--region %s: %s" % (spec, re.sub(r"^line 1: ", "", str(e))))
    if args.regions:
        try:
            with open_list(args.regions) as f:
                regions.extend(parse_region_lines(f, lens.get, args.source, feats, allow_empty=bool(regions)))
        except OSError as e:
            die("--regions: %s" % e)
        except ValueError as e:
            die("--regions %s: %s" % (args.regions, e))
        b = os.path.basename(args.regions)
        for ext in (".gz", ".bed", ".gff3", ".gff", ".gtf", ".txt", ".tsv", ".list"):
            if b.lower().endswith(ext):
                b = b[:-len(ext)]
        base = b or base
    dest = os.path.abspath(args.dest) if args.dest else batch_dest(top, base)
    opts = {"min_frac": args.min_frac, "min_cov": args.min_coverage, "all_hits": args.all_hits, "flank": args.flank,
            "orient": args.orient, "aligned": args.aligned, "by_genome": args.by_genome,
            "genome_ids": args.genome_ids}
    fasta = dict((n, gby[n].get("aln_path") or gby[n].get("path")) for n in names)
    last = [0.0]

    def progress(phase, done, total):
        if sys.stderr.isatty() and (time.time() - last[0] > 1 or done == total):
            last[0] = time.time()
            sys.stderr.write("\rmumsyn: %s %d / %d   " % ({"project": "counterparts", "write": "sequences"}[phase],
                                                            done, total))
            if done == total:
                sys.stderr.write("\n")
    try:
        res = batch_extract(pairs, names, regions, dest, lens, lambda g, rq: extract_regions(fasta[g], rq),
                            lambda g: bool(fasta.get(g)), opts, progress=progress)
    except MissingFasta as e:
        die("the sequences are needed: no FASTA file for %s (--genome NAME=FASTA)" % ", ".join(e.genomes))
    res["method"] = method
    log("%d region%s, %d sequence%s, %s bp -> %s" % (res["regions"], "" if res["regions"] == 1 else "s",
                                                    res["sequences"], "" if res["sequences"] == 1 else "s",
                                                    format(res["bases"], ","), dest))
    lack = [(g, res["regions"] - n) for g, n in res["found"].items() if n < res["regions"]]
    if lack:
        log("no counterpart: " + ", ".join("%s in %d region%s" % (g, n, "" if n == 1 else "s") for g, n in lack))
    if args.json:
        json.dump(res, sys.stdout, ensure_ascii=False)
        sys.stdout.write("\n")
    return 0


# ---------------------------------------------------------------------------
# BLAST (mumsyn blast): DNA or RNA sequences against the genomes of a result with blastn (NCBI BLAST+). One
# BLAST database per genome, made once (RUN/blastdb/GENOME); the HSPs of a query on one strand of one sequence,
# close to each other, form a locus (the exons of a transcript); tables, and JSON for the interface.
# ---------------------------------------------------------------------------
BLAST_FIELDS = ["qseqid", "qlen", "sseqid", "slen", "pident", "length", "mismatch", "gapopen", "gaps", "qstart",
                "qend", "sstart", "send", "evalue", "bitscore", "score", "qcovhsp", "qseq", "sseq", "stitle"]
BLAST_TASKS = ("megablast", "dc-megablast", "blastn", "blastn-short")
BLAST_DEFAULTS = {"task": "megablast", "evalue": 1e-5, "max_hits": 50, "max_hsps": 200, "min_identity": 0.0,
                  "dust": True, "threads": 4, "word_size": None, "locus_gap": 50000}
BLAST_INSTALL = ("install NCBI BLAST+: Ubuntu / Debian / WSL: sudo apt install ncbi-blast+; Fedora: sudo dnf install "
                 "ncbi-blast+; macOS: brew install blast; conda: conda install -c bioconda blast")
NUC_CODES = set("ACGTURYKMSWBDHVN")
PROTEIN_ONLY = set("EFILPQZJOX*")


def parse_queries(text, max_queries=None):
    """sequences of the user: FASTA (several records) or a bare sequence; spaces, digits (GenBank numbering) and
    gaps removed, RNA (U) read as DNA (T), IUPAC codes kept. -> [(name, title, sequence)], names made unique;
    ValueError for no sequence, a protein, other characters or a sequence shorter than 10 bases"""
    recs, cur = [], None
    for line in text.splitlines():
        t = line.strip().lstrip("﻿")
        if not t or t[0] == ";":
            continue
        if t[0] == ">":
            cur = [t[1:].strip(), []]
            recs.append(cur)
        else:
            if cur is None:
                cur = ["", []]
                recs.append(cur)
            cur[1].append(re.sub(r"[\s\d]+", "", t))
    if not recs:
        raise ValueError("no sequence")
    res, seen, errs = [], Counter(), []
    for i, (title, parts) in enumerate(recs, 1):
        sq = re.sub(r"[-.*~]", "", "".join(parts))
        name = title.split()[0] if title.split() else "query_%d" % i
        if not sq:
            errs.append("%s: empty sequence" % name)
            continue
        up = set(sq.upper())
        bad = up - NUC_CODES
        if bad:
            if up & PROTEIN_ONLY or len([c for c in sq.upper() if c not in "ACGTUN"]) > 0.25 * len(sq):
                errs.append("%s: looks like a protein (blastn needs DNA or RNA)" % name)
            else:
                errs.append("%s: characters that are not nucleotides: %s" % (name, " ".join(sorted(bad))))
            continue
        if len(sq) < 10:
            errs.append("%s: %d bases, too short (at least 10)" % (name, len(sq)))
            continue
        seen[name] += 1
        if seen[name] > 1:
            name = "%s_%d" % (name, seen[name])
        res.append((name, title or name, sq.replace("U", "T").replace("u", "t")))
    if errs:
        raise ValueError("; ".join(errs[:8]) + ("; ... %d more" % (len(errs) - 8) if len(errs) > 8 else ""))
    if max_queries and len(res) > max_queries:
        raise ValueError("%d sequences, at most %d" % (len(res), max_queries))
    return res


def blast_tools(blast_dir=None, path=None):
    """{blastn, makeblastdb} found in blast_dir or the PATH (None when missing)"""
    res = {}
    for t in ("blastn", "makeblastdb"):
        p = os.path.join(blast_dir, t) if blast_dir else shutil.which(t, path=path)
        res[t] = p if p and os.path.isfile(p) and os.access(p, os.X_OK) else None
    return res


def blast_version(blastn):
    try:
        r = subprocess.run([blastn, "-version"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           universal_newlines=True, timeout=60)
        m = re.search(r"blastn:\s*(\S+)", r.stdout)
        return m.group(1) if m else (r.stdout.strip().splitlines() or ["?"])[0]
    except (OSError, subprocess.SubprocessError):
        return None


def fasta_chunks(path):
    """bytes of a FASTA file (gzip or not), CR removed"""
    with open(path, "rb") as f:
        gz = f.read(2) == b"\x1f\x8b"
    with (gzip.open if gz else open)(path, "rb") as f:
        while True:
            b = f.read(1 << 22)
            if not b:
                break
            yield b.replace(b"\r", b"")


def blast_db(fasta, dbdir, makeblastdb, title, state=None, log=None):
    """the BLAST database of a genome in DBDIR/db, made once (DBDIR/db.sig: the FASTA file, its size and time); the
    FASTA file is read through the standard input (gzip, CR LF, spaces in paths). -> (path of the database, made)"""
    st = os.stat(fasta)
    sig = json.dumps({"fasta": os.path.abspath(fasta), "size": st.st_size, "mtime": int(st.st_mtime), "v": 1})
    sigf = os.path.join(dbdir, "db.sig")
    try:
        with open(sigf) as f:
            if f.read() == sig:
                return os.path.join(dbdir, "db"), False
    except OSError:
        pass
    shutil.rmtree(dbdir, ignore_errors=True)
    os.makedirs(dbdir)
    with open(os.path.join(dbdir, "makeblastdb.log"), "wb+") as lg:
        p = subprocess.Popen([makeblastdb, "-in", "-", "-dbtype", "nucl", "-out", "db", "-title", title], cwd=dbdir,
                             stdin=subprocess.PIPE, stdout=lg, stderr=subprocess.STDOUT)
        if state is not None:
            state["proc"] = p
        try:
            for b in fasta_chunks(fasta):
                p.stdin.write(b)
            p.stdin.close()
        except (BrokenPipeError, OSError):
            pass
        rc = p.wait()
        if state is not None:
            state["proc"] = None
        lg.seek(0)
        err = lg.read()
    if rc != 0:
        shutil.rmtree(dbdir, ignore_errors=True)
        raise RuntimeError("makeblastdb failed for %s: %s" % (title, err.decode("utf-8", "replace").strip()[-400:]))
    with open(sigf, "w") as f:
        f.write(sig)
    return os.path.join(dbdir, "db"), True


def blast_evalue(s):
    try:
        return float(s)
    except ValueError:
        return 0.0


def fmt_evalue(e):
    return "0.0" if e == 0 else ("%.2g" % e if e >= 0.01 else "%.2e" % e)


def parse_blast_tab(path, ids, genome):
    """HSPs of a blastn -outfmt '6 BLAST_FIELDS' file; ids: {qN: index of the query}"""
    res = []
    n = len(BLAST_FIELDS)
    with open(path, errors="replace") as f:
        for line in f:
            if not line.strip() or line[0] == "#":
                continue
            t = line.rstrip("\n").split("\t", n - 1)
            if len(t) < n:
                continue
            d = dict(zip(BLAST_FIELDS, t))
            q = ids.get(d["qseqid"])
            if q is None:
                continue
            ss, se = int(d["sstart"]), int(d["send"])
            qs, qe = int(d["qstart"]), int(d["qend"])
            seq = d["stitle"].split()[0] if d["stitle"].strip() else d["sseqid"]
            res.append({"q": q, "genome": genome, "seq": seq, "start": min(ss, se), "end": max(ss, se),
                        "strand": "+" if ss <= se else "-", "sstart": ss, "send": se, "qstart": min(qs, qe),
                        "qend": max(qs, qe), "qlen": int(d["qlen"]), "identity": float(d["pident"]),
                        "length": int(d["length"]), "mismatches": int(d["mismatch"]), "gapopen": int(d["gapopen"]),
                        "gaps": int(d["gaps"]), "evalue": blast_evalue(d["evalue"]), "bitscore": float(d["bitscore"]),
                        "score": int(float(d["score"])), "qseq": d["qseq"], "sseq": d["sseq"]})
    return res


def blast_loci(hsps, gap, max_loci):
    """the HSPs of one query in one genome grouped into loci: same sequence and strand, at most GAP bases apart;
    the loci with the highest total bit score first, at most max_loci. -> [locus], the HSPs kept (locus index set)"""
    by = defaultdict(list)
    for h in hsps:
        by[(h["seq"], h["strand"])].append(h)
    loci = []
    for (seq, strand), L in by.items():
        L.sort(key=lambda h: (h["start"], h["end"]))
        cur = None
        for h in L:
            if cur is None or h["start"] - cur["end"] > gap:
                cur = {"seq": seq, "strand": strand, "start": h["start"], "end": h["end"], "hsps": []}
                loci.append(cur)
            cur["end"] = max(cur["end"], h["end"])
            cur["hsps"].append(h)
    for lc in loci:
        H = lc["hsps"]
        iv = sorted((h["qstart"], h["qend"]) for h in H)
        cov, a, b = 0, None, None
        for x, y in iv:
            if b is None or x > b + 1:
                if b is not None:
                    cov += b - a + 1
                a, b = x, y
            else:
                b = max(b, y)
        cov += b - a + 1
        tl = sum(h["length"] for h in H)
        lc.update(qcov=round(100.0 * cov / H[0]["qlen"], 1), identity=round(sum(h["identity"] * h["length"]
                                                                                for h in H) / tl, 2),
                  evalue=min(h["evalue"] for h in H), bitscore=round(sum(h["bitscore"] for h in H), 1),
                  best=max(h["bitscore"] for h in H))
        H.sort(key=lambda h: (h["qstart"], h["start"]))
    loci.sort(key=lambda lc: (-lc["bitscore"], lc["evalue"], lc["seq"], lc["start"]))
    return loci[:max_loci]


def blast_search(genomes, queries, dest, dbroot, tools, opts=None, progress=None, cancel=None, state=None):
    """blastn of the queries [(name, title, seq)] against the genomes [(name, FASTA)] -> DEST: query.fa, raw/GENOME.tsv
    (blastn tabular, queries q1, q2 ...), hits.tsv (the HSPs), loci.tsv, hits.json (everything, with the aligned
    sequences), summary.json. dbroot/GENOME: the BLAST databases. tools {blastn, makeblastdb}; progress(phase: db or
    search, done, total, genome); cancel(): True to stop; state["proc"]: the running BLAST program (to kill it)."""
    o = dict(BLAST_DEFAULTS, **(opts or {}))
    if o["task"] not in BLAST_TASKS:
        raise ValueError("task: %s (%s)" % (o["task"], ", ".join(BLAST_TASKS)))
    stop = cancel or (lambda: False)
    state = {} if state is None else state
    t0 = time.time()
    os.makedirs(os.path.join(dest, "raw"), exist_ok=True)
    with open(os.path.join(dest, "query.fa"), "w") as f:
        for name, title, sq in queries:
            write_fa(f, title if title.split()[0] == name else name + " " + title, sq)
    qpath = os.path.join(dest, "raw", "query_ids.fa")
    ids = {}
    with open(qpath, "w") as f:
        for i, (name, title, sq) in enumerate(queries):
            ids["q%d" % (i + 1)] = i
            write_fa(f, "q%d" % (i + 1), sq)
    G = len(genomes)
    dbs, made = {}, []
    for k, (g, fa) in enumerate(genomes):
        if stop():
            raise ValueError("cancelled")
        if progress:
            progress("db", k, G, g)
        dbs[g], new = blast_db(fa, os.path.join(dbroot, files_safe(g)), tools["makeblastdb"], g, state)
        if new:
            made.append(g)
    allh = []
    for k, (g, fa) in enumerate(genomes):
        if stop():
            raise ValueError("cancelled")
        if progress:
            progress("search", k, G, g)
        raw = os.path.join(dest, "raw", files_safe(g) + ".tsv")
        cmd = [tools["blastn"], "-task", o["task"], "-db", "db", "-outfmt", "6 " + " ".join(BLAST_FIELDS),
               "-evalue", "%g" % o["evalue"], "-max_target_seqs", "5000", "-max_hsps", str(int(o["max_hsps"])),
               "-num_threads", str(max(1, int(o["threads"]))), "-dust", "yes" if o["dust"] else "no"]
        if o["min_identity"] > 0:
            cmd += ["-perc_identity", "%g" % o["min_identity"]]
        if o["word_size"]:
            cmd += ["-word_size", str(int(o["word_size"]))]
        with open(qpath, "rb") as qi, open(raw + ".part", "wb") as qo:
            p = subprocess.Popen(cmd, cwd=os.path.dirname(dbs[g]), stdin=qi, stdout=qo, stderr=subprocess.PIPE,
                                 env=dict(os.environ, BLASTDB=os.path.dirname(dbs[g])))
            state["proc"] = p
            err = p.stderr.read()
            rc = p.wait()
            state["proc"] = None
        if stop():
            raise ValueError("cancelled")
        if rc != 0:
            raise RuntimeError("blastn failed for %s: %s" % (g, err.decode("utf-8", "replace").strip()[-400:]))
        os.replace(raw + ".part", raw)
        allh.extend(parse_blast_tab(raw, ids, g))
    if progress:
        progress("search", G, G, "")
    by = defaultdict(list)
    for h in allh:
        by[(h["q"], h["genome"])].append(h)
    names = [g for g, _ in genomes]
    loci, hsps = [], []
    for q in range(len(queries)):
        for g in names:
            for lc in blast_loci(by.get((q, g), []), o["locus_gap"], o["max_hits"]):
                lc.update(q=q, genome=g, id=len(loci))
                for h in lc["hsps"]:
                    h["locus"] = lc["id"]
                    h["id"] = len(hsps)
                    hsps.append(h)
                lc["hsps"] = [h["id"] for h in lc["hsps"]]
                loci.append(lc)
    qn = [q[0] for q in queries]
    with open(os.path.join(dest, "hits.tsv"), "w") as f:
        f.write("#query\tgenome\tseq\tstart\tend\tstrand\tidentity\tlength\tmismatches\tgap_opens\tqstart\tqend\tqlen\t"
                "qcov\tevalue\tbitscore\tlocus\n")
        for h in hsps:
            f.write("%s\t%s\t%s\t%d\t%d\t%s\t%.2f\t%d\t%d\t%d\t%d\t%d\t%d\t%.1f\t%s\t%.1f\t%d\n" % (
                qn[h["q"]], h["genome"], h["seq"], h["start"], h["end"], h["strand"], h["identity"], h["length"],
                h["mismatches"], h["gapopen"], h["qstart"], h["qend"], h["qlen"],
                100.0 * (h["qend"] - h["qstart"] + 1) / h["qlen"], fmt_evalue(h["evalue"]), h["bitscore"],
                h["locus"] + 1))
    with open(os.path.join(dest, "loci.tsv"), "w") as f:
        f.write("#locus\tquery\tgenome\tseq\tstart\tend\tstrand\thsps\tqcov\tidentity\tevalue\tbitscore\n")
        for lc in loci:
            f.write("%d\t%s\t%s\t%s\t%d\t%d\t%s\t%d\t%.1f\t%.2f\t%s\t%.1f\n" % (
                lc["id"] + 1, qn[lc["q"]], lc["genome"], lc["seq"], lc["start"], lc["end"], lc["strand"],
                len(lc["hsps"]), lc["qcov"], lc["identity"], fmt_evalue(lc["evalue"]), lc["bitscore"]))
    found = [[sum(1 for lc in loci if lc["q"] == q and lc["genome"] == g) for g in names] for q in range(len(queries))]
    summary = {"name": os.path.basename(dest), "created": time.time(), "seconds": round(time.time() - t0, 1),
               "task": o["task"], "evalue": o["evalue"], "min_identity": o["min_identity"], "dust": o["dust"],
               "max_hits": o["max_hits"], "max_hsps": o["max_hsps"], "word_size": o["word_size"],
               "locus_gap": o["locus_gap"], "blast": blast_version(tools["blastn"]), "genomes": names,
               "queries": len(queries), "loci": len(loci), "hsps": len(hsps), "databases_made": made,
               "no_hit": [qn[q] for q in range(len(queries)) if not any(found[q])]}
    with open(os.path.join(dest, "hits.json.part"), "w") as f:
        json.dump(dict(summary, queries=[{"name": n, "title": t, "length": len(s)} for n, t, s in queries],
                       found=found, loci=loci, hsps=hsps), f, ensure_ascii=False, separators=(",", ":"))
    os.replace(os.path.join(dest, "hits.json.part"), os.path.join(dest, "hits.json"))
    with open(os.path.join(dest, "summary.json"), "w") as f:
        json.dump(summary, f, ensure_ascii=False, indent=1)
    return summary


def blast_dest(top, base):
    """TOP/blast/BASE, or BASE_2, BASE_3 ... when it exists"""
    d0 = os.path.join(top, "blast", files_safe(base))
    d, k = d0, 1
    while os.path.exists(d):
        k += 1
        d = "%s_%d" % (d0, k)
    return d


def do_blast(args):
    """mumsyn blast: blastn of sequences against the genomes of a result directory"""
    top = os.path.abspath(args.out)
    st = load_state(top)
    if "methods" in st:                         # the genomes are the same for every method
        st = load_state(os.path.join(top, st["methods"][0]))
    gby = dict((g["name"], dict(g)) for g in st["genomes"])
    names = [g["name"] for g in st["genomes"]]
    for spec in args.genome or []:
        if "=" not in spec or spec.split("=", 1)[0] not in gby:
            die("--genome NAME=FASTA (genomes: %s)" % ", ".join(names))
        n, p = spec.split("=", 1)
        if not os.path.isfile(p):
            die("--genome %s: no file %s" % (n, p))
        gby[n].update(path=os.path.abspath(p), aln_path=None)
    if args.genomes:
        want = [x.strip() for x in args.genomes.split(",") if x.strip()]
        for x in want:
            if x not in gby:
                die("--genomes: no genome %s (%s)" % (x, ", ".join(names)))
        names = [n for n in names if n in want]
    fasta = dict((n, gby[n].get("aln_path") or gby[n].get("path")) for n in names)
    miss = [n for n in names if not fasta[n] or not os.path.isfile(fasta[n])]
    if miss:
        die("no FASTA file for %s (--genome NAME=FASTA, or --genomes without them)" % ", ".join(miss))
    tools = blast_tools(args.blast_dir)
    if not all(tools.values()):
        die("%s not found: %s (or --blast-dir DIR)" % (" and ".join(t for t, p in sorted(tools.items()) if not p),
                                                       BLAST_INSTALL))
    try:
        text = sys.stdin.read() if args.query == "-" else open_list(args.query).read()
    except OSError as e:
        die("--query: %s" % e)
    try:
        queries = parse_queries(text)
    except ValueError as e:
        die("--query: %s" % e)
    base = "blast" if args.query == "-" else re.sub(r"\.(fa|fasta|fna|fas|fsa|txt|seq)$", "",
                                                     re.sub(r"\.gz$", "", os.path.basename(args.query)), flags=re.I)
    dest = os.path.abspath(args.dest) if args.dest else blast_dest(top, base or "blast")
    opts = {"task": args.task, "evalue": args.evalue, "max_hits": args.max_hits, "max_hsps": args.max_hsps,
            "min_identity": args.min_identity, "dust": args.dust, "threads": args.threads,
            "word_size": args.word_size, "locus_gap": args.locus_gap}

    def progress(phase, done, total, g):
        if done < total:
            log("%s %s (%d/%d)" % ("BLAST database of" if phase == "db" else "blastn against", g, done + 1, total))
    try:
        res = blast_search([(n, fasta[n]) for n in names], queries, dest, os.path.join(top, "blastdb"), tools, opts,
                           progress)
    except RuntimeError as e:
        die(str(e))
    log("%d quer%s, %d loc%s (%d HSP%s) in %s -> %s" % (
        res["queries"], "y" if res["queries"] == 1 else "ies", res["loci"], "us" if res["loci"] == 1 else "i",
        res["hsps"], "" if res["hsps"] == 1 else "s", ", ".join(names), dest))
    if res["no_hit"]:
        log("no hit: " + ", ".join(res["no_hit"]))
    if args.json:
        json.dump(res, sys.stdout, ensure_ascii=False)
        sys.stdout.write("\n")
    return 0


# ---------------------------------------------------------------------------
# GPU self-test (mumsyn gpu-test): the GPU that nucmer sees, and the same
# alignment of two simulated genomes on the CPU and on the GPU (identical
# results, every GPU alignment checked against the CPU, times).
# ---------------------------------------------------------------------------
def parse_gpu_info(text):
    """nucmer --gpu-info -> {"cuda": bool, "runtime", "driver", "wsl", "error", "devices": [{id, name, cc, memory_mib,
    free_mib, sms, kernel_timeout, memory_pools, kernels}]}"""
    res = {"cuda": False, "runtime": None, "driver": None, "wsl": False, "error": None, "devices": []}
    for line in text.splitlines():
        k, _, v = line.partition(":")
        v = v.strip()
        if k == "gpu":
            res["cuda"] = v == "cuda"
        elif k == "cuda-runtime":
            res["runtime"] = v
        elif k == "cuda-driver":
            res["driver"] = None if v == "none" else v
        elif k == "wsl":
            res["wsl"] = v == "yes"
        elif k == "error":
            res["error"] = v
        elif re.match(r"^GPU\d+$", k):
            f = [x.strip() for x in v.split("|")]
            d = {"id": int(k[3:]), "name": f[0]}
            for x in f[1:]:
                key, _, val = x.partition(" ")
                if key == "cc":
                    d["cc"] = val
                elif key == "memory":
                    d["memory_mib"] = int(val.split()[0])
                elif key == "free":
                    d["free_mib"] = int(val.split()[0])
                elif key == "SMs":
                    d["sms"] = int(val)
                elif key == "kernel-timeout":
                    d["kernel_timeout"] = val == "yes"
                elif key == "memory-pools":
                    d["memory_pools"] = val == "yes"
                elif key == "kernels":
                    d["kernels"] = val
                elif key == "pci":
                    d["pci"] = val
            res["devices"].append(d)
    return res


def parse_cpu_list(text):
    """'0-3,8,10-11' -> [0, 1, 2, 3, 8, 10, 11]"""
    cpus = set()
    for part in (text or "").replace(" ", "").split(","):
        if not part:
            continue
        a, _, b = part.partition("-")
        if not a.isdigit() or (b and not b.isdigit()):
            raise ValueError("invalid CPU list '%s'" % text)
        cpus.update(range(int(a), int(b or a) + 1))
    return sorted(cpus)


def format_cpu_list(cpus):
    """[0, 1, 2, 3, 8] -> '0-3,8'"""
    out, cpus = [], sorted(set(cpus))
    i = 0
    while i < len(cpus):
        j = i
        while j + 1 < len(cpus) and cpus[j + 1] == cpus[j] + 1:
            j += 1
        out.append(str(cpus[i]) if i == j else "%d-%d" % (cpus[i], cpus[j]))
        i = j + 1
    return ",".join(out)


def gpu_local_cpus(nucmer=None):
    """{CUDA device id: [CPUs next to that GPU]} from nucmer --gpu-info (PCI address) and
    /sys/bus/pci/devices/ADDRESS/local_cpulist (Linux); {} when unknown"""
    try:
        out = subprocess.run([nucmer or find_tool("nucmer"), "--gpu-info"], stdout=subprocess.PIPE,
                             stderr=subprocess.DEVNULL, universal_newlines=True, timeout=120).stdout
    except (OSError, subprocess.SubprocessError):
        return {}
    res = {}
    for d in parse_gpu_info(out)["devices"]:
        pci = (d.get("pci") or "").strip().lower()
        m = re.match(r"^([0-9a-f]+):([0-9a-f]{2}):([0-9a-f]{2})\.([0-7])$", pci)
        if not m:
            continue
        addr = "%04x:%s:%s.%s" % (int(m.group(1), 16) & 0xffff, m.group(2), m.group(3), m.group(4))
        try:
            with open("/sys/bus/pci/devices/%s/local_cpulist" % addr) as f:
                cpus = parse_cpu_list(f.read().strip())
        except (OSError, ValueError):
            continue
        if cpus:
            res[d["id"]] = cpus
    return res


def plan_cpu_pinning(dev_ids, mode, cpu_sets, local=None):
    """CPU list (taskset -c) for each device of the parallel GPU jobs: {id: 'list'}. cpu_sets: 'A;B;...' given by the
    user, one per device in the order of dev_ids. mode 'auto': the CPUs next to each GPU (devices that share them
    get equal parts), restricted to the CPUs this process may use. {} when nothing applies."""
    ids = [str(d) for d in dev_ids]
    if cpu_sets:
        sets = [x.strip() for x in cpu_sets.split(";") if x.strip()]
        if len(sets) < len(ids):
            raise ValueError("--cpu-sets: %d CPU lists for %d GPU devices" % (len(sets), len(ids)))
        return {d: format_cpu_list(parse_cpu_list(c)) for d, c in zip(ids, sets)}
    if mode != "auto" or len(ids) < 2:
        return {}
    local = gpu_local_cpus() if local is None else local
    try:
        allowed = set(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        allowed = None
    groups = {}
    for d in ids:
        cpus = [c for c in local.get(int(d), []) if allowed is None or c in allowed]
        if not cpus:
            return {}            # locality unknown for a device: no pinning at all
        groups.setdefault(tuple(cpus), []).append(d)
    plan = {}
    for cpus, devs in groups.items():
        n = len(devs)
        for k, d in enumerate(devs):
            part = list(cpus[len(cpus) * k // n:len(cpus) * (k + 1) // n])
            plan[d] = format_cpu_list(part)
    return plan


_GPU_IDS = None


def gpu_device_ids():
    """ids of the CUDA devices nucmer can use ([] if none or no CUDA)"""
    global _GPU_IDS
    if _GPU_IDS is None:
        _GPU_IDS = []
        try:
            out = subprocess.run([find_tool("nucmer"), "--gpu-info"], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                                 universal_newlines=True, timeout=120).stdout
            _GPU_IDS = [d["id"] for d in parse_gpu_info(out)["devices"] if str(d.get("kernels", "ok")).startswith("ok")]
        except (OSError, subprocess.SubprocessError):
            pass
    return _GPU_IDS


def sim_genomes(size, seed=7):
    """two related genomes of about size bases: the reference (2 sequences) and the query, with 1.5% substitutions,
    small indels, an inversion and a translocation (so that the test covers both strands and several sequences)"""
    rnd = random.Random(seed)
    n1 = size * 3 // 5
    ref = ["".join(rnd.choice("ACGT") for _ in range(n)) for n in (n1, size - n1)]
    # a few repeats, for the MUM / MAM logic
    rep = ref[0][1000:3000]
    ref[1] = ref[1][:5000] + rep + ref[1][5000 + len(rep):]

    def mutate(s):
        out, i = [], 0
        while i < len(s):
            r = rnd.random()
            if r < 0.015:
                out.append(rnd.choice("ACGT".replace(s[i], "")))
            elif r < 0.0165:
                out.append("".join(rnd.choice("ACGT") for _ in range(rnd.randint(1, 4))))
                out.append(s[i])
            elif r < 0.018:
                i += rnd.randint(1, 4)
                continue
            else:
                out.append(s[i])
            i += 1
        return "".join(out)
    a, b = ref
    inv = (len(a) // 3, len(a) // 2)
    q1 = a[:inv[0]] + revcomp(a[inv[0]:inv[1]]) + a[inv[1]:]
    cut = len(b) * 2 // 3
    qry = [mutate(q1[:len(q1) // 2] + b[cut:]), mutate(q1[len(q1) // 2:] + b[:cut])]
    return ref, qry


def delta_records(path):
    """alignment records of a delta file (with their indels), in a canonical order"""
    recs, hdr, cur = [], None, None
    with open(path) as f:
        f.readline()
        f.readline()
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                hdr = line
            elif cur is None:
                if len(line.split()) == 7:
                    cur = [hdr, line]
            else:
                cur.append(line)
                if line == "0":
                    recs.append("\n".join(cur))
                    cur = None
    return sorted(recs)


def gpu_stats_of(err):
    st = {}
    for k, pat in (("alignments_gpu", r"alignments on GPU (\d+)"), ("precomputed", r"precomputed (\d+)"),
                   ("match_calls", r"match calls (\d+)"), ("cpu_rerun_chunks", r"\((\d+) re-run on CPU\)"),
                   ("launches", r"alignment kernel launches (\d+)"), ("gpu_cells", r"GPU cells (\d+)"),
                   ("devices_lost", r"devices lost (\d+)"), ("fallback", r"GPU fallback to CPU (\d+)")):
        m = re.search(pat, err)
        if m:
            st[k] = int(m.group(1))
    m = re.search(r"nucmer: using (.*)", err)
    if m:
        st["devices"] = m.group(1).strip()
    st["matching_on_cpu"] = "anchor matching on the CPU" in err
    return st


def do_gpu_test(args):
    """mumsyn gpu-test"""
    nucmer = find_tool("nucmer")
    res = {"ok": False, "status": None, "message": "", "size": args.size, "info": None, "warnings": []}

    def finish(status, msg, code):
        res["status"], res["message"] = status, msg
        res["ok"] = status == "ok"
        if args.json:
            json.dump(res, sys.stdout, ensure_ascii=False)
            sys.stdout.write("\n")
        else:
            print(("GPU self-test: %s" % status) + ("\n" + msg if msg else ""))
            for k in ("cpu_seconds", "gpu_seconds", "speedup", "alignments"):
                if res.get(k) is not None:
                    print("%s: %s" % (k.replace("_", " "), res[k]))
        return code

    if not args.emulate:
        out = subprocess.run([nucmer, "--gpu-info"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             universal_newlines=True).stdout
        info = res["info"] = parse_gpu_info(out)
        if not info["cuda"]:
            return finish("no-cuda", "nucmer was compiled without CUDA (reinstall with the GPU enabled)", 2)
        if not info["devices"]:
            return finish("no-device", "no GPU seen by CUDA: %s" % (info["error"] or "no device"), 2)
        bad = [d for d in info["devices"] if not str(d.get("kernels", "ok")).startswith("ok")]
        if bad and len(bad) == len(info["devices"]):
            return finish("no-kernels", "nucmer was not compiled for this GPU (%s, compute capability %s): %s"
                          % (bad[0]["name"], bad[0].get("cc"), bad[0].get("kernels")), 1)
    work = args.keep or tempfile.mkdtemp(prefix="mumsyn_gputest_")
    os.makedirs(work, exist_ok=True)
    try:
        ref, qry = sim_genomes(args.size)
        rf, qf = os.path.join(work, "ref.fa"), os.path.join(work, "qry.fa")
        write_fasta(rf, list(zip(["ref1", "ref2"], ref)))
        write_fasta(qf, list(zip(["qry1", "qry2"], qry)))
        threads = args.threads or min(8, os.cpu_count() or 2)

        def nuc(extra, pre):
            t0 = time.time()
            p = subprocess.run([nucmer] + extra + ["-p", os.path.join(work, pre), rf, qf], stdout=subprocess.PIPE,
                               stderr=subprocess.PIPE, universal_newlines=True)
            return p.returncode, time.time() - t0, p.stderr

        gpu = ["--gpu-emulate"] if args.emulate else ["--gpu"]
        if args.devices:
            gpu += ["--gpu-devices", args.devices]
        rc, tc, err = nuc(["-t", str(threads)], "cpu")
        if rc != 0:
            return finish("error", "nucmer on the CPU failed: %s" % err.strip()[-300:], 1)
        rc, tg, err = nuc(gpu + ["--gpu-stats"], "gpu")
        res["stats"] = gpu_stats_of(err)
        res["warnings"] = [l[9:] for l in err.splitlines() if l.startswith("Warning: ")]
        res["cpu_seconds"], res["gpu_seconds"] = round(tc, 2), round(tg, 2)
        res["speedup"] = round(tc / tg, 2) if tg > 0 else None
        if rc != 0:
            return finish("error", "nucmer --gpu failed: %s" % err.strip()[-300:], 1)
        m = re.search(r"GPU acceleration disabled: (.*)", err)
        if m:
            return finish("gpu-disabled", "the GPU could not be used: %s" % m.group(1).strip(), 1)
        lost = [l for l in res["warnings"] if "stopped working" in l]
        cpu, gpur = delta_records(os.path.join(work, "cpu.delta")), delta_records(os.path.join(work, "gpu.delta"))
        res["alignments"] = len(cpu)
        res["identical"] = cpu == gpur
        if not res["identical"]:
            return finish("mismatch", "the GPU results differ from the CPU results (%d / %d alignments)"
                          % (len(gpur), len(cpu)), 1)
        if lost:
            return finish("gpu-failed", "the GPU stopped during the test (the results were completed on the CPU): "
                          + lost[0], 1)
        if args.check:
            rc, _, err = nuc(gpu + ["--gpu-check", "--gpu-stats"], "check")
            fails = re.search(r"check failures (\d+)", err)
            res["check_failures"] = int(fails.group(1)) if fails else 0
            if rc != 0 or res["check_failures"]:
                return finish("mismatch", "GPU alignments differ from the CPU (--gpu-check: %d)"
                              % res["check_failures"], 1)
        st = res["stats"]
        if not st.get("alignments_gpu") and not st.get("precomputed"):
            return finish("gpu-unused", "the alignment ran, but no alignment was computed on the GPU", 1)
        return finish("ok", "%d alignments identical to the CPU; GPU %.1f s, CPU %.1f s (%d threads)%s"
                      % (len(cpu), tg, tc, threads, "" if args.emulate else "; " + (st.get("devices") or "")), 0)
    finally:
        if not args.keep:
            shutil.rmtree(work, ignore_errors=True)


def file_axis(name, lens, region, sort, max_seqs, what):
    """dot plot axis of the sequences of an alignment file"""
    if region:
        return DotAxis(name, [(sq, a, b, False) for sq, a, b in parse_regions(region, lens, what)], lens)
    seqs = list(lens)
    if sort == "name":
        seqs.sort(key=natural_key)
    elif sort == "length":
        seqs.sort(key=lambda x: -lens[x])
    if len(seqs) > max_seqs:
        keep = set(sorted(seqs, key=lambda x: -lens[x])[:max_seqs])
        log("%s: the %d longest of %d sequences shown (--max-seqs)" % (name, max_seqs, len(seqs)))
        seqs = [x for x in seqs if x in keep]
    return DotAxis(name, [(x, 1, lens[x], False) for x in seqs], lens)


def dot_saver(args):
    conv = svg_converter() if args.formats != "svg" else None
    fmts = [f for f in args.formats.split(",") if f in ("png", "pdf")]

    def save(svgp):
        files = [svgp]
        for f in fmts:
            o = convert_svg(svgp, f, conv)
            if o:
                files.append(o)
        return files
    return save


def read_dot_file(path, args):
    """the alignments of an alignment file for a dot plot (delta, PAF, SAM, BAM, MAF, BLAST tabular): alns, the
    sequence lengths (lr, lq), genome names (rn, qn), FASTA files (files, fas), the delta file read (src: a
    temporary file after --delta-filter), the alignments without base-level path (approx: a set of id(aln))"""
    if not os.path.isfile(path):
        die("%s not found" % path)
    try:
        kind = sniff_alignment(path)
    except ValueError as e:
        die("%s: %s" % (path, e))
    approx = None
    if kind == "delta":
        src = path
        if getattr(args, "delta_filter", None):
            src = path + ".dotfilter.tmp"
            with open(src, "w") as fo:
                r = subprocess.run([find_tool("delta-filter")] + shlex.split(args.delta_filter) + [path],
                                   stdout=fo, stderr=subprocess.PIPE, universal_newlines=True)
            if r.returncode != 0:
                die("delta-filter %s %s failed: %s" % (args.delta_filter, path, r.stderr.strip()[-300:]))
        alns, lr, lq, files = read_delta_dot(src)
        fas = list(files[:2])
        rn = args.ref_name or (genome_label(files[0]) if files else "reference")
        qn = args.qry_name or (genome_label(files[1]) if len(files) > 1 else "query")
    else:
        src, files, fas = None, [], []
        if getattr(args, "delta_filter", None):
            die("--delta-filter: delta files only")
        fr, fq = names_from_file(path)
        if kind == "paf":
            base = []
            alns, lr, lq = read_paf(path, base)
            approx = set(id(a) for a, ok in zip(alns, base) if not ok)
        else:                            # SAM, BAM, MAF, BLAST: one pair of genomes
            sets = read_alignments(path, kind)[1]
            if len(sets) > 1:
                log("%s: %d pairs of genomes: the first one (%s vs %s) is drawn"
                    % (path, len(sets), sets[0][0], sets[0][1]))
            gr, gq, st = sets[0]
            fr, fq = gr or fr, gq or fq
            alns, lr, lq = [imp_to_aln(a) for a in st.alns], st.rlens, st.qlens
            approx = set(id(x) for x, a in zip(alns, st.alns) if a.indels is None)
            for note in st.notes:
                log("%s: %s" % (path, note))
        rn, qn = args.ref_name or fr or "reference", args.qry_name or fq or "query"
    return {"alns": alns, "lr": lr, "lq": lq, "files": files, "fas": fas, "rn": rn, "qn": qn, "src": src,
            "approx": approx}


DOT_SESSION = "genoastra-dotplot-session"
LEGACY_DOT_SESSION = "mummer-x-dotplot-session"


def dot_ids(segs):
    """identifiers of the alignments drawn, sorted (dot plot sessions: the same rule in the pages)"""
    return sorted("%s:%d-%d|%s:%d-%d|%s" % (a.r, a.rs, a.re, a.q, a.qs, a.qe, a.strand) for _, _, _, _, a in segs)


def dot_session_plot(args, save):
    """mumsyn dotplot --session: the figure of a view saved by a dot plot page (mumsyn dot plot page, GenoAstra
    viewer): the same alignment file (checked by its sha256 when the session has it), sequences, view, filters,
    line width and colors; the alignments drawn compared to those of the page"""
    sp = args.session
    s = read_json(sp)
    if not isinstance(s, dict) or s.get("format") not in (DOT_SESSION, LEGACY_DOT_SESSION):
        die("%s: not a dot plot session of GenoAstra" % sp)
    d, v, o = s.get("data") or {}, s.get("view") or {}, s.get("options") or {}
    path = args.alignments[0] if args.alignments else None
    if not path:
        src, cands = d.get("src"), []
        if src:
            cands.append(os.path.join(os.path.dirname(os.path.abspath(sp)), src))
            page = d.get("page") or ""
            if page.startswith("file:"):
                cands.append(os.path.join(os.path.dirname(urllib.parse.unquote(urllib.parse.urlsplit(page).path)), src))
        path = next((c for c in cands if os.path.isfile(c)), None)
        if not path:
            die("%s: the alignment file (%s) was not found: give it after the session (mumsyn dotplot --session %s "
                "FILE)" % (sp, src or d.get("file") or "?", sp))
    if d.get("src_sha256") and sha256_file(path) != d["src_sha256"]:
        log("warning: %s is not the alignment file of the session (sha256 differs)" % path)
    r = read_dot_file(path, args)
    swap = bool(d.get("swap"))
    lx, ly = (r["lq"], r["lr"]) if swap else (r["lr"], r["lq"])

    def axis(key, lens):
        a = d.get(key) or {}
        items = []
        for t in v.get(key) or a.get("sequences") or []:
            seq, s0, e0, fl = t[0], int(t[1]), int(t[2]), bool(t[3]) if len(t) > 3 else False
            if seq not in lens or not 1 <= s0 <= e0 <= lens[seq]:
                die("%s: sequence %s:%d-%d of the session not in %s" % (sp, seq, s0, e0, path))
            items.append((seq, s0, e0, fl))
        if not items:
            die("%s: no sequence on the %s axis" % (sp, key))
        return DotAxis(a.get("name") or key, items, lens)
    X, Y = axis("x", lx), axis("y", ly)
    opts = argparse.Namespace(**vars(args))
    opts.dot_min_len, opts.dot_min_idy = int(d.get("min_len") or 0), float(d.get("min_idy") or 0)
    opts.dot_line = float(o.get("lw") or args.dot_line)
    opts.dot_color = o.get("color") if o.get("color") in ("identity", "strand") else args.dot_color
    opts.dot_panel = "identity" if o.get("panel", True) else "none"
    ml, mi = float(o.get("minlen") or 0), float(o.get("minidy") or 0)
    # the filters of the page: length, identity as the page holds it (in hundredths)
    alns = [a for a in r["alns"] if a.rlen >= ml and int(round(a.idy * 100)) / 100.0 >= mi]
    ids = dot_ids(dot_segments(alns, X, Y, opts, swap))
    crc = "%08x" % (zlib.crc32("\n".join(ids).encode("utf-8")) & 0xffffffff)
    prefix = args.prefix or re.sub(r"\.json$", "", sp)
    n = draw_dotplot(prefix + ".svg", X, Y, alns, opts, title=args.title or d.get("title"), swap=swap)
    files = save(prefix + ".svg")
    if r["src"] and r["src"] != path:
        os.remove(r["src"])
    dr = s.get("drawn") or {}
    if dr.get("crc32") == crc and dr.get("count") == len(ids):
        log("session: the same %d alignment%s as the page (crc32 %s)" % (len(ids), "" if len(ids) == 1 else "s", crc))
    elif dr.get("crc32") and not dr.get("complete"):
        log("session: %d alignments drawn; the page held only some of them (%d)" % (len(ids), dr.get("count", 0)))
    elif dr.get("crc32"):
        log("warning: %d alignments drawn, the page drew %d (crc32 %s, page %s)" % (len(ids), dr.get("count", 0), crc,
                                                                                    dr.get("crc32")))
    log("%s: %d alignment%s drawn -> %s" % (sp, n, "" if n == 1 else "s", ", ".join(files)))
    return {"ids": ids, "crc32": crc}


def do_dotplot(args):
    """mumsyn dotplot: alignment files, or the pairs of a run, or the view of a session"""
    save = dot_saver(args)
    if getattr(args, "session", None):
        if args.out or len(args.alignments) > 1:
            die("--session: at most one alignment file, no -o")
        dot_session_plot(args, save)
        return
    if args.out and args.alignments:
        die("give either alignment files or -o RUN_DIR")
    if not args.out and not args.alignments:
        die("give alignment files (delta, PAF) or -o RUN_DIR (output of mumsyn run / nucmer --multi)")
    if args.alignments:
        if args.prefix and len(args.alignments) > 1:
            die("-p: one alignment file only")
        for path in args.alignments:
            r = read_dot_file(path, args)
            alns, lr, lq, files, fas, rn, qn, src, approx = (r[k] for k in ("alns", "lr", "lq", "files", "fas", "rn",
                                                                            "qn", "src", "approx"))
            if not alns:
                log("warning: no alignment in %s" % path)
                continue
            X = file_axis(rn, lr, args.ref_region, args.sort_seqs, args.max_seqs, "--ref-region")
            Y = file_axis(qn, lq, args.qry_region, args.sort_seqs, args.max_seqs, "--qry-region")
            if bool(args.ref_region) != bool(args.qry_region):
                X, Y = restrict_axis(X, Y, alns, args, False, "y" if args.ref_region else "x")
            if args.dot_layout == "auto" and not args.qry_region:
                Y = dot_layout(X, Y, alns)
            local, window = dot_local(args, src, files[0] if files else None, files[1] if len(files) > 1 else None,
                                      X, Y)
            if src and src != path:
                os.remove(src)
                src = None
            prefix = args.prefix or re.sub(r"\.(delta|paf|sam|bam|maf|m8|blast\w*)(\.gz)?$", "", path) + ".dotplot"
            n = draw_dotplot(prefix + ".svg", X, Y, alns, args, title=args.title, local=local, window=window)
            files = save(prefix + ".svg")
            if args.dot_html != "none" and write_dot_html(prefix + ".html", X, Y, alns, args, title=args.title,
                                                         local=local, window=window, fastas=fas or None, src=src,
                                                         approx=approx):
                files.append(prefix + ".html")
            log("%s: %d alignment%s drawn -> %s" % (path, n, "" if n == 1 else "s", ", ".join(files)))
        return
    out = os.path.abspath(args.out)
    top = load_state(out)
    if "methods" in top:
        ms = [args.method] if args.method else top["methods"]
        for m in ms:
            if m not in top["methods"]:
                die("--method: no method %s in %s (%s)" % (m, out, ", ".join(top["methods"])))
        dirs = [os.path.join(out, m) for m in ms]
    else:
        if args.method:
            die("--method: %s has the results of one method" % out)
        dirs = [out]
    for d in dirs:
        if os.path.isfile(os.path.join(d, "mumsyn.json")):
            dotplot_run_dir(d, load_state(d), args, save)


def dotplot_run_dir(d, state, args, save):
    genomes = dict((g["name"], g) for g in state["genomes"])
    order = [g["name"] for g in state["genomes"]]
    args.chroms = parse_chroms_arg(args.chroms_list)
    pairs = [tuple(p) for p in state["pairs"]]
    want = []
    if args.pairs:
        for it in args.pairs.split(","):
            if it.count(":") != 1:
                die("--pairs: expected A:B,A:C (got '%s')" % it)
            a, b = it.split(":")
            if (a, b) in pairs:
                want.append((a, b, False))
            elif (b, a) in pairs:
                want.append((b, a, True))
            else:
                die("--pairs: %s and %s were not aligned in %s" % (a, b, d))
    else:
        want = [(a, b, False) for a, b in pairs]
    zoom = bool(args.ref_region or args.qry_region)
    prefix = args.prefix or os.path.join(d, "plots", "dotplot_zoom" if zoom else "dotplot")
    if os.path.dirname(prefix):
        os.makedirs(os.path.dirname(prefix), exist_ok=True)
    tracks_by = dict((nm, Track(genomes[nm], select_chroms(genomes[nm], args))) for nm in genomes)
    use_tracks = args.dot_tracks != "none" and os.path.isfile(os.path.join(d, "unique", "unique.json"))
    cache = {}

    def alns_of(a, b):
        if (a, b) not in cache:
            fd = pair_prefix(d, a, b) + (".delta" if args.dot_alignments == "raw" else ".filter.delta")
            cache[(a, b)] = parse_delta(fd) if os.path.isfile(fd) else None
        return cache[(a, b)]

    def axis(nm, region, what):
        if not region:
            return track_axis(tracks_by[nm])
        lens = genomes[nm]["lens"]
        miss = [x.rsplit(":", 1)[0] if x not in lens else None for x in region.split(",") if x.strip()]
        if any(m is not None and m not in lens for m in miss):
            return None
        return DotAxis(nm, [(sq, s, e, False) for sq, s, e in parse_regions(region, lens, what)], lens)
    for a, b, swap in want:
        alns = alns_of(a, b)
        if alns is None:
            log("warning: no alignment for %s vs %s" % (a, b))
            continue
        xa, ya = (b, a) if swap else (a, b)
        X, Y = axis(xa, args.ref_region, "--ref-region"), axis(ya, args.qry_region, "--qry-region")
        if X is None or Y is None:
            log("warning: %s vs %s: the regions are not in these genomes, skipped" % (xa, ya))
            continue
        if bool(args.ref_region) != bool(args.qry_region):
            X, Y = restrict_axis(X, Y, alns, args, swap, "y" if args.ref_region else "x")
        if args.dot_layout == "auto" and not args.qry_region:
            Y = dot_layout(X, Y, alns, swap)
        blocks = None
        if args.dot_blocks:
            fd = pair_prefix(d, a, b) + ".filter.delta"
            mg, mb = auto_block_params(sum(l for _, l in genomes[a]["seqs"]), sum(l for _, l in genomes[b]["seqs"]))
            blocks = build_blocks(parse_delta(fd), args.block_gap or mg,
                                  args.min_block if args.min_block is not None else mb, args.min_block_alns)
        tr = None
        if use_tracks:
            tr = {"x": private_tracks(d, xa), "y": private_tracks(d, ya)}
            if not tr["x"] and not tr["y"]:
                tr = None
        svgp = "%s_%s__%s.svg" % (prefix, xa, ya)
        fa = lambda nm: genomes[nm].get("aln_path") or genomes[nm]["path"]
        local, window = dot_local(args, pair_prefix(d, a, b) + (".delta" if args.dot_alignments == "raw"
                                                                 else ".filter.delta"), fa(a), fa(b), X, Y, swap)
        n = draw_dotplot(svgp, X, Y, alns, args, title=args.title, blocks=blocks, tracks=tr, swap=swap, local=local,
                         window=window)
        files = save(svgp)
        fd = pair_prefix(d, a, b) + (".delta" if args.dot_alignments == "raw" else ".filter.delta")
        if args.dot_html != "none" and write_dot_html(svgp[:-4] + ".html", X, Y, alns, args, title=args.title, local=local,
                                                     window=window, tracks=tr, blocks=blocks, swap=swap,
                                                     fastas=(fa(xa), fa(ya)), src=fd,
                                                     approx=True if delta_is_approx(fd) else None):
            files.append(svgp[:-4] + ".html")
        log("%s vs %s: %d alignment%s drawn -> %s" % (xa, ya, n, "" if n == 1 else "s", ", ".join(files)))
    if args.grid:
        names = [nm for nm in order if nm in tracks_by]
        pa = {}
        for a, b in pairs:
            al = alns_of(a, b)
            if al is not None:
                pa[(a, b)] = al
        if len(names) >= 2 and pa:
            gp = "%s_grid.svg" % prefix
            draw_dot_grid(gp, [track_axis(tracks_by[nm]) for nm in names], pa, args,
                          title=args.title or "All-vs-all dot plots")
            log("grid of %d genomes -> %s" % (len(names), ", ".join(save(gp))))


# ---------------------------------------------------------------------------
# Simulated genome pairs with their truth (mumsyn simulate), and benchmarks
# (mumsyn bench): timed runs repeated, with run records; the outputs of two
# configurations (CPU and GPU, GenoAstra and the original nucmer) compared byte
# for byte and record by record; accuracy against the truth of simulated pairs
# ---------------------------------------------------------------------------
_ACGT_TABLE = bytes.maketrans(bytes(range(256)), bytes(b"ACGT"[i & 3] for i in range(256)))
SIM_IUPAC = "RYSWKMBDHV"


def sim_seq(rng, n):
    """n random bases"""
    parts = []
    while n > 0:
        k = min(n, 1 << 20)
        parts.append(rng.getrandbits(8 * k).to_bytes(k, "little").translate(_ACGT_TABLE).decode())
        n -= k
    return "".join(parts)


def sim_mutate(rng, s, rate, indel_frac=0.1, max_indel=8, events=None):
    """s with substitutions and small indels (1 to max_indel bp), rate events per base, indel_frac of them indels.
    events: list receiving the indels [(position in s, +length inserted before it | -length deleted from it)]"""
    if rate <= 0 or not s:
        return s
    out, last, n = [], 0, len(s)
    pos = int(rng.expovariate(rate))
    while pos < n:
        out.append(s[last:pos])
        r = rng.random()
        if r < indel_frac / 2:                               # insertion before pos
            k = rng.randint(1, max_indel)
            out.append(sim_seq(rng, k))
            if events is not None:
                events.append((pos, k))
            last = pos
        elif r < indel_frac:                                 # deletion of pos...
            k = min(n - pos, rng.randint(1, max_indel))
            if events is not None:
                events.append((pos, -k))
            last = pos + k
        else:                                                # substitution
            c = s[pos].upper()
            out.append(rng.choice([x for x in "ACGT" if x != c]) if c in "ACGT" else s[pos])
            last = pos + 1
        pos = max(last, pos + 1) + int(rng.expovariate(rate))
    out.append(s[last:])
    return "".join(out)


class SimIndels(object):
    """position after the small indels of a piece: offset in the source -> offset in the mutated piece (None:
    deleted)"""

    def __init__(self, events):
        self.ins_pos, self.ins_cum, self.del_start, self.del_end, self.del_cum = [], [], [], [], []
        ci = cd = 0
        for p, k in sorted(events):
            if k > 0:
                ci += k
                self.ins_pos.append(p)
                self.ins_cum.append(ci)
            else:
                cd += -k
                self.del_start.append(p)
                self.del_end.append(p - k)                   # first position after the deletion
                self.del_cum.append(cd)

    def map(self, o):
        i = bisect.bisect_right(self.del_start, o) - 1
        if i >= 0 and o < self.del_end[i]:
            return None
        j = bisect.bisect_right(self.ins_pos, o) - 1
        return o + (self.ins_cum[j] if j >= 0 else 0) - (self.del_cum[i] if i >= 0 else 0)


SIM_DEFAULTS = {"size": 5000000, "chroms": 4, "divergence": 0.01, "indel_frac": 0.1, "inversions": 3,
                "translocations": 1, "deletions": 4, "insertions": 4, "duplications": 4, "dup_divergence": 0.01,
                "repeats": 0.05, "n_runs": 3, "iupac": 0.00002, "seed": 1}


def simulate_pair(out, o):
    """A.fa (the reference), B.fa (derived from A: rearrangements, long indels, duplications, N runs, IUPAC codes,
    substitutions and small indels), truth.tsv (each piece of B and where it comes from in A), truth_indels.tsv
    (the small indels of each piece, for exact positions), events.tsv, sim.json"""
    o = dict(SIM_DEFAULTS, **o)
    rng = random.Random(o["seed"])
    os.makedirs(out, exist_ok=True)
    w = [1.4 - 0.8 * i / max(1, o["chroms"] - 1) for i in range(o["chroms"])]
    sizes = [max(20000, int(o["size"] * x / sum(w))) for x in w]
    A = dict(("Chr%d" % (i + 1), sim_seq(rng, n)) for i, n in enumerate(sizes))
    # repeat families shared by both genomes (copies overwrite the sequence: the sizes do not change)
    want = int(o["size"] * o["repeats"])
    if want > 0:
        cons = [sim_seq(rng, rng.randint(1000, 6000)) for _ in range(10)]
        names, wts, got, ins = list(A), [len(A[c]) for c in A], 0, defaultdict(list)
        while got < want:
            c = rng.choices(names, wts)[0]
            cp = sim_mutate(rng, cons[rng.randrange(len(cons))], 0.02)
            cp = revcomp(cp) if rng.random() < 0.5 else cp
            if len(cp) < len(A[c]):
                ins[c].append((rng.randrange(len(A[c]) - len(cp)), cp))
                got += len(cp)
        for c, L in ins.items():
            s, parts, last = A[c], [], 0
            for p, cp in sorted(L):
                if p < last:
                    continue
                parts += [s[last:p], cp]
                last = p + len(cp)
            parts.append(s[last:])
            A[c] = "".join(parts)
    # B: lists of pieces {a: (seq, start, end) or None, st, kind, seq (novel), div (extra divergence)}
    B = [[{"a": (c, 1, len(A[c])), "st": "+", "kind": "collinear"}] for c in A]
    events, deleted = [], []

    def plen(p):
        return p["a"][2] - p["a"][1] + 1 if p["a"] else len(p["seq"])

    def cut(ch, off):
        """a piece boundary at offset off of chromosome ch (0 < off < length); False if it falls in a novel piece"""
        pos = 0
        for i, p in enumerate(ch):
            L = plen(p)
            if off == pos or off == pos + L:
                return True
            if pos < off < pos + L:
                if not p["a"]:
                    return False
                c, s, e = p["a"]
                k = off - pos
                if p["st"] == "+":
                    a1, a2 = (c, s, s + k - 1), (c, s + k, e)
                else:
                    a1, a2 = (c, e - k + 1, e), (c, s, e - k)
                ch[i:i + 1] = [dict(p, a=a1), dict(p, a=a2)]
                return True
            pos += L
        return False

    def index_at(ch, off):
        pos = 0
        for i, p in enumerate(ch):
            if pos == off:
                return i
            pos += plen(p)
        return len(ch)

    def chrom_len(ch):
        return sum(plen(p) for p in ch)

    def a_at(ch, off):
        """A position of the base at offset off of a B chromosome (None in a novel piece)"""
        pos = 0
        for p in ch:
            L = plen(p)
            if off < pos + L:
                if not p["a"]:
                    return None
                c, s, e = p["a"]
                return (c, s + off - pos if p["st"] == "+" else e - (off - pos))
            pos += L
        return None

    def pick(minlen, maxfrac, maxlen):
        for _ in range(200):
            j = rng.choices(range(len(B)), [chrom_len(ch) for ch in B])[0]
            n = chrom_len(B[j])
            hi = min(maxlen, int(n * maxfrac))
            if hi < minlen:
                continue
            L = rng.randint(minlen, hi)
            off = rng.randint(1, n - L - 1)
            ch = B[j]
            if cut(ch, off) and cut(ch, off + L):
                return j, off, L
        return None
    for _ in range(o["translocations"]):
        if len(B) < 2:
            break
        j, k = rng.sample(range(len(B)), 2)
        oj, ok = rng.randint(chrom_len(B[j]) // 4, chrom_len(B[j]) * 3 // 4), \
            rng.randint(chrom_len(B[k]) // 4, chrom_len(B[k]) * 3 // 4)
        if not (cut(B[j], oj) and cut(B[k], ok)):
            continue
        aj, ak = a_at(B[j], oj), a_at(B[k], ok)
        ij, ik = index_at(B[j], oj), index_at(B[k], ok)
        tj, tk = B[j][ij:], B[k][ik:]
        for p in tj + tk:
            if p["kind"] == "collinear":
                p["kind"] = "translocated"
        B[j], B[k] = B[j][:ij] + tk, B[k][:ik] + tj
        events.append(("translocation", aj, ak))
    for _ in range(o["inversions"]):
        r = pick(5000, 0.12, 400000)
        if not r:
            continue
        j, off, L = r
        a0, a1 = a_at(B[j], off), a_at(B[j], off + L - 1)
        i0, i1 = index_at(B[j], off), index_at(B[j], off + L)
        mid = B[j][i0:i1][::-1]
        for p in mid:
            p["st"] = "-" if p["st"] == "+" else "+"
            p["kind"] = "inverted" if p["kind"] == "collinear" else p["kind"]
        B[j][i0:i1] = mid
        events.append(("inversion", a0, a1))
    for _ in range(o["deletions"]):
        r = pick(1000, 0.05, 20000)
        if not r:
            continue
        j, off, L = r
        i0, i1 = index_at(B[j], off), index_at(B[j], off + L)
        for p in B[j][i0:i1]:
            if p["a"]:
                deleted.append(p["a"])
        events.append(("deletion", a_at(B[j], off), a_at(B[j], off + L - 1)))
        del B[j][i0:i1]
    for _ in range(o["insertions"]):
        j = rng.randrange(len(B))
        off = rng.randint(1, chrom_len(B[j]) - 1)
        if cut(B[j], off):
            B[j].insert(index_at(B[j], off), {"a": None, "st": "+", "kind": "novel", "seq": sim_seq(rng, rng.randint(1000, 20000))})
            events.append(("insertion", a_at(B[j], off - 1), None))
    for _ in range(o["duplications"]):
        c = rng.choice(list(A))
        L = rng.randint(5000, min(50000, len(A[c]) // 4))
        s = rng.randint(1, len(A[c]) - L)
        j = rng.randrange(len(B))
        off = rng.randint(1, chrom_len(B[j]) - 1)
        if cut(B[j], off):
            B[j].insert(index_at(B[j], off), {"a": (c, s, s + L - 1), "st": rng.choice("+-"), "kind": "duplicate",
                                              "div": o["dup_divergence"]})
            events.append(("duplication", (c, s), (c, s + L - 1)))
    # the sequences of B, the truth
    Bseq, truth, indels = {}, [], []
    for j, ch in enumerate(B):
        name, parts, pos = "b%d" % (j + 1), [], 1
        for p in ch:
            if p["a"]:
                c, s, e = p["a"]
                src = A[c][s - 1:e]
                src = revcomp(src) if p["st"] == "-" else src
            else:
                src = p["seq"]
            ev = []
            sq = sim_mutate(rng, src, o["divergence"] + p.get("div", 0), o["indel_frac"], events=ev)
            k = len(truth)
            truth.append((name, pos, pos + len(sq) - 1) + ((c, s, e) if p["a"] else (None, None, None)) +
                         (p["st"], p["kind"], len(src)))
            indels.extend((k, x, d) for x, d in ev)
            parts.append(sq)
            pos += len(sq)
        Bseq[name] = "".join(parts)
    nruns = []
    for _ in range(o["n_runs"]):
        nm = rng.choice(list(Bseq))
        L = rng.randint(100, 5000)
        if len(Bseq[nm]) > L + 2:
            p = rng.randint(1, len(Bseq[nm]) - L - 1)
            Bseq[nm] = Bseq[nm][:p - 1] + "N" * L + Bseq[nm][p - 1 + L:]
            nruns.append((nm, p, p + L - 1))
    if o["iupac"] > 0:
        for nm in list(Bseq):
            s = list(Bseq[nm])
            k = int(len(s) * o["iupac"])
            for p in rng.sample(range(len(s)), min(k, len(s))):
                if s[p] != "N":
                    s[p] = rng.choice(SIM_IUPAC)
            Bseq[nm] = "".join(s)
    write_fasta(os.path.join(out, "A.fa"), sorted(A.items(), key=lambda t: natural_key(t[0])), 70)
    write_fasta(os.path.join(out, "B.fa"), sorted(Bseq.items(), key=lambda t: natural_key(t[0])), 70)
    with open(os.path.join(out, "truth.tsv"), "w") as f:
        f.write("#piece\tB_seq\tB_start\tB_end\tA_seq\tA_start\tA_end\tstrand\tkind\tsource_len\n")
        for k, t in enumerate(truth):
            f.write("\t".join(str(k) if i < 0 else ("-" if v is None else str(v)) for i, v in
                              [(-1, k)] + list(enumerate(t))) + "\n")
        for c, s, e in deleted:
            f.write("-\t-\t-\t-\t%s\t%d\t%d\t-\tdeleted\t%d\n" % (c, s, e, e - s + 1))
    with open(os.path.join(out, "truth_indels.tsv"), "w") as f:
        f.write("#piece\tposition\tindel\n")
        for k, x, d in indels:
            f.write("%d\t%d\t%d\n" % (k, x, d))
    with open(os.path.join(out, "events.tsv"), "w") as f:
        f.write("#event\tA_seq\tA_pos\tA_seq2\tA_pos2\n")
        for ev, p1, p2 in events:
            f.write("%s\t%s\t%s\t%s\t%s\n" % (ev, p1[0] if p1 else "-", p1[1] if p1 else "-",
                                              p2[0] if p2 else "-", p2[1] if p2 else "-"))
    with open(os.path.join(out, "n_runs.tsv"), "w") as f:
        f.write("#B_seq\tstart\tend\n")
        for t in nruns:
            f.write("%s\t%d\t%d\n" % t)
    meta = dict(o, version=VERSION, A=dict((c, len(s)) for c, s in A.items()), B=dict((c, len(s)) for c, s in Bseq.items()))
    with open(os.path.join(out, "sim.json"), "w") as f:
        json.dump(meta, f, indent=1)
    return meta


class SimTruth(object):
    """the truth of a simulated pair (simulate_pair): the B positions of an A position (its piece, the duplicates of
    it), exact through the small indels"""

    def __init__(self, d):
        self.pieces, by = [], defaultdict(list)
        with open(os.path.join(d, "truth.tsv")) as f:
            for line in f:
                if line.startswith("#"):
                    continue
                t = line.rstrip("\n").split("\t")
                if t[0] == "-" or t[4] == "-":
                    continue
                p = {"k": int(t[0]), "b": t[1], "bs": int(t[2]), "be": int(t[3]), "a": t[4], "as": int(t[5]),
                     "ae": int(t[6]), "st": t[7], "kind": t[8]}
                self.pieces.append(p)
                by[p["a"]].append(p)
        ev = defaultdict(list)
        with open(os.path.join(d, "truth_indels.tsv")) as f:
            for line in f:
                if not line.startswith("#"):
                    k, x, dl = (int(v) for v in line.split("\t"))
                    ev[k].append((x, dl))
        self.maps = dict((p["k"], SimIndels(ev.get(p["k"], []))) for p in self.pieces)
        self.by = {}
        for a, L in by.items():
            L.sort(key=lambda p: p["as"])
            pm, m = [], 0
            for p in L:
                m = max(m, p["ae"])
                pm.append(m)
            self.by[a] = ([p["as"] for p in L], L, pm)
        self.nruns = defaultdict(list)
        with open(os.path.join(d, "n_runs.tsv")) as f:
            for line in f:
                if not line.startswith("#"):
                    t = line.split("\t")
                    self.nruns[t[0]].append((int(t[1]), int(t[2])))

    def b_of(self, a, x, covered=None):
        """[(B seq, B position, strand)] of the A position a:x. covered (a list): receives True when a piece of B
        comes from a:x but the base is not in B (a small deletion, a run of N)"""
        e = self.by.get(a)
        if not e:
            return []
        starts, L, pm = e
        i, res = bisect.bisect_right(starts, x) - 1, []
        while i >= 0 and pm[i] >= x:
            p = L[i]
            if p["ae"] >= x:
                o = x - p["as"] if p["st"] == "+" else p["ae"] - x
                m = self.maps[p["k"]].map(o)
                y = p["bs"] + m if m is not None else None
                if y is not None and not any(s <= y <= e for s, e in self.nruns.get(p["b"], ())):
                    res.append((p["b"], y, p["st"]))
                elif covered is not None:
                    covered.append(True)
            i -= 1
        return res


def sim_accuracy(delta, truth_dir, samples=20000, tol=20, seed=1):
    """precision (sampled aligned positions mapped where the truth says, within tol bp) and recall (sampled A
    positions that the truth maps to B, mapped there by an alignment) of the alignments of a simulated pair"""
    T = SimTruth(truth_dir)
    alns = sorted(parse_delta_full(delta), key=lambda a: (a.r, a.s1, a.e1, a.q, a.s2, a.e2))   # any record order
    rng = random.Random(seed)
    ok = n = 0
    tot = sum(a.e1 - a.s1 + 1 for a in alns)
    if tot:
        for a in alns:
            k = max(1, int(round(samples * (a.e1 - a.s1 + 1) / float(tot))))
            for _ in range(k):
                x = rng.randint(a.s1, a.e1)
                if not a.ref_matched(x):      # a reference base against a gap: not an aligned position
                    continue
                cov = []
                want = T.b_of(a.r, x, cov)
                if not want and cov:          # a base absent from B (small deletion, N): no right answer
                    continue
                y = a.ref_to_qry(x)
                n += 1
                if any(b == a.q and abs(p - y) <= tol for b, p, _ in want):
                    ok += 1
    idx = PosIndex(alns, True)
    lens = [(p["a"], p["as"], p["ae"]) for p in T.pieces]
    tl = sum(e - s + 1 for _, s, e in lens)
    rec_n = rec_ok = 0
    for _ in range(samples if tl else 0):
        r = rng.randrange(tl)
        for a, s, e in lens:
            if r < e - s + 1:
                x = s + r
                break
            r -= e - s + 1
        want = T.b_of(a, x)
        if not want:
            continue
        rec_n += 1
        got = idx.map(a, x, True)
        if any(q == b and abs(p - y) <= tol for q, y, _, _ in got for b, p, _ in want):
            rec_ok += 1
    return {"precision": round(ok / float(n), 5) if n else None, "recall": round(rec_ok / float(rec_n), 5) if rec_n else None,
            "precision_n": n, "recall_n": rec_n}


def delta_canonical(path):
    """the records of a delta file without its header line (the file names): sorted, for comparisons"""
    return delta_records(path)


def compare_outputs(p1, p2):
    """two delta files: identical bytes (apart from the file names of the header), identical records in another
    order, or the number of records of each one not in the other"""
    def body(p):
        with open(p, "rb") as f:
            f.readline()
            return f.read()
    if body(p1) == body(p2):
        return {"same": "bytes", "only_1": 0, "only_2": 0}
    r1, r2 = Counter(delta_canonical(p1)), Counter(delta_canonical(p2))
    o1, o2 = sum((r1 - r2).values()), sum((r2 - r1).values())
    return {"same": "records" if not o1 and not o2 else "no", "only_1": o1, "only_2": o2}


def bench_configs(args):
    """[{id, engine, preset, threads, gpu, tool}] of the options of mumsyn bench"""
    res = []
    engines = [e.strip() for e in args.engines.split(",") if e.strip()]
    for e in engines:
        if e not in ("mummer", "minimap2", "winnowmap2", "lastz", "upstream"):
            die("--engines: unknown engine %s (mummer, minimap2, winnowmap2, lastz, upstream)" % e)
    gpus = [g.strip() for g in args.gpu.split(",") if g.strip()]
    for g in gpus:
        if g not in ("off", "on", "emulate"):
            die("--gpu: off, on or emulate (testing)")
    for e in engines:
        for t in [int(x) for x in str(args.threads).split(",") if x.strip()]:
            for g in (gpus if e == "mummer" else ["off"]):
                cid = "%s_t%d%s" % (e, t, "" if g == "off" else "_gpu" if g == "on" else "_gpuemu")
                res.append({"id": cid, "engine": e, "preset": args.preset if e in ("minimap2", "winnowmap2", "lastz") else None,
                            "threads": t, "gpu": g})
    seen, out = set(), []
    for c in res:
        if c["id"] not in seen:
            seen.add(c["id"])
            out.append(c)
    return out


def bench_cmd(c, ref, qry, pre, nucmer, upstream, extra):
    if c["engine"] == "upstream":
        return [upstream, "-t", str(c["threads"]), "-p", pre] + extra + [ref, qry]
    cmd = [nucmer, "-t", str(c["threads"]), "-p", pre]
    if c["engine"] != "mummer":
        cmd += ["--aligner", c["engine"]]
        if c["preset"]:
            cmd += ["--preset", c["preset"]]
    if c["gpu"] in ("on", "emulate"):
        cmd += ["--gpu", "--gpu-stats"] + (["--gpu-emulate"] if c["gpu"] == "emulate" else [])
    return cmd + extra + [ref, qry]


def drop_caches():
    """empty the page cache (root only): the next run reads its inputs from the disk"""
    try:
        subprocess.run(["sync"], timeout=600)
        with open("/proc/sys/vm/drop_caches", "w") as f:
            f.write("3\n")
        return True
    except (OSError, subprocess.SubprocessError):
        return False


BENCH_MANIFEST_COLS = ("run", "dataset", "config", "engine", "preset", "threads", "gpu", "repeat", "cache", "ref",
                       "ref_sha256", "qry", "qry_sha256", "command", "start")
BENCH_METRIC_COLS = ("run", "dataset", "config", "repeat", "cache", "exit", "wall_s", "user_s", "sys_s", "max_rss_mb",
                     "tree_rss_mb", "gpu_mib", "alignments", "aligned_bp", "output_bytes", "gpu_fallback",
                     "precision", "recall", "precision_1to1", "recall_1to1", "bp_found", "bp_width_median",
                     "bp_distance_max")


def do_bench(args):
    """mumsyn bench: each dataset (pairs of FASTA files, or simulated pairs) aligned by each configuration, repeated;
    OUT/manifest.tsv, OUT/raw/RUN/, OUT/metrics.tsv, OUT/consistency.tsv, OUT/summary.tsv, OUT/run_manifest.json"""
    out = os.path.abspath(args.out)
    os.makedirs(os.path.join(out, "raw"), exist_ok=True)
    datasets = []
    for spec in args.pair or []:
        if "=" in spec and os.path.isfile(spec.split("=", 1)[1].split(",")[0]):
            name, files = spec.split("=", 1)
        else:
            name, files = None, spec
        fs = files.split(",")
        if len(fs) != 2 or not all(os.path.isfile(f) for f in fs):
            die("--pair [NAME=]REF.fa,QRY.fa: %s" % spec)
        datasets.append({"name": name or "%s_vs_%s" % (genome_label(fs[0]), genome_label(fs[1])),
                         "ref": os.path.abspath(fs[0]), "qry": os.path.abspath(fs[1]), "truth": None})
    for spec in args.simulate or []:
        o = {}
        for kv in spec.split(","):
            if not kv.strip():
                continue
            k, _, v = kv.partition("=")
            k = k.strip().replace("-", "_")
            if k not in SIM_DEFAULTS:
                die("--simulate: unknown parameter %s (%s)" % (k, ", ".join(sorted(SIM_DEFAULTS))))
            o[k] = parse_pos(v) if k == "size" else (float(v) if isinstance(SIM_DEFAULTS[k], float) else int(v))
        seeds = [o.get("seed", 1)] if args.seeds is None else list(range(1, args.seeds + 1))
        for sd in seeds:
            oo = dict(o, seed=sd)
            name = "sim_%s_div%s_seed%d" % (fmt_bp(oo.get("size", SIM_DEFAULTS["size"])).replace(" ", ""),
                                            ("%g" % (100 * oo.get("divergence", SIM_DEFAULTS["divergence"]))), sd)
            d = os.path.join(out, "data", name)
            if not os.path.isfile(os.path.join(d, "sim.json")) or read_json(os.path.join(d, "sim.json")).get("seed") != sd:
                log("bench: simulating %s" % name)
                simulate_pair(d, oo)
            datasets.append({"name": name, "ref": os.path.join(d, "A.fa"), "qry": os.path.join(d, "B.fa"), "truth": d})
    if not datasets:
        die("nothing to run: give --pair REF.fa,QRY.fa or --simulate size=5M,divergence=0.01")
    configs = bench_configs(args)
    nucmer = find_tool("nucmer")
    upstream = None
    if any(c["engine"] == "upstream" for c in configs):
        upstream = args.upstream
        if not upstream or not os.path.isfile(upstream):
            die("--engines upstream: give --upstream PATH, the nucmer of the original MUMmer 4.0.1")
    extra = shlex.split(args.nucmer_args or "")
    known = known_files(out)
    files = {}
    for ds in datasets:
        for k in ("ref", "qry"):
            if ds[k] not in files:
                files[ds[k]] = file_record(ds[k], known.get(ds[k]))
    man = RunManifest(out, "bench", list(files.values()), run_options(args))
    mrows, metrics = [], []
    can_drop = args.drop_caches and drop_caches()
    if args.drop_caches and not can_drop:
        log("bench: cannot empty the page cache (root only): the first repeat of each run is labelled 'first'")
    try:
        for ds in datasets:
            for c in configs:
                for rep in range(1, args.repeats + 1):
                    run_id = "%s__%s__r%d" % (ds["name"], c["id"], rep)
                    rd = os.path.join(out, "raw", run_id)
                    os.makedirs(rd, exist_ok=True)
                    pre = os.path.join(rd, "out")
                    cmd = bench_cmd(c, ds["ref"], ds["qry"], pre, nucmer, upstream, extra)
                    cache = "warm" if rep > 1 else ("cold" if can_drop and drop_caches() else "first")
                    log("bench: %s (%s)" % (run_id, cache))
                    with open(os.path.join(rd, "log.txt"), "w") as lf:
                        lf.write("# " + " ".join(shlex.quote(x) for x in cmd) + "\n")
                        lf.flush()
                        rc, rec = run_tracked(cmd, c["id"], stdout=lf, stderr=lf, gpu=c["gpu"] == "on")
                    rec.update(run=run_id, dataset=ds["name"], config=c["id"], repeat=rep, cache=cache)
                    with open(os.path.join(rd, "run.json"), "w") as f:
                        json.dump(rec, f, indent=1)
                    mrows.append([run_id, ds["name"], c["id"], c["engine"], c["preset"] or "-", c["threads"], c["gpu"],
                                  rep, cache, ds["ref"], files[ds["ref"]]["sha256"], ds["qry"], files[ds["qry"]]["sha256"],
                                  " ".join(shlex.quote(x) for x in cmd), rec["start"]])
                    m = dict(rec)
                    delta = pre + ".delta"
                    if rc == 0 and os.path.isfile(delta):
                        al = parse_delta(delta)
                        m["alignments"] = len(al)
                        m["aligned_bp"] = sum(a.re - a.rs + 1 for a in al)
                        m["output_bytes"] = os.path.getsize(delta)
                        if c["gpu"] != "off":
                            with open(os.path.join(rd, "log.txt")) as lf:
                                gs = gpu_stats_of(lf.read())
                            m["gpu_fallback"] = gs.get("fallback")
                        if ds["truth"] and rep == 1 and not args.no_accuracy:
                            acc = sim_accuracy(delta, ds["truth"], args.accuracy_samples)
                            m.update(precision=acc["precision"], recall=acc["recall"])
                            fd = pre + ".filter.delta"         # and after delta-filter -1
                            with open(fd, "w") as fo:
                                r1 = subprocess.run([find_tool("delta-filter"), "-1", delta], stdout=fo,
                                                    stderr=subprocess.DEVNULL).returncode
                            if r1 == 0:
                                a1 = sim_accuracy(fd, ds["truth"], args.accuracy_samples)
                                m.update(precision_1to1=a1["precision"], recall_1to1=a1["recall"])
                                acc.update(precision_1to1=a1["precision"], recall_1to1=a1["recall"])
                                # breakpoints of the synteny blocks (default block parameters) against the truth
                                meta = read_json(os.path.join(ds["truth"], "sim.json")) or {}
                                mg, mb = auto_block_params(sum(meta.get("A", {}).values()), sum(meta.get("B", {}).values()))
                                ev = eval_breakpoints(block_breakpoints(build_blocks(parse_delta(fd), mg, mb)),
                                                      sim_true_breakpoints(ds["truth"]))
                                fw = sorted(x["width"] for x in ev if x["found"])
                                m.update(bp_found="%d/%d" % (len(fw), len(ev)),
                                         bp_width_median=percentile(fw, 0.5) if fw else None,
                                         bp_distance_max=max([x["distance"] for x in ev if x["found"]] or [None]))
                                acc.update(bp_found=m["bp_found"], bp_width_median=m["bp_width_median"])
                                with open(os.path.join(rd, "breakpoints_eval.tsv"), "w") as f:
                                    f.write("#seq\tpos\tfound\tdistance\twidth\ttype\n")
                                    for x in ev:
                                        f.write("%s\t%d\t%s\t%s\t%s\t%s\n" % (x["seq"], x["pos"], "yes" if x["found"] else "no",
                                                                           "-" if x["distance"] is None else x["distance"],
                                                                           "-" if x["width"] is None else x["width"],
                                                                           x["type"] or "-"))
                            os.remove(fd)
                            ds.setdefault("acc", {})[c["id"]] = acc
                    metrics.append(m)
            man.write()
    except BaseException as e:
        man.finish("interrupted" if isinstance(e, KeyboardInterrupt) else "failed")
        raise
    with open(os.path.join(out, "manifest.tsv"), "w") as f:
        f.write("#" + "\t".join(BENCH_MANIFEST_COLS) + "\n")
        for r in mrows:
            f.write("\t".join(str(v) for v in r) + "\n")
    with open(os.path.join(out, "metrics.tsv"), "w") as f:
        f.write("#" + "\t".join(BENCH_METRIC_COLS) + "\n")
        for m in metrics:
            g = m.get("gpu_mib")
            row = [m.get(k) for k in BENCH_METRIC_COLS]
            row[BENCH_METRIC_COLS.index("gpu_mib")] = ";".join("%s=%d" % kv for kv in sorted(g.items())) if g else None
            f.write("\t".join("-" if v is None else str(v) for v in row) + "\n")
    # outputs of the configurations compared with the first one of the same engine family (first repeat)
    cons = []
    for ds in datasets:
        first = {}
        for c in configs:
            fam = "mummer" if c["engine"] in ("mummer", "upstream") else c["engine"]
            p = os.path.join(out, "raw", "%s__%s__r1" % (ds["name"], c["id"]), "out.delta")
            if not os.path.isfile(p):
                continue
            if fam not in first:
                first[fam] = (c["id"], p)
                continue
            r = compare_outputs(first[fam][1], p)
            cons.append([ds["name"], first[fam][0], c["id"], r["same"], r["only_1"], r["only_2"]])
        for c in configs:                                  # repeats of a configuration
            p1 = os.path.join(out, "raw", "%s__%s__r1" % (ds["name"], c["id"]), "out.delta")
            for rep in range(2, args.repeats + 1):
                p2 = os.path.join(out, "raw", "%s__%s__r%d" % (ds["name"], c["id"], rep), "out.delta")
                if os.path.isfile(p1) and os.path.isfile(p2):
                    r = compare_outputs(p1, p2)
                    cons.append([ds["name"], c["id"] + " r1", c["id"] + " r%d" % rep, r["same"], r["only_1"], r["only_2"]])
    with open(os.path.join(out, "consistency.tsv"), "w") as f:
        f.write("#dataset\tconfig_1\tconfig_2\tsame\tonly_1\tonly_2\n")
        for r in cons:
            f.write("\t".join(str(v) for v in r) + "\n")
    if not args.keep_all:                              # the outputs of the repeats once compared
        for p in glob.glob(os.path.join(out, "raw", "*__r*", "out.delta")):
            if not p.endswith("__r1" + os.sep + "out.delta"):
                os.remove(p)
    # summary: median and range of the repeats
    rows = []
    for ds in datasets:
        for c in configs:
            ms = [m for m in metrics if m.get("dataset") == ds["name"] and m.get("config") == c["id"] and m.get("exit") == 0]
            if not ms:
                rows.append([ds["name"], c["id"], 0] + ["-"] * 11)
                continue
            w = sorted(m["wall_s"] for m in ms)
            mem = sorted(m.get("tree_rss_mb") or m.get("max_rss_mb") or 0 for m in ms)
            acc = (ds.get("acc") or {}).get(c["id"]) or {}
            rows.append([ds["name"], c["id"], len(ms), "%.3f" % percentile(w, 0.5), "%.3f" % w[0], "%.3f" % w[-1],
                         "%.1f" % percentile(mem, 0.5), ms[0].get("alignments", "-"),
                         acc.get("precision", "-"), acc.get("recall", "-"), acc.get("precision_1to1", "-"),
                         acc.get("recall_1to1", "-"), acc.get("bp_found", "-"),
                         "-" if acc.get("bp_width_median") is None else acc.get("bp_width_median")])
    with open(os.path.join(out, "summary.tsv"), "w") as f:
        f.write("#dataset\tconfig\truns\twall_s_median\twall_s_min\twall_s_max\tpeak_rss_mb_median\talignments\t"
                "precision\trecall\tprecision_1to1\trecall_1to1\tbreakpoints_found\tbreakpoint_width_median\n")
        for r in rows:
            f.write("\t".join(str(v) for v in r) + "\n")
    bad = [m for m in metrics if m.get("exit") != 0]
    diff = [r for r in cons if r[3] == "no"]
    man.finish("done" if not bad else "partly failed")
    log("bench: %d runs (%d failed), %d comparisons (%d different): %s" % (len(metrics), len(bad), len(cons), len(diff), out))
    for r in rows:
        log("  %s %s: %s s (median of %s), precision %s, recall %s (after delta-filter -1: %s, %s), breakpoints %s "
            "(median width %s bp)" % (r[0], r[1], r[3], r[2], r[8], r[9], r[10], r[11], r[12], r[13]))
    for r in diff:
        log("  DIFFERENT: %s: %s vs %s: %s / %s records only in one" % (r[0], r[1], r[2], r[4], r[5]))
    return 1 if bad or (diff and args.strict) else 0


def do_simulate(args):
    o = {}
    for k in SIM_DEFAULTS:
        v = getattr(args, k, None)
        if v is not None:
            o[k] = v
    meta = simulate_pair(os.path.abspath(args.out), o)
    log("simulated pair in %s: A %s in %d sequences, B %s in %d sequences (seed %d)" % (
        args.out, fmt_bp(sum(meta["A"].values())), len(meta["A"]), fmt_bp(sum(meta["B"].values())), len(meta["B"]),
        meta["seed"]))
    return 0


def main():
    ap = argparse.ArgumentParser(
        prog="mumsyn",
        description="Many-to-many whole genome alignment (nucmer engines: mummer, minimap2, winnowmap2, lastz) "
                    "and JCVI-like synteny plots (karyotype, dot plots, coverage matrix).")
    ap.add_argument("--version", action="version", version="mumsyn (GenoAstra %s)" % VERSION)
    sub = ap.add_subparsers(dest="cmd")
    r = sub.add_parser("run", help="align all the pairs of genomes and plot")
    r.add_argument("genomes", nargs="*", metavar="[LABEL=]GENOME.fa",
                   help="genome FASTA files (optionally gzipped), at least 2")
    r.add_argument("-o", "--out", required=True, help="output directory")
    r.add_argument("-g", "--genome-list", help="file with one genome per line: LABEL<TAB>FASTA (or FASTA)")
    r.add_argument("-d", "--genome-dir", action="append",
                   help="directory: all its FASTA files (.fa .fasta .fna .fas .fsa, optionally .gz) are genomes (repeatable)")
    a = r.add_argument_group("alignment")
    a.add_argument("--aligner", default="minimap2",
                   help="alignment engine(s), comma separated, or all: mummer, minimap2, winnowmap2, lastz "
                        "(default minimap2). Several engines: one result directory per method and a comparison report")
    a.add_argument("--chain", help="collinearity module(s) of the mummer engine, comma separated, or all: mgaps "
                                   "(default), minimap2, minimap2-rmq, winnowmap2. Each one is a method (mummer+minimap2, ...)")
    a.add_argument("--preset", help="nucmer --preset, for the engines it fits (minimap2/winnowmap2: asm5, asm10, asm20; "
                                    "lastz: default, fast)")
    a.add_argument("--minimap2-preset", help="preset of the minimap2 engine (asm5, asm10, asm20)")
    a.add_argument("--winnowmap2-preset", help="preset of the winnowmap2 engine (asm5, asm10, asm20)")
    a.add_argument("--lastz-preset", help="preset of the lastz engine (default, fast)")
    a.add_argument("--lastz-repeat", metavar="MODE",
                   help="filter frequent target seed words for LASTZ only: off (default), auto (0.9998) "
                        "or a distinct-word quantile between 0 and 1")
    a.add_argument("--engine-opts", help="nucmer --engine-opts (options of the engine, a single minimap2/winnowmap2/lastz engine)")
    a.add_argument("--minimap2-opts", help="options of the minimap2 engine (minimap2 syntax, e.g. \"-N 20\")")
    a.add_argument("--winnowmap2-opts", help="options of the winnowmap2 engine (minimap2 syntax)")
    a.add_argument("--lastz-opts", help="options of the lastz engine (LASTZ syntax, e.g. \"--step=10 --chain\")")
    a.add_argument("--nucmer-args", default="", help="other nucmer options of the mummer engine, e.g. \"--maxmatch -l 30\"")
    a.add_argument("--alt-args", default="", help="other nucmer options of the minimap2/winnowmap2/lastz engines, e.g. \"--primary-only\"")
    a.add_argument("--index-cache", nargs="?", const="auto", metavar="DIR",
                   help="mummer engine: the suffix array of a genome that is the reference of several pairs is built "
                        "once and loaded by each pair (same alignments); kept in DIR (default OUT/index_cache) under "
                        "the checksum of the genome, for later runs. Disk: about 9 bytes per base (17 above 4 Gb)")
    a.add_argument("--gpu", action="store_true", help="nucmer --gpu (mummer engine)")
    a.add_argument("--gpu-devices", help="GPU devices for the parallel pairs, e.g. 0,1: each pair uses one free device (with -j 2)")
    a.add_argument("--pin-cpus", choices=["auto", "none"], default="auto",
                   help="with -j 2 or more on several GPUs: auto (default) pins each nucmer to the CPUs next to its "
                        "GPU (taskset; devices that share CPUs get equal parts), none leaves them to the system")
    a.add_argument("--cpu-sets", help="CPU lists for the GPU jobs, one per device of --gpu-devices in that order, e.g. "
                                      "'24-39;48-63' (taskset -c)")
    a.add_argument("-t", "--threads", type=int, default=4, help="threads per alignment (default 4)")
    a.add_argument("-j", "--jobs", type=int, default=1, help="pairs aligned in parallel (default 1)")
    a.add_argument("--pairs", choices=["all", "adjacent", "ref"], default="all",
                   help="all pairs (default), adjacent genomes in the input order, or first genome against the others")
    a.add_argument("--filter", choices=["1", "m", "r", "q", "g", "none"], default="1",
                   help="delta-filter mode: 1 one-to-one (default), m many-to-many, r / q best per reference / query position, g global")
    a.add_argument("--min-identity", type=float, default=0, help="delta-filter -i (default 0)")
    a.add_argument("--min-aln-len", type=int, default=0, help="delta-filter -l (default 0)")
    a.add_argument("--tmpdir", help="temporary directory of the lastz engine")
    a.add_argument("--force", action="store_true",
                   help="realign the pairs already aligned (default: reuse an alignment made with the same nucmer command)")
    add_busco_args(r)
    add_tree_args(r)
    add_plot_args(r)
    df = sub.add_parser("diff", help="differences between the results of the alignment methods of a previous "
                                     "multi-method run (--aligner with several engines)")
    df.add_argument("-o", "--out", required=True, help="output directory of 'mumsyn run'")
    df.add_argument("--methods", help="methods to compare, comma separated (default: all)")
    add_diff_args(df)
    dp = sub.add_parser("dotplot", help="dot plots of pairs of genomes: alignment files (delta, PAF, SAM, BAM, MAF, "
                                        "BLAST tabular) or the pairs of a previous run (-o)",
                        description="Dot plots of pairs of genomes, from delta files (nucmer, delta-filter), PAF "
                                    "files (minimap2) or the pairs of a mumsyn run / nucmer --multi output (-o). "
                                    "SVG, and PNG / PDF with rsvg-convert or cairosvg.")
    dp.add_argument("alignments", nargs="*", help="alignment files (delta, PAF, SAM, BAM, MAF, BLAST tabular): one dot "
                                                    "plot each (PREFIX.dotplot.svg, ...)")
    dp.add_argument("-o", "--out", help="output directory of mumsyn run / nucmer --multi: dot plots of its pairs")
    dp.add_argument("-p", "--prefix", help="output prefix (default: the alignment file without .delta / .paf + "
                                           "'.dotplot'; run: RUN/plots/dotplot, or dotplot_zoom with regions)")
    dp.add_argument("--pairs", help="run: pairs to draw, A:B,A:C (A horizontal; default: all the pairs)")
    dp.add_argument("--method", help="run with several alignment methods: only this method (default: all)")
    dp.add_argument("--grid", action="store_true", help="run: also the all-vs-all grid of the genomes")
    dp.add_argument("--ref-region", help="sequences or regions of the horizontal genome, in order: "
                                         "chr1,chr2:1-5000000,chr3:2.5M-4M")
    dp.add_argument("--qry-region", help="sequences or regions of the vertical genome")
    dp.add_argument("--ref-name", help="name of the horizontal genome (alignment files; default: FASTA file name "
                                       "in the delta header, 'reference' for PAF)")
    dp.add_argument("--qry-name", help="name of the vertical genome")
    dp.add_argument("--sort-seqs", choices=["name", "length", "file"], default="name",
                    help="alignment files: order of the sequences (default name: chr1, chr2, ..., chr10)")
    dp.add_argument("--max-seqs", type=int, default=500,
                    help="alignment files: at most this many sequences per axis, longest first (default 500)")
    dp.add_argument("--delta-filter", metavar="OPTS", help="delta files: delta-filter with these options first, "
                                                        "e.g. \"-1 -l 1000\" (one-to-one, alignments >= 1 kb)")
    dp.add_argument("--title", help="title of the dot plot")
    dp.add_argument("--formats", default="svg,png,pdf", help="figure formats: svg, png, pdf (default svg,png,pdf)")
    dp.add_argument("--session", metavar="JSON", help="draw the view saved by a dot plot page (its alignment file: next "
                    "to the session or to the page, or given as the alignment file); -p: output prefix (default: the "
                    "session without .json)")
    add_dot_args(dp.add_argument_group("dot plot"))
    sq = dp.add_argument_group("sequences shown (run directory)")
    add_seq_args(sq)
    add_block_args(dp)
    im = sub.add_parser("import", help="synteny plots, dot plots and report from alignment files (delta, PAF, SAM, "
                                       "BAM, MAF, BLAST tabular), without aligning",
                        description="Synteny of genomes from alignment files made by other programs: delta (nucmer, "
                                    "promer), PAF (minimap2: -c for the base-level alignment), SAM / BAM (minimap2 -a "
                                    "...), MAF (LAST, lastz, multiz, Cactus: GENOME.SEQUENCE names), BLAST tabular "
                                    "(-outfmt 6 / 7). Each file holds the alignments of a reference (target) genome "
                                    "and a query genome. The result directory is the one of mumsyn run: karyotype, "
                                    "dot plots, coverage matrix, report; mumsyn plot / dotplot / unique / busco / "
                                    "tree work on it (the last three need the FASTA files: --genome).")
    im.add_argument("alignments", nargs="+", metavar="[REF:QRY=]FILE",
                    help="alignment files; REF:QRY: names of the reference (target) and query genomes (default: the "
                         "FASTA files of a delta header, GENOME.SEQ names of a MAF file with several genomes, or the "
                         "file name: A_vs_B.paf, A__B.sam, ...)")
    im.add_argument("-o", "--out", help="output directory")
    im.add_argument("--genome", action="append", metavar="NAME=FASTA",
                    help="FASTA (or .fai) file of a genome: all its sequences are shown, with their lengths, and the "
                         "sequences are available (local identity, unique, busco, tree). Repeatable")
    im.add_argument("--format", choices=("auto",) + ALN_FORMATS, default="auto", help="format of the files (default: "
                                                                                       "from their content)")
    im.add_argument("--filter", choices=["1", "m", "r", "q", "g", "none"], default="1",
                    help="delta-filter mode: 1 one-to-one (default), m many-to-many, r / q best per reference / query "
                         "position, g global, none")
    im.add_argument("--min-identity", type=float, default=0, help="delta-filter -i (default 0)")
    im.add_argument("--min-aln-len", type=int, default=0, help="delta-filter -l (default 0)")
    im.add_argument("--inspect", action="store_true", help="only describe the files (JSON): format, genomes, numbers")
    add_plot_args(im)
    ex = sub.add_parser("extract", help="regions of one genome (or a synteny block), their counterparts in the other "
                                        "genomes and their sequences; many regions at once (BED, GFF3, list)",
                        description="Counterparts of a region of one genome in the other genomes of a result "
                                    "directory (mumsyn run, nucmer --multi, mumsyn import), through the filtered "
                                    "alignments of the pairs (positions with the indels), and through a third genome "
                                    "when two genomes were not aligned together. Prints a table (genome, sequence, "
                                    "start, end, length, strand relative to the region, role: source / main / other "
                                    "counterpart, coverage %%, identity %%, via), or JSON; --fasta writes the "
                                    "sequences (needs the FASTA files of the genomes). Many regions (--regions FILE, "
                                    "several --region): a folder (--dest) with one FASTA file per region (the region, "
                                    "then its counterparts), regions.tsv, and with --aligned the counterparts aligned "
                                    "to each region (columns of the pairwise alignments of the result).")
    ex.add_argument("-o", "--out", required=True, help="result directory")
    ex.add_argument("--region", action="append",
                    help="GENOME:SEQ:START-END (1-based, inclusive; 2.5M, 300k accepted), or GENOME:SEQ; repeatable")
    ex.add_argument("--regions", metavar="FILE",
                    help="regions, one per line: GENOME:SEQ:START-END [NAME], SEQ:START-END [NAME] (genome: --source), "
                         "BED (SEQ START END [NAME [SCORE [STRAND]]], 0-based start) or GFF3 / GTF (--feature); "
                         "strand -: sequences in the orientation of the feature")
    ex.add_argument("--source", metavar="GENOME", help="genome of the regions written without genome (BED, GFF, "
                                                       "SEQ:START-END)")
    ex.add_argument("--feature", default="gene", help="GFF3 / GTF: feature types, comma separated, or all (default gene)")
    ex.add_argument("--dest", metavar="DIR", help="several regions: output folder (default RUN/extracted/NAME, NAME: "
                                                  "the name of the --regions file): fasta/NAME.fa per region, "
                                                  "regions.tsv")
    ex.add_argument("--aligned", action="store_true",
                    help="several regions: also aligned/NAME.fa, the counterparts aligned to the region (the columns "
                         "of the pairwise alignments; bases a genome has in more: inserted columns)")
    ex.add_argument("--by-genome", action="store_true",
                    help="several regions: also by_genome/GENOME.fa, the sequences of each genome in one file")
    ex.add_argument("--genome-ids", action="store_true",
                    help="several regions: FASTA names = genome names (B, then B_2 for its other counterparts), the "
                         "positions in the description (for MAFFT, IQ-TREE, concatenation)")
    ex.add_argument("--min-coverage", type=float, default=0.0,
                    help="several regions: counterparts covering less than this %% of the region are left out "
                         "(default 0)")
    ex.add_argument("--block", help="A:B:K: the K-th synteny block of the pair A B (pairs/A__B.blocks.tsv)")
    ex.add_argument("--method", help="result with several alignment methods: this method (default: the first)")
    ex.add_argument("--all-alignments", action="store_true",
                    help="use the alignments before delta-filter (all the copies of duplicated and repeated segments, "
                         "for copy-aware analyses) instead of the filtered ones")
    ex.add_argument("--min-frac", type=float, default=0.1,
                    help="other counterparts of a genome kept when they have this fraction of the aligned bases of "
                         "the main one (default 0.1)")
    ex.add_argument("--fasta", help="write the sequences of the region and of its main counterparts to this file")
    ex.add_argument("--all-hits", action="store_true", help="--fasta, several regions: also the other counterparts")
    ex.add_argument("--flank", type=int, default=0, help="--fasta, several regions: bases added on both sides "
                                                          "(default 0)")
    ex.add_argument("--no-orient", dest="orient", action="store_false",
                    help="--fasta, several regions: keep the counterparts on the other strand as they are (default: "
                         "reverse complemented, in the orientation of the region)")
    ex.add_argument("--genome", action="append", metavar="NAME=FASTA",
                    help="FASTA file of a genome (imported results without FASTA, or moved files); repeatable")
    ex.add_argument("--table", action="store_true", help="--fasta: also print the table")
    ex.add_argument("--json", action="store_true", help="JSON output (several regions: the summary)")
    bl = sub.add_parser("blast", help="DNA or RNA sequences against the genomes of a result with blastn (NCBI BLAST+)",
                        description="blastn (NCBI BLAST+) of DNA or RNA sequences against the genomes of a result "
                                    "directory (mumsyn run, nucmer --multi, mumsyn import). A BLAST database is made "
                                    "once per genome in RUN/blastdb. The HSPs of a query on one strand of a sequence, "
                                    "close to each other (the exons of a transcript), form a locus. Output (--dest, "
                                    "default RUN/blast/NAME): hits.tsv (HSPs), loci.tsv, hits.json (with the aligned "
                                    "sequences), query.fa, raw/ (blastn tables).")
    bl.add_argument("-o", "--out", required=True, help="result directory")
    bl.add_argument("--query", required=True, help="FASTA file of DNA or RNA sequences (U read as T; - : standard input)")
    bl.add_argument("--genomes", help="genomes to search, comma separated (default: all)")
    bl.add_argument("--task", choices=BLAST_TASKS, default="megablast",
                    help="megablast: very similar sequences (default); dc-megablast: other species; blastn: more "
                         "distant; blastn-short: shorter than 50 bases")
    bl.add_argument("--evalue", type=float, default=1e-5, help="E-value threshold (default 1e-5)")
    bl.add_argument("--min-identity", type=float, default=0, help="minimum identity %% (blastn -perc_identity)")
    bl.add_argument("--max-hits", type=int, default=50, help="loci kept per query and genome (default 50)")
    bl.add_argument("--max-hsps", type=int, default=200, help="HSPs per query and genome sequence (blastn -max_hsps, "
                                                              "default 200)")
    bl.add_argument("--word-size", type=int, help="blastn -word_size (default: that of the task)")
    bl.add_argument("--no-dust", dest="dust", action="store_false", help="do not mask low-complexity query regions")
    bl.add_argument("--locus-gap", type=int, default=50000,
                    help="HSPs at most this far apart on a sequence form one locus (default 50000: introns)")
    bl.add_argument("-t", "--threads", type=int, default=4, help="blastn threads (default 4)")
    bl.add_argument("--dest", metavar="DIR", help="output folder (default RUN/blast/NAME, NAME: the query file)")
    bl.add_argument("--genome", action="append", metavar="NAME=FASTA",
                    help="FASTA file of a genome (imported results without FASTA, or moved files); repeatable")
    bl.add_argument("--blast-dir", help="folder of blastn and makeblastdb (default: the PATH)")
    bl.add_argument("--json", action="store_true", help="JSON summary")
    gt = sub.add_parser("gpu-test", help="check the GPU: the alignment of two simulated genomes on the CPU and on the "
                                         "GPU, identical results, times",
                        description="GPU self-test: shows the GPUs nucmer sees (nucmer --gpu-info), aligns two "
                                    "simulated genomes (with an inversion and a translocation) on the CPU and with "
                                    "--gpu, compares the alignments, then runs --gpu-check (every GPU alignment "
                                    "recomputed on the CPU). Exit status 0: the GPU works, 1: it failed, 2: no GPU "
                                    "or nucmer without CUDA.")
    gt.add_argument("--size", type=lambda v: parse_pos(v), default=2000000,
                    help="size of the simulated genomes (default 2M)")
    gt.add_argument("--devices", help="GPU devices (nucmer --gpu-devices), e.g. 0")
    gt.add_argument("-t", "--threads", type=int, default=0, help="threads of the CPU alignment (default: up to 8)")
    gt.add_argument("--no-check", dest="check", action="store_false", help="skip the --gpu-check run")
    gt.add_argument("--keep", help="keep the files in this directory")
    gt.add_argument("--json", action="store_true", help="JSON output")
    gt.add_argument("--emulate", action="store_true", help=argparse.SUPPRESS)
    sm = sub.add_parser("simulate", help="a simulated pair of genomes and its truth (for benchmarks)",
                        description="A.fa, and B.fa derived from it: reciprocal translocations, inversions, long "
                                    "deletions and insertions, segmental duplications, N runs, IUPAC codes, then "
                                    "substitutions and small indels at the given divergence; shared repeat families. "
                                    "truth.tsv: where each piece of B comes from in A; truth_indels.tsv: the small "
                                    "indels of each piece (exact positions); events.tsv; sim.json.")
    sm.add_argument("-o", "--out", required=True, help="output directory")
    sm.add_argument("--size", type=parse_pos, help="size of A (default 5M)")
    sm.add_argument("--chroms", type=int, help="sequences of A (default 4)")
    sm.add_argument("--divergence", type=float, help="substitutions and small indels per base (default 0.01)")
    sm.add_argument("--indel-frac", type=float, help="fraction of them that are small indels (default 0.1)")
    for k in ("inversions", "translocations", "deletions", "insertions", "duplications"):
        sm.add_argument("--" + k, type=int, help="number of %s (default %d)" % (k, SIM_DEFAULTS[k]))
    sm.add_argument("--dup-divergence", type=float, help="extra divergence of the duplicated segments (default 0.01)")
    sm.add_argument("--repeats", type=float, help="fraction of A in repeat families (default 0.05)")
    sm.add_argument("--n-runs", type=int, help="runs of N in B (default 3)")
    sm.add_argument("--iupac", type=float, help="IUPAC codes per base of B (default 0.00002)")
    sm.add_argument("--seed", type=int, help="random seed (default 1)")
    be = sub.add_parser("bench", help="benchmark: datasets x configurations, repeated, with run records, "
                                      "comparisons of the outputs and accuracy on simulated pairs",
                        description="Each dataset (--pair REF.fa,QRY.fa, or --simulate) is aligned by each "
                                    "configuration (--engines x --threads x --gpu) --repeats times. OUT/manifest.tsv "
                                    "(one row per run: inputs and their SHA-256, command), OUT/raw/RUN/ (log, "
                                    "delta, run.json), OUT/metrics.tsv (wall time on a monotonic clock, CPU time, "
                                    "peak memory of the process and of its process tree, GPU memory, output, "
                                    "accuracy), OUT/consistency.tsv (outputs compared byte for byte, then record by "
                                    "record: CPU / GPU, GenoAstra / original nucmer, repeats), OUT/summary.tsv, "
                                    "OUT/run_manifest.json (machine, programs).")
    be.add_argument("-o", "--out", required=True, help="output directory")
    be.add_argument("--pair", action="append", metavar="[NAME=]REF.fa,QRY.fa", help="a dataset (repeatable)")
    be.add_argument("--simulate", action="append", metavar="SPEC",
                    help="simulated datasets, e.g. size=10M,divergence=0.02 (the parameters of mumsyn simulate; "
                         "repeatable)")
    be.add_argument("--seeds", type=int, help="with --simulate: seeds 1..N (default: the seed of the spec, or 1)")
    be.add_argument("--engines", default="mummer", help="comma separated: mummer, minimap2, winnowmap2, lastz, upstream "
                                                       "(the nucmer of the original MUMmer 4.0.1, --upstream) (default mummer)")
    be.add_argument("--preset", help="preset of minimap2 / winnowmap2 / lastz")
    be.add_argument("-t", "--threads", default="2", help="threads, comma separated, e.g. 1,8,32 (default 2)")
    be.add_argument("--gpu", default="off", help="off, on, or both: off,on (mummer engine; default off)")
    be.add_argument("--repeats", type=int, default=3, help="runs of each configuration (default 3)")
    be.add_argument("--drop-caches", action="store_true",
                    help="empty the page cache before the first run of each configuration (root): a cold start")
    be.add_argument("--nucmer-args", help="other nucmer options, e.g. \"--maxmatch\"")
    be.add_argument("--upstream", help="with --engines upstream: the nucmer of the original MUMmer 4.0.1")
    be.add_argument("--accuracy-samples", type=int, default=20000, help="positions sampled for precision and recall")
    be.add_argument("--no-accuracy", action="store_true", help="no accuracy on the simulated pairs")
    be.add_argument("--keep-all", action="store_true", help="keep the delta files of all the repeats (default: the first)")
    be.add_argument("--strict", action="store_true", help="exit status 1 if two outputs that should be identical differ")
    un = sub.add_parser("unique", help="genome-specific sequence, new genes and repeats of a previous run (then re-draw)")
    un.add_argument("-o", "--out", required=True, help="output directory of 'mumsyn run'")
    un.add_argument("-t", "--threads", type=int, default=4, help="threads (miniprot, nucmer)")
    add_plot_args(un)
    bu = sub.add_parser("busco", help="BUSCO genes in the synteny blocks of a previous run (then re-draw)")
    bu.add_argument("-o", "--out", required=True, help="output directory of 'mumsyn run'")
    bu.add_argument("-t", "--threads", type=int, default=4, help="threads of BUSCO (shared by the parallel runs)")
    add_busco_args(bu)
    add_plot_args(bu)
    ort = sub.add_parser("orthology", help="audit orthologous intervals without building a tree")
    ort.add_argument("-o", "--out", required=True, help="previous alignment run directory")
    ort.add_argument("-t", "--threads", type=int, default=4, help="BLAST threads")
    ort.add_argument("--candidates", help="reproject loci.tsv or candidates.tsv instead of sampling")
    ort.add_argument("--output-dir", help="fresh directory for the report (default: OUT/orthology)")
    add_tree_args(ort, audit=True)
    add_block_args(ort)
    tr = sub.add_parser("tree", help="species tree from the alignments of a previous run (then re-draw)")
    tr.add_argument("--candidates", help="recheck fixed candidate intervals with --orthology instead of sampling")
    tr.add_argument("-o", "--out", required=True, help="output directory of 'mumsyn run'")
    tr.add_argument("-t", "--threads", type=int, default=4, help="threads (MAFFT jobs, IQ-TREE)")
    add_tree_args(tr)
    add_plot_args(tr)
    p = sub.add_parser("plot", help="re-draw the figures from the results of a previous run")
    p.add_argument("-o", "--out", required=True, help="output directory of 'mumsyn run'")
    add_plot_args(p)
    args = ap.parse_args()
    if hasattr(args, "orthology"):
        _orthology_settings(args)
    if not args.cmd:
        ap.print_help()
        return 1

    if args.cmd == "plot":
        for_each_method(args, do_plot)
        return 0
    if args.cmd == "diff":
        out = os.path.abspath(args.out)
        top = load_state(out)
        if "methods" not in top:
            die("%s has the results of a single alignment method: run mumsyn run with several --aligner / --chain" % out)
        ms = [m.strip() for m in args.methods.split(",")] if args.methods else None
        for m in ms or []:
            if m not in top["methods"]:
                die("--methods: unknown method '%s' (%s)" % (m, ", ".join(top["methods"])))
        if not diff_methods(out, args, ms):
            return 1
        return 0
    if args.cmd == "dotplot":
        do_dotplot(args)
        return 0
    if args.cmd == "import":
        return do_import(args)
    if args.cmd == "extract":
        return do_extract(args)
    if args.cmd == "gpu-test":
        return do_gpu_test(args)
    if args.cmd == "simulate":
        return do_simulate(args)
    if args.cmd == "bench":
        return do_bench(args)
    if args.cmd == "blast":
        return do_blast(args)
    if args.cmd == "unique":
        args.unique = True
        for_each_method(args, do_plot)
        return 0
    if args.cmd == "busco":
        if not args.busco_lineage and not args.busco_results:
            die("--busco-lineage or --busco-results is required")
        out = os.path.abspath(args.out)
        top = load_state(out)
        genomes = top["genomes"]
        if not args.busco_results:
            need_fasta(genomes, "BUSCO")
        run_busco(args, genomes, out, args.threads)
        if "methods" in top:
            share_busco(out, [os.path.join(out, m) for m in top["methods"]
                              if os.path.isfile(os.path.join(out, m, "mumsyn.json"))])
        for_each_method(args, do_plot)
        return 0
    if args.cmd == "orthology":
        if (args.candidates and args.loci != 0) or (not args.candidates and args.loci <= 0):
            die("choose either --candidates FILE or --loci N")
        do_orthology(args)
        return 0
    if args.cmd == "tree":
        if args.candidates:
            if args.loci != 0 or args.orthology == "off":
                die("tree --candidates requires an active --orthology mode and replaces --loci")
        elif args.loci <= 0:
            die("--loci N is required")

        def tree_and_plot(a, st):
            do_tree(a, st)
            do_plot(a, st)
        for_each_method(args, tree_and_plot)
        return 0

    return run(args)


ENGINES = ["mummer", "minimap2", "winnowmap2", "lastz"]
CHAINS = ["mgaps", "minimap2", "minimap2-rmq", "winnowmap2"]
PRESETS = {"minimap2": ["asm5", "asm10", "asm20"], "winnowmap2": ["asm5", "asm10", "asm20"],
           "lastz": ["default", "fast"]}


def expand_list(value, allowed, what):
    res = []
    for v in (value or "").split(","):
        v = v.strip()
        if not v:
            continue
        if v == "all":
            res += [x for x in allowed if x not in res]
            continue
        v = {"nucmer": "mummer", "mm2": "minimap2", "wm2": "winnowmap2", "winnowmap": "winnowmap2",
             "mm2-rmq": "minimap2-rmq"}.get(v, v)
        if v not in allowed:
            die("%s: unknown '%s' (%s or all)" % (what, v, ", ".join(allowed)))
        if v not in res:
            res.append(v)
    return res


def resolve_methods(args):
    """Alignment methods: engine (+ collinearity module for the mummer
    engine), with the preset and the options of each engine"""
    engines = expand_list(args.aligner, ENGINES, "--aligner")
    chains = expand_list(args.chain or "mgaps", CHAINS, "--chain")
    if not engines:
        die("--aligner: no engine")
    if args.chain and "mummer" not in engines:
        log("warning: --chain applies to the mummer engine only")
    if args.lastz_repeat is not None:
        if "lastz" not in engines:
            die("--lastz-repeat requires the lastz engine")
        if args.lastz_repeat not in ("off", "auto"):
            try:
                valid = (re.fullmatch(r"[0-9.eE+\-]+", args.lastz_repeat)
                         and 0 < float(args.lastz_repeat) < 1)
            except ValueError:
                valid = False
            if not valid:
                die("--lastz-repeat expects off, auto or a quantile strictly between 0 and 1")
    alts = [e for e in engines if e != "mummer"]
    if args.engine_opts and len(alts) > 1:
        die("--engine-opts with several engines: use --minimap2-opts, --winnowmap2-opts, --lastz-opts")
    if args.preset and alts and not any(args.preset in PRESETS[e] for e in alts):
        die("--preset %s fits none of %s (minimap2/winnowmap2: asm5, asm10, asm20; lastz: default, fast)"
            % (args.preset, ", ".join(alts)))
    methods = []
    for e in engines:
        if e == "mummer":
            for c in chains:
                methods.append({"name": "mummer" if c == "mgaps" else "mummer+" + c, "aligner": "mummer", "chain": c})
            continue
        preset = getattr(args, e + "_preset") or (args.preset if args.preset in PRESETS[e] else None)
        if preset and preset not in PRESETS[e]:
            die("--%s-preset: '%s' is not a preset of %s (%s)" % (e, preset, e, ", ".join(PRESETS[e])))
        opts = getattr(args, e + "_opts") or args.engine_opts
        methods.append({"name": e, "aligner": e, "chain": None, "preset": preset, "engine_opts": opts})
    return methods


INDEX_FORMAT = "mumsyn-index 1"


def index_key(cfg, g):
    """what the suffix array of a reference depends on: its checksum, the version, the options of nucmer"""
    return "%s %s sha256:%s opts:%s" % (INDEX_FORMAT, VERSION, (g.get("file") or {}).get("sha256"),
                                        " ".join(cfg.get("nucmer_args", [])))


def build_indexes(args, genomes, pairs, cfg, man=None):
    """--index-cache: the suffix array of each genome that is the reference of several pairs (mummer engine), built
    once (nucmer --save) and loaded by each pair (nucmer --load, identical alignments); kept in the cache directory
    under its checksum, reused by later runs while the genome and the options do not change -> {genome: prefix}"""
    if not getattr(args, "index_cache", None) or cfg["aligner"] != "mummer":
        return {}
    d = os.path.abspath(os.path.join(args.out, "index_cache") if args.index_cache == "auto" else args.index_cache)
    uses = Counter(i for i, _ in pairs)
    res = {}
    for i, n in uses.items():
        g = genomes[i]
        if n < 2 or not (g.get("file") or {}).get("sha256"):
            continue
        os.makedirs(d, exist_ok=True)
        pre = os.path.join(d, "%s_%s" % (g["name"], g["file"]["sha256"][:16]))
        key = index_key(cfg, g)
        parts = [pre + x for x in (".aux", ".sa", ".lcp", ".isa")]
        if os.path.isfile(pre + ".key") and open(pre + ".key").read().strip() == key and all(map(os.path.isfile, parts)):
            log("index of %s: reused (%s)" % (g["name"], pre))
            res[g["name"]] = pre
            continue
        tiny = pre + ".tiny.fa"
        with open(tiny, "w") as f:
            f.write(">mumsyn_index\nACGTACGTACGT\n")
        cmd = [cfg["nucmer"], "--save", pre, "-p", pre + ".tiny"] + cfg.get("nucmer_args", []) + \
            [g.get("aln_path", g["path"]), tiny]
        log("index of %s (%d pairs): %s" % (g["name"], n, pre))
        with open(pre + ".log", "w") as lf:
            rc, rec = run_tracked(cmd, "nucmer --save", stdout=lf, stderr=lf)
        for x in (tiny, pre + ".tiny.delta"):
            if os.path.isfile(x):
                os.remove(x)
        if man is not None:
            rec["genome"] = g["name"]
            man.step(rec)
        if rc != 0:
            log("warning: index of %s failed (see %s.log): its pairs build their own" % (g["name"], pre))
            continue
        with open(pre + ".key", "w") as f:
            f.write(key + "\n")
        res[g["name"]] = pre
    return res


def align_pairs(args, genomes, pairs, cfg, out):
    """Align the pairs of one method; returns the failed pairs"""
    names = [g["name"] for g in genomes]
    devices = None
    jobs = max(1, args.jobs)
    if args.gpu and cfg["aligner"] == "mummer":
        # Pairs aligned in parallel take one GPU each (several nucmer processes on the same GPU would share its
        # memory blindly); a single pair at a time uses all of them
        ids = args.gpu_devices.split(",") if args.gpu_devices else \
            ([str(i) for i in gpu_device_ids()] if jobs > 1 else [])
        ids = [d.strip() for d in ids if d.strip()]
        if ids:
            # Parallel jobs on several GPUs: each nucmer is pinned to the CPUs next to its GPU (--pin-cpus auto,
            # needs taskset), or to the lists of --cpu-sets
            pins = {}
            if jobs > 1 or getattr(args, "cpu_sets", None):
                try:
                    pins = plan_cpu_pinning(ids, getattr(args, "pin_cpus", "none"), getattr(args, "cpu_sets", None))
                except ValueError as e:
                    die(str(e))
                if pins and not shutil.which("taskset"):
                    log("note: taskset not found, the GPU jobs are not pinned to CPUs")
                    pins = {}
                for d in ids:
                    if pins.get(d):
                        log("GPU %s: nucmer pinned to CPUs %s" % (d, pins[d]))
            devices = queue.Queue()
            for d in ids:
                devices.put((d, pins.get(d)))
    t0 = time.time()
    failed = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as ex:
        futs = {}
        for i, j in pairs:
            futs[ex.submit(run_pair, cfg, genomes[i], genomes[j], devices)] = (i, j)
        done = 0
        for fu in concurrent.futures.as_completed(futs):
            i, j = futs[fu]
            done += 1
            try:
                res = fu.result()
            except Exception as e:
                res = {"status": "failed", "error": str(e)}
            if res["status"] == "failed":
                failed.append((names[i], names[j], res.get("error")))
                log("[%s %d/%d] %s vs %s: FAILED: %s" % (cfg["method"], done, len(pairs), names[i], names[j],
                                                          res.get("error")))
            else:
                log("[%s %d/%d] %s vs %s: %s%s" % (cfg["method"], done, len(pairs), names[i], names[j], res["status"],
                                                    (" in %.0f s" % res["seconds"]) if res.get("seconds") else ""))
    log("%s: alignments done in %.0f s" % (cfg["method"], time.time() - t0))
    return failed


def run(args):
    genomes = parse_genome_args(args.genomes, args.genome_list, args.genome_dir)
    if len(genomes) < 2:
        die("at least 2 genomes are required")
    out = os.path.abspath(args.out)
    os.makedirs(out, exist_ok=True)
    methods = resolve_methods(args)
    multi = len(methods) > 1
    known = known_files(out)
    for g in genomes:
        log("indexing %s (%s)" % (g["name"], g["path"]))
        g["seqs"] = index_fasta(g["path"])
        g["lens"] = dict((n, l) for n, l in g["seqs"])
        g["file"] = file_record(g["path"], known.get(os.path.abspath(g["path"])))
    man = RunManifest(out, "run", [dict(g["file"], genome=g["name"]) for g in genomes], run_options(args))
    dirs = []

    def body():
        # The mummer engine reads plain FASTA only: gzipped genomes are
        # decompressed once in OUT/genomes
        if any(m["aligner"] == "mummer" for m in methods):
            for g in genomes:
                with open(g["path"], "rb") as f:
                    gz = f.read(2) == b"\x1f\x8b"
                if not gz:
                    continue
                os.makedirs(os.path.join(out, "genomes"), exist_ok=True)
                dst = os.path.join(out, "genomes", g["name"] + ".fa")
                if not (os.path.isfile(dst) and os.path.getmtime(dst) >= os.path.getmtime(g["path"])):
                    log("decompressing %s to %s (the mummer engine reads plain FASTA)" % (g["path"], dst))
                    with gzip.open(g["path"], "rb") as fi, open(dst + ".tmp", "wb") as fo:
                        shutil.copyfileobj(fi, fo, 1 << 22)
                    os.replace(dst + ".tmp", dst)
                g["aln_path"] = dst
        names = [g["name"] for g in genomes]
        if args.loci > 0:
            # fail before the alignments rather than after
            if len(genomes) < 3:
                die("the species tree (--loci) needs at least 3 genomes")
            tref = args.tree_ref or names[0]
            if tref not in names:
                die("--tree-ref: unknown genome '%s' (%s)" % (tref, ", ".join(names)))
            if args.pairs == "adjacent" or (args.pairs == "ref" and tref != names[0]):
                die("the species tree needs the alignments of %s with all the other genomes: use --pairs all "
                    "(or --pairs ref with --tree-ref the first genome)" % tref)
            tm = resolve_tree_methods(args)
            tree_tools(args, names, tm)
            if len(genomes) < 4 and any(m in tm for m in ("astral", "cf")):
                log("warning: ASTRAL and the concordance factors need at least 4 genomes: they will be skipped")
        if args.busco_lineage or args.busco_results:
            busco_plan(args, genomes)  # fail before the alignments rather than after
        if args.pairs == "all":
            pairs = [(i, j) for i in range(len(genomes)) for j in range(i + 1, len(genomes))]
        elif args.pairs == "adjacent":
            pairs = [(i, i + 1) for i in range(len(genomes) - 1)]
        else:
            pairs = [(0, j) for j in range(1, len(genomes))]
        log("%d genomes, %d pairs, %d alignment method%s (%s), %d thread(s) per pair, %d pair(s) in parallel"
            % (len(genomes), len(pairs), len(methods), "s" if multi else "", ", ".join(m["name"] for m in methods),
               args.threads, max(1, args.jobs)))
        if multi:
            with open(os.path.join(out, "mumsyn.json"), "w") as f:
                json.dump({"version": VERSION, "methods": [m["name"] for m in methods], "genomes": genomes,
                           "pairs": [[names[i], names[j]] for i, j in pairs]}, f, indent=1)
        status = 0
        nucmer, dfilter = find_tool("nucmer"), find_tool("delta-filter")
        done = []
        for m in methods:
            mout = os.path.join(out, m["name"]) if multi else out
            os.makedirs(os.path.join(mout, "pairs"), exist_ok=True)
            cfg = {"out": mout, "method": m["name"], "aligner": m["aligner"], "chain": m.get("chain"),
                   "preset": m.get("preset"), "engine_opts": m.get("engine_opts"), "threads": args.threads,
                   "gpu": args.gpu and m["aligner"] == "mummer", "filter": args.filter, "min_identity": args.min_identity,
                   "min_aln_len": args.min_aln_len, "force": args.force, "tmpdir": args.tmpdir,
                   "nucmer_args": shlex.split(args.nucmer_args), "alt_args": shlex.split(args.alt_args),
                   "nucmer": nucmer, "delta_filter": dfilter}
            if m["aligner"] == "lastz" and args.lastz_repeat not in (None, "off"):
                cfg["lastz_repeat"] = args.lastz_repeat
            state = {"version": VERSION, "method": m["name"], "genomes": genomes,
                     "pairs": [[names[i], names[j]] for i, j in pairs],
                     "run": dict((k, v) for k, v in cfg.items() if k not in ("out", "nucmer", "delta_filter"))}
            state["alignment_pending"] = True
            write_json(os.path.join(mout, "mumsyn.json"), state)
            dirs.append((m["name"] if multi else "", mout))
            with man.stage("align " + m["name"]):
                cfg["index"] = build_indexes(args, genomes, pairs, cfg, man)
                failed = align_pairs(args, genomes, pairs, cfg, mout)
            del state["alignment_pending"]
            if failed:
                state["failed_pairs"] = [[a, b] for a, b, _ in failed]
            with open(os.path.join(mout, "mumsyn.json"), "w") as f:
                json.dump(state, f, indent=1)
            if failed:
                status = 1
            if failed and len(failed) == len(pairs):
                log("%s: all the alignments failed" % m["name"])
                continue
            done.append((m, mout, state, failed))
        # BUSCO after the alignments: once per genome, shared by the methods
        if (args.busco_lineage or args.busco_results) and done:
            with man.stage("busco"):
                run_busco(args, genomes, out, args.threads * max(1, args.jobs))
                if multi:
                    share_busco(out, [mout for _, mout, _, _ in done])
        for m, mout, state, failed in done:
            margs = argparse.Namespace(**vars(args))
            margs.out = mout
            if args.loci > 0:
                if failed:
                    log("warning: %s: species tree skipped (failed alignments)" % m["name"])
                else:
                    with man.stage("tree " + m["name"]):
                        do_tree(margs, state)
            with man.stage("plots " + m["name"]):
                do_plot(margs, state)
        if multi:
            with man.stage("compare"):
                compare_methods(out, args)
        return status
    try:
        status = body()
    except BaseException as e:
        man.finish("interrupted" if isinstance(e, KeyboardInterrupt) else "failed", dirs)
        raise
    man.finish("done" if status == 0 else "partly failed", dirs)
    return status


def for_each_method(args, fn):
    """Apply fn(args, state) to the result directory of each method"""
    out = os.path.abspath(args.out)
    top = load_state(out)
    if "methods" not in top:
        args.out = out
        fn(args, top)
        return
    for name in top["methods"]:
        mout = os.path.join(out, name)
        if not os.path.isfile(os.path.join(mout, "mumsyn.json")):
            log("warning: no result for %s" % name)
            continue
        margs = argparse.Namespace(**vars(args))
        margs.out = mout
        fn(margs, load_state(mout))
    compare_methods(out, args)


def tree_splits(newick):
    """Non trivial splits of an unrooted tree, as sets of leaf names"""
    root = parse_newick(newick)
    leaves = []

    def walk(n):
        if not n.children:
            leaves.append(n.name)
            return frozenset([n.name])
        s = frozenset()
        for c in n.children:
            cs = walk(c)
            s = s | cs
            sub.append(cs)
        return s
    sub = []
    allset = walk(root)
    first = min(allset)
    res = set()
    for c in sub:
        side = c if first not in c else allset - c
        if 1 < len(side) < len(allset) - 1:
            res.add(side)
    return res, allset


def compare_methods(out, args):
    """Comparison of the alignment methods: table, karyotype plots, trees"""
    top = load_state(out)
    methods = top["methods"]
    rows, trees, figs = [], {}, []
    for m in methods:
        mout = os.path.join(out, m)
        st = os.path.join(mout, "summary.tsv")
        if not os.path.isfile(st):
            continue
        with open(st) as f:
            hdr = f.readline().rstrip("\n").split("\t")
            for line in f:
                r = dict(zip(hdr, line.rstrip("\n").split("\t")))
                tf = os.path.join(mout, "pairs", "%s__%s.time" % (r["genome_a"], r["genome_b"]))
                r["seconds"] = open(tf).read().strip() if os.path.isfile(tf) else ""
                r["method"] = m
                rows.append(r)
        st = read_json(os.path.join(mout, "mumsyn.json"))
        tjs = _current_tree(mout, st) if st and st.get("genomes") == top["genomes"] else None
        if tjs:
            for tmn, r in (tjs.get("methods") or {"concat": {"newick": tjs["newick"]}}).items():
                if tmn != "cf" and r.get("newick"):
                    trees.setdefault(tmn, {})[m] = r["newick"]
        kp = os.path.join(mout, "plots", "karyotype.svg")
        if os.path.isfile(kp):
            figs.append((m, kp))
        sj = os.path.join(mout, "busco", "synteny.json")
        if os.path.isfile(sj):
            with open(sj) as f:
                bsj = json.load(f)
            bp = dict((tuple(p["pair"]), p) for p in bsj["pairs"])
            for r in rows:
                p = bp.get((r["genome_a"], r["genome_b"])) if r["method"] == m else None
                if p:
                    r["busco_shared"] = p["shared_single"]
                    r["busco_collinear"] = p["cats"]["C"]
                    r["busco_collinear_pct"] = "%.2f" % p["collinear_pct"]
    cols = ["method", "genome_a", "genome_b", "n_alns", "aligned_a", "aligned_b", "identity", "n_blocks",
            "block_cov_a_pct", "block_cov_b_pct", "inverted_blocks", "inverted_bp", "seconds"]
    if any("busco_shared" in r for r in rows):
        cols += ["busco_shared", "busco_collinear", "busco_collinear_pct"]
    with open(os.path.join(out, "methods.tsv"), "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in sorted(rows, key=lambda r: (r["genome_a"], r["genome_b"], methods.index(r["method"]))):
            f.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    # Robinson-Foulds distances between the species trees of the alignment
    # methods, for each phylogenetic method (trees_rf.tsv: concatenation)
    rfs = {}
    for f in os.listdir(out):
        if re.match(r"trees_rf(_[a-z0-9]+)?\.tsv$", f):
            os.remove(os.path.join(out, f))
    for tmn in [x for x in TREE_METHODS if x in trees]:
        tr = trees[tmn]
        tm = [m for m in methods if m in tr]
        splits = dict((m, tree_splits(tr[m])) for m in tm)
        rf = {}
        for a in tm:
            for b in tm:
                sa, la = splits[a]
                sb, lb = splits[b]
                rf[(a, b)] = len(sa ^ sb) if la == lb else None
        rfs[tmn] = (tm, tr, rf)
        fn = "trees_rf.tsv" if tmn == "concat" else "trees_rf_%s.tsv" % tmn
        with open(os.path.join(out, fn), "w") as f:
            f.write("method\t" + "\t".join(tm) + "\n")
            for a in tm:
                f.write(a + "\t" + "\t".join("" if rf[(a, b)] is None else str(rf[(a, b)]) for b in tm) + "\n")
    dres = None
    if not getattr(args, "no_diff", True):
        dres = diff_methods(out, args, methods)
    write_methods_report(out, methods, rows, rfs, figs, dres, unique_methods(out, methods))
    log("comparison of %d methods in %s (report.html, methods.tsv%s)" % (len(methods), out,
                                                                         ", trees_rf*.tsv" if rfs else ""))


def unique_methods(out, methods):
    """Genome-specific sequence and genes found with each alignment method:
    unique_methods.tsv and a section of the comparison report"""
    res, cls = {}, {}
    for m in methods:
        u = read_json(os.path.join(out, m, "unique", "unique.json"))
        if not u:
            continue
        res[m] = u
        gt = os.path.join(out, m, "unique", "genes.tsv")
        if os.path.isfile(gt):
            with open(gt) as f:
                hdr = f.readline().rstrip("\n").split("\t")
                for line in f:
                    r = dict(zip(hdr, line.rstrip("\n").split("\t")))
                    cls.setdefault(m, {})[(r["genome"], r["gene"])] = r["class"]
    tsv = os.path.join(out, "unique_methods.tsv")
    if not res:
        if os.path.isfile(tsv):
            os.remove(tsv)
        return ""
    ms = [m for m in methods if m in res]
    genomes = []
    for m in ms:
        genomes += [g for g in res[m]["genomes"] if g not in genomes]
    gk = [k for k, _, _ in GENE_CLASSES]
    rows = []
    for g in genomes:
        for m in ms:
            c = dict((x["genome"], x) for x in res[m]["composition"]).get(g)
            if not c:
                continue
            gn = ((res[m].get("genes") or {}).get("by_genome") or {}).get(g, {})
            rp = res[m].get("repeats") or {}
            rows.append([m, g, c["novel"], c["private_homolog"], c["private_regions"]] +
                        [gn.get(k, 0) if gn else "" for k in gk] +
                        [sum(1 for f in rp.get("families", []) if f["genome"] == g),
                         (rp.get("denovo") or {}).get(g, {}).get("n_specific", "")])
    with open(tsv, "w") as f:
        f.write("method\tgenome\tnovel_bp\tprivate_homolog_bp\tprivate_regions\t%s\trepeat_families_flagged\t"
                "denovo_specific_families\n" % "\t".join("genes_" + k for k in gk))
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    # agreement of the methods on the genome-specific genes
    agree = []
    if len(cls) >= 2:
        for g in genomes:
            sets = [set(k for k, c in cls[m].items() if k[0] == g and c == "specific") for m in ms if m in cls]
            if len(sets) >= 2:
                agree.append((g, len(set.intersection(*sets)), len(set.union(*sets))))
    h = ["<h2>独有序列（各方法）</h2><p class=sub>每种比对方法得到的独有序列、各类基因数和独有/扩张的重复家族（详见各方法报告的"
         "“独有序列”一节；<code>unique_methods.tsv</code>：同一表格）。</p><table><tr><th>基因组</th><th>方法</th>"
         "<th class=num>novel</th><th class=num>private（有相似序列）</th><th class=num>独有区段</th>%s"
         "<th class=num>独有/扩张重复家族</th><th class=num>从头独有重复家族</th></tr>"
         % "".join("<th class=num>%s</th>" % esc(nm) for _, nm, _ in GENE_CLASSES)]
    for r in rows:
        h.append("<tr><td>%s</td><td>%s</td><td class=num>%s</td><td class=num>%s</td><td class=num>%s</td>%s"
                 "<td class=num>%s</td><td class=num>%s</td></tr>"
                 % (esc(r[1]), esc(r[0]), fmt_bp(r[2]), fmt_bp(r[3]), r[4],
                    "".join("<td class=num>%s</td>" % (x if x != "" else "-") for x in r[5:5 + len(gk)]),
                    r[-2], r[-1] if r[-1] != "" else "-"))
    h.append("</table>")
    if agree:
        h.append("<p class=sub>genome-specific 基因的方法间一致性：%s。</p>" % "；".join(
            "%s：%d 个被所有方法判为独有（共 %d 个被至少一种方法判为独有）" % (esc(g), a, b) for g, a, b in agree))
    return "".join(h)


def diff_summary_html(out, dres):
    """Section of the comparison report: agreement matrix, link to diff/report.html"""
    if not dres:
        return ""
    p = dres["figures"].get("diff_matrix")
    svg = ""
    if p and os.path.isfile(p):
        with open(p) as f:
            s = f.read()
        svg = '<div class="fig">%s</div>' % s[s.index("<svg"):]
    sig = sum(1 for r in dres["pairs"] if (r.get("q_cov") or 1) < 0.05)
    return ("<h2>方法间差异</h2><p class=sub>抽样位置上各方法是否比上、映射是否一致的统计（块自助法置信区间与检验）、"
            "共线性块与断点、BUSCO 判定的配对检验，见 <a href='diff/report.html'>diff/report.html</a>；"
            "%d 项覆盖差异中 %d 项显著（BH q &lt; 0.05）。</p>%s" % (len(dres["pairs"]), sig, svg))


def write_methods_report(out, methods, rows, rfs, figs, dres=None, uniq_html=""):
    def inline(svgp):
        with open(svgp, encoding="utf-8") as f:
            s = f.read()
        return s[s.index("<svg"):]
    tr = []
    for r in sorted(rows, key=lambda r: (r["genome_a"], r["genome_b"], methods.index(r["method"]))):
        tr.append("<tr><td>%s</td><td>%s</td><td><a href='%s/report.html'>%s</a></td><td class=num>%s</td>"
                  "<td class=num>%s / %s</td><td class=num>%s</td><td class=num>%s</td><td class=num>%s / %s</td>"
                  "<td class=num>%s</td><td class=num>%s</td>%s</tr>"
                  % (esc(r["genome_a"]), esc(r["genome_b"]), esc(r["method"]), esc(r["method"]), esc(r["n_alns"]),
                     fmt_bp(r["aligned_a"]), fmt_bp(r["aligned_b"]), esc(r["identity"]), esc(r["n_blocks"]),
                     esc(r["block_cov_a_pct"]), esc(r["block_cov_b_pct"]), esc(r["inverted_blocks"]),
                     esc(r["seconds"] or "-"),
                     ("<td class=num>%s / %s（%s%%）</td>" % (r["busco_collinear"], r["busco_shared"],
                                                            r["busco_collinear_pct"]) if "busco_shared" in r else
                      ("<td class=num>-</td>" if any("busco_shared" in x for x in rows) else ""))))
    rf_html = ""
    if rfs:
        rf_html = "<h2>物种树比较</h2><p class=sub>各比对方法所建物种树之间的 Robinson–Foulds 距离（0 = 拓扑相同），按建树方法分别列出。</p>"
    for tmn, (tm, trees, rf) in rfs.items():
        rf_html += ("<h3>%s</h3><table><tr><th></th>%s</tr>%s</table><table><tr><th>比对方法</th><th>物种树（Newick）</th></tr>%s</table>"
                    % (esc(TREE_METHOD_ZH[tmn]), "".join("<th class=num>%s</th>" % esc(b) for b in tm),
                       "".join("<tr><td>%s</td>%s</tr>" % (esc(a), "".join(
                           "<td class=num>%s</td>" % ("-" if rf[(a, b)] is None else rf[(a, b)]) for b in tm)) for a in tm),
                       "".join("<tr><td>%s</td><td class=path>%s</td></tr>" % (esc(m), esc(trees[m])) for m in tm)))
    kfig = "".join("<details %s><summary>%s</summary><div class=fig>%s</div></details>"
                   % ("open" if k == 0 else "", esc(m), inline(p)) for k, (m, p) in enumerate(figs))
    page = """<!DOCTYPE html>
<html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>mumsyn 比对方法比较</title>
<style>
:root { color-scheme: light; --page:#f9f9f7; --card:#fcfcfb; --ink:#0b0b0b; --ink2:#52514e; --muted:#898781;
        --line:#e1e0d9; --accent:#2a78d6; }
@media (prefers-color-scheme: dark) {
  :root { color-scheme: dark; --page:#0d0d0d; --card:#1a1a19; --ink:#f0efec; --ink2:#c3c2b7; --muted:#898781;
          --line:#2c2c2a; --accent:#3987e5; } }
body { margin:0; background:var(--page); color:var(--ink); font-family:system-ui,-apple-system,"Segoe UI",sans-serif; line-height:1.5; }
main { max-width:1280px; margin:0 auto; padding:24px; }
h1 { font-size:22px; margin:0 0 4px; } h2 { font-size:17px; margin:28px 0 10px; } h3 { font-size:15px; margin:20px 0 8px; }
.sub { color:var(--ink2); font-size:14px; }
table { border-collapse:collapse; width:100%%; background:var(--card); font-size:13px; margin-bottom:12px; }
th, td { padding:6px 10px; border-bottom:1px solid var(--line); text-align:left; }
th { color:var(--ink2); font-weight:600; } th.num, td.num { text-align:right; font-variant-numeric:tabular-nums; white-space:nowrap; }
td.path { color:var(--ink2); font-size:12px; word-break:break-all; }
a { color:var(--accent); }
details { background:var(--card); border:1px solid var(--line); border-radius:8px; padding:10px 12px; margin:10px 0; }
details > summary { cursor:pointer; color:var(--ink2); font-size:15px; }
.fig { overflow-x:auto; background:#fcfcfb; border-radius:4px; margin-top:8px; }
.fig svg { max-width:100%%; height:auto; display:block; }
</style></head><body><main>
<h1>mumsyn 比对方法比较</h1>
<div class="sub">%d 种比对方法：%s · GenoAstra %s · 每种方法的完整结果见各自的报告</div>
<h2>方法 × 基因组对</h2>
<table><tr><th>A</th><th>B</th><th>方法</th><th class=num>比对数</th><th class=num>比对覆盖 A / B</th>
<th class=num>平均 identity (%%)</th><th class=num>共线性块</th><th class=num>块覆盖 A / B (%%)</th><th class=num>倒位块</th>
<th class=num>比对时间 (s)</th>%s</tr>%s</table>
<p class=sub><code>methods.tsv</code>：同一表格；比对时间为本次运行中每对的 nucmer + delta-filter 时间（复用的结果显示上次的时间）。</p>
%s
%s
%s
<h2>共线性图</h2>
%s
</main></body></html>
""" % (len(methods), " / ".join("<a href='%s/report.html'>%s</a>" % (esc(m), esc(m)) for m in methods), esc(VERSION),
       "<th class=num>BUSCO 共线 / 共有单拷贝</th>" if any("busco_shared" in r for r in rows) else "",
       "".join(tr), diff_summary_html(out, dres), uniq_html, rf_html, kfig)
    with open(os.path.join(out, "report.html"), "w", encoding="utf-8", newline="\n") as f:
        f.write(page)


if __name__ == "__main__":
    sys.exit(main())
