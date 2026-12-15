#!/usr/bin/env python3
"""Tests of the server of the graphical interface (mumsyn-gui): paths (WSL / Windows), FASTA inspection, the
commands built for the two kinds of jobs, the job queue (steps, failure, cancel, re-run, state kept between
starts), the result lists, the sequences read for the dot plot pages (index of plain, gzip, irregular and CRLF
FASTA files, ranges across the checkpoints, cache), and the web server itself (access token, host check, file
browser, upload of a dropped file, results served by job key in a sandbox, sequences for the job's files only,
settings).

usage: gui_server_test.py PATH/mumsyn-gui      (the generated script of the build directory, next to nucmer)
"""
import argparse
import gzip
import http.client
import importlib.machinery
import importlib.util
import json
import os
import shutil
import sys
import tempfile
import threading
import time

path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), "..", "scripts", "mumsyn-gui.py")
loader = importlib.machinery.SourceFileLoader("mumsyn_gui", path)
spec = importlib.util.spec_from_loader("mumsyn_gui", loader)
G = importlib.util.module_from_spec(spec)
loader.exec_module(G)

fails = 0


def check(cond, what):
    global fails
    print(("ok   " if cond else "FAIL ") + what)
    if not cond:
        fails += 1


def raises(fn, text, what):
    try:
        fn()
    except ValueError as e:
        check(text in str(e), "%s (%s)" % (what, e))
        return
    check(False, what + ": no error")


tmp = tempfile.mkdtemp(prefix="mxg-test-")


def write(name, text, gz=False):
    p = os.path.normpath(os.path.join(tmp, name))
    os.makedirs(os.path.dirname(p), exist_ok=True)
    if gz:
        with gzip.open(p, "wb") as f:
            f.write(text.encode())
    else:
        with open(p, "wb") as f:
            f.write(text.encode())
    return p


# ---------------------------------------------------------------- paths
check(G.win_to_posix(r"C:\Users\li\genomes\A.fa") == "/mnt/c/Users/li/genomes/A.fa", "Windows path -> WSL path")
check(G.win_to_posix("D:/data/x.fa") == "/mnt/d/data/x.fa", "Windows path with / -> WSL path")
check(G.posix_to_win("/mnt/c/Users/li/A.fa") == r"C:\Users\li\A.fa", "WSL path -> Windows path")
check(G.posix_to_win("/home/li/A.fa") is None, "Linux path: no Windows path")
old = G.PLATFORM
G.PLATFORM = "wsl"
check(G.norm_path(r'"C:\Users\li\A.fa"') == "/mnt/c/Users/li/A.fa", "WSL: pasted Windows path (quoted) accepted")
check(G.display_path("/mnt/c/Users/li") == r"C:\Users\li", "WSL: Windows folders shown as C:\\")
G.PLATFORM = "linux"
check(G.norm_path(r"C:\x.fa") != "/mnt/c/x.fa", "Linux: no Windows path conversion")
G.PLATFORM = old
check(G.safe_name("A vs C (1)") == "A_vs_C_1", "safe names")
check(G.upload_name("..\\..\\水稻 genome.fa") == "水稻_genome.fa", "upload names: no folders, no leading dots")
check(G.split_ext("a.b.fasta.gz") == ("a.b", ".fasta.gz") and G.split_ext("x") == ("x", ""), "file extensions")
check(G.base_name("/d/Ath.chr.fasta.gz") == "Ath.chr", "genome names from file names")
check(sorted(["chr10", "chr2", "chr1"], key=G.natural_key) == ["chr1", "chr2", "chr10"], "natural order of names")
check(G.file_kind("x.FA.gz") == "fasta" and G.file_kind("a.gff3") == "gff" and G.file_kind("r.out") == "repeats",
      "file kinds")
check(all(G.file_kind(x) == "aln" for x in ("a.delta", "b.paf.gz", "c.sam", "d.bam", "e.maf", "f.m8", "g.blast6")),
      "file kinds: alignment files")

# ---------------------------------------------------------------- FASTA inspection
ins = G.Inspector()


def inspect(p):
    for _ in range(200):
        r = ins.get(p)
        if r["status"] != "pending":
            return r
        time.sleep(0.02)
    return r


fa = write("g/A.fa", ">chr2 x\nACGT\nAC\n>chr10\nAAAA\n>chr1\nA\n")
r = inspect(fa)
check(r["status"] == "done" and r["n"] == 3 and r["total"] == 11, "FASTA: 3 sequences, 11 bp")
check([q[0] for q in r["seqs"]] == ["chr1", "chr2", "chr10"] and r["seqs"][1][1] == 6, "sequences in natural order")
check(inspect(write("g/B.fa.gz", ">s\nACGTACGT\n", gz=True))["total"] == 8, "gzip FASTA")
r = inspect(write("g/W.fa", ">w1\r\nACGT\r\nAC\r\n"))
check(r["total"] == 6 and r["crlf"], "Windows line ends detected, lengths right")
check(inspect(write("g/bad.fa", "hello\n"))["status"] == "error", "not FASTA: error")
check(inspect(os.path.join(tmp, "none.fa"))["status"] == "error", "missing file: error")
many = write("g/many.fa", "".join(">c%d\n%s\n" % (i, "A" * (1000 - i)) for i in range(400)))
r = inspect(many)
check(len(r["seqs"]) == G.MAX_SEQS and r["others"][0] == 100 and r["others"][1] == sum(1000 - i for i in range(300, 400)),
      "many sequences: the 300 longest, the others counted")

# ---------------------------------------------------------------- commands


class FakeEnv(object):
    def __init__(self, engines=("mummer", "lastz", "minimap2", "winnowmap2"), cuda=False):
        self.engines, self.cuda, self.cpus = list(engines), cuda, 4
        self.tools = {"nucmer": "/x/nucmer", "mumsyn": "/x/mumsyn", "delta-filter": "/x/delta-filter",
                      "show-coords": "/x/show-coords"}
        self.workdir = os.path.join(tmp, "work")


env = FakeEnv()
B = write("g/B.fa", ">b\nACGT\n")
C = write("g/C.fa", ">c\nACGT\n")
sp = G.build_pair({"ref": fa, "qry": B}, env)
nuc = sp["steps"][0]["argv"]
check(nuc[0] == "/x/nucmer" and nuc[-2:] == [fa, B] and "-p" in nuc, "pair: nucmer REF QRY -p")
check(sp["outdir"] == os.path.join(env.workdir, "A_vs_B") and sp["name"] == "A_vs_B", "pair: default output folder")
check([s["label"][:2] for s in sp["steps"]] == ["比对", "一对", "比对", "点图"], "pair: 4 steps")
check(sp["steps"][1]["stdout"].endswith("A_vs_B.filter.delta"), "pair: delta-filter output")
dot = sp["steps"][-1]["argv"]
check(dot[1] == "dotplot" and dot[2].endswith(".filter.delta") and "--ref-name" in dot, "pair: dot plot of the 1-to-1 alignments")
sp = G.build_pair({"ref": fa, "qry": B, "aligner": "minimap2", "preset": "asm5", "threads": 8, "filter": False,
                   "dot_color": "strand", "dot_min_len": 500, "dot_layout": True, "extra": "--engine-opts '-N 20'"}, env)
nuc = sp["steps"][0]["argv"]
check(nuc[nuc.index("--aligner") + 1] == "minimap2" and nuc[nuc.index("--preset") + 1] == "asm5" and
      nuc[nuc.index("-t") + 1] == "8", "pair: minimap2, preset, threads")
check("--engine-opts" in nuc and "-N 20" in nuc, "pair: extra options split like a shell")
check(len(sp["steps"]) == 3 and sp["steps"][-1]["argv"][2].endswith("A_vs_B.delta"), "pair: no filter step")
d = sp["steps"][-1]["argv"]
check(d[d.index("--dot-color") + 1] == "strand" and d[d.index("--dot-min-len") + 1] == "500" and "--dot-layout" in d,
      "pair: dot plot options")
sp = G.build_pair({"ref": fa, "qry": B, "aligner": "lastz", "lastz_preset": "fast", "preset": "asm5"}, env)
nuc = sp["steps"][0]["argv"]
check(nuc[nuc.index("--preset") + 1] == "fast", "pair: LASTZ takes its own preset")
sp = G.build_pair({"ref": fa, "qry": B, "match": "maxmatch", "minmatch": 15, "mincluster": 40}, env)
nuc = sp["steps"][0]["argv"]
check("--maxmatch" in nuc and nuc[nuc.index("-l") + 1] == "15" and nuc[nuc.index("-c") + 1] == "40",
      "pair: MUMmer options")
raises(lambda: G.build_pair({"ref": fa, "qry": os.path.join(tmp, "no.fa")}, env), "查询基因组不存在", "pair: missing file")
raises(lambda: G.build_pair({"ref": fa, "qry": B, "aligner": "minimap2"}, FakeEnv(["mummer", "lastz"])), "没有 minimap2",
       "pair: engine not built")
raises(lambda: G.build_pair({"ref": fa, "qry": B, "gpu": True}, env), "CUDA", "pair: GPU without CUDA")
check("--gpu" in G.build_pair({"ref": fa, "qry": B, "gpu": True}, FakeEnv(cuda=True))["steps"][0]["argv"],
      "pair: --gpu with CUDA")
raises(lambda: G.build_pair({"ref": fa, "qry": B, "threads": "x"}, env), "线程数", "pair: bad number")
W = os.path.join(tmp, "g", "W.fa")
sp = G.build_pair({"ref": W, "qry": B}, env)
check(sp["steps"][0].get("internal") == "lf" and sp["steps"][1]["argv"][-2] == sp["steps"][0]["dest"],
      "pair: Windows line ends converted first, the copy aligned")
os.makedirs(os.path.join(env.workdir, "A_vs_B"), exist_ok=True)
write("work/A_vs_B/old.txt", "x")
check(G.build_pair({"ref": fa, "qry": B}, env)["outdir"].endswith("A_vs_B_2"), "pair: a used folder is not re-used")
check(G.build_pair({"ref": fa, "qry": B, "parent": os.path.join(tmp, "elsewhere"), "name": "run1"}, env)["outdir"] ==
      os.path.join(tmp, "elsewhere", "run1"), "pair: chosen location and name")

gs = [{"path": fa, "name": "A"}, {"path": B, "name": "B"}, {"path": C, "name": "C"}]
sm = G.build_multi({"genomes": gs, "aligners": ["mummer", "minimap2", "lastz"], "preset": "asm20", "lastz_preset": "fast",
                    "pairs": "adjacent", "filter": "m", "threads": 3, "unique": True, "dot_color": "strand"}, env)
cmd = sm["steps"][0]["argv"]
check(cmd[1] == "--multi" and cmd[-3:] == ["A=" + fa, "B=" + B, "C=" + C], "multi: --multi NAME=PATH in order")
check(cmd[cmd.index("--aligner") + 1] == "mummer,minimap2,lastz" and "--preset" not in cmd and
      cmd[cmd.index("--minimap2-preset") + 1] == "asm20" and cmd[cmd.index("--lastz-preset") + 1] == "fast",
      "multi: engines, a preset for each engine")
check(cmd[cmd.index("--pairs") + 1] == "adjacent" and cmd[cmd.index("--filter") + 1] == "m" and "--unique" in cmd,
      "multi: pairs, filter, unique")
check(cmd[cmd.index("--dotplot-opts") + 1] == "--dot-color strand", "multi: dot plot colour")
check(sm["title"] == "3 个基因组：A, B, C", "multi: title")
sm = G.build_multi({"genomes": gs, "aligners": ["mummer"], "loci": 50, "locus_len": 800,
                    "tree_methods": ["concat", "astral"], "busco_lineage": "embryophyta_odb10", "busco_offline": True}, env)
cmd = sm["steps"][0]["argv"]
check(cmd[cmd.index("--loci") + 1] == "50" and cmd[cmd.index("--locus-len") + 1] == "800" and
      cmd[cmd.index("--tree-methods") + 1] == "concat,astral", "multi: species tree")
check(cmd[cmd.index("--busco-lineage") + 1] == "embryophyta_odb10" and "--busco-offline" in cmd, "multi: BUSCO")
raises(lambda: G.build_multi({"genomes": gs[:2], "loci": 10}, env), "3 个基因组", "multi: tree needs 3 genomes")
raises(lambda: G.build_multi({"genomes": gs[:1]}, env), "至少需要 2 个", "multi: 2 genomes at least")
raises(lambda: G.build_multi({"genomes": [gs[0], dict(gs[1], name="A")]}, env), "名称重复", "multi: duplicate names")
raises(lambda: G.build_multi({"genomes": gs, "gff": os.path.join(tmp, "nogff")}, env), "注释文件夹不存在",
       "multi: missing annotation folder")
sm = G.build_multi({"genomes": gs + [{"path": W, "name": "W"}], "repeats": "softmask"}, env)
check(sm["steps"][0].get("internal") == "lf" and sm["steps"][1]["argv"][-1] == "W=" + sm["steps"][0]["dest"] and
      "softmask" in sm["steps"][1]["argv"], "multi: CRLF genome converted; soft-masked repeats")

# alignment files of other programs: mumsyn import
pf = write("g/A_vs_B.paf", "q\t10\t0\t10\t+\tt\t10\t0\t10\t10\t10\t60\n")
sf = write("g/x.sam", "@SQ\tSN:t\tLN:10\n")
si = G.build_import({"files": [{"path": pf, "ref": "A", "qry": "B"}, {"path": sf, "names": ["A", "C"]}],
                     "genomes": [{"name": "A", "fasta": fa}, {"name": "B"}], "order": ["B", "A"], "filter": "m",
                     "min_identity": "90", "min_aln_len": 500, "dot_color": "strand"}, env)
cmd = si["steps"][0]["argv"]
check(cmd[:2] == ["/x/mumsyn", "import"] and cmd[cmd.index("--filter") + 1] == "m" and
      cmd[cmd.index("--min-identity") + 1] == "90.0" and cmd[cmd.index("--min-aln-len") + 1] == "500",
      "import: mumsyn import with the filter")
check(cmd[cmd.index("--genome") + 1] == "A=" + fa and cmd.count("--genome") == 1 and cmd[cmd.index("--order") + 1] == "B,A" and
      cmd[cmd.index("--dot-color") + 1] == "strand", "import: FASTA files given, order, dot plot colour")
check(cmd[-2:] == ["A:B=" + pf, sf] and si["title"] == "导入 3 个基因组：A, B, C" and si["kind"] == "import",
      "import: REF:QRY=FILE, files named by their content kept as they are")
raises(lambda: G.build_import({"files": [{"path": pf, "ref": "A", "qry": "A"}]}, env), "名称相同", "import: same genome twice")
raises(lambda: G.build_import({"files": [{"path": pf, "ref": "A b", "qry": "B"}]}, env), "只能使用", "import: bad genome name")
raises(lambda: G.build_import({"files": []}, env), "至少一个", "import: no file")
raises(lambda: G.build_import({"files": [{"path": pf, "ref": "A", "qry": "B"}], "genomes": [{"name": "A", "fasta": "/no.fa"}]}, env),
      "FASTA", "import: missing FASTA file")

# Ribbon palettes are independent of dot-plot colors. Multi uses nucmer's forwarding option.
multi_spec = {"genomes": gs, "dot_color": "strand"}
import_spec = {"files": [{"path": pf}], "dot_color": "strand"}
for build, params in ((G.build_multi, multi_spec), (G.build_import, import_spec)):
    plain = build(params, env)["steps"][-1]["argv"]
    check(build(dict(params, ribbon_palette="classic"), env)["steps"][-1]["argv"] == plain and
          not any("--ribbon-palette" in arg for arg in plain), build.__name__ + ": unchanged default")
    for palette in ("estuary", "meadow", "dusk", "clay", "accessible"):
        argv = build(dict(params, ribbon_palette=palette), env)["steps"][-1]["argv"]
        flag, value = (("--plot-opts", "--ribbon-palette " + palette) if build == G.build_multi
                       else ("--ribbon-palette", palette))
        i = argv.index(flag)
        check(argv[i + 1] == value and argv[:i] + argv[i + 2:] == plain, build.__name__ + ": palette " + palette)
    for bad in ("unknown", "clay --width 10", ["meadow"], None):
        raises(lambda: build(dict(params, ribbon_palette=bad), env), "桑基图配色", build.__name__ + ": invalid palette")
    for palette in ("classic", "estuary"):
        argv = build(dict(params, ribbon_mode="label", ribbon_palette=palette), env)["steps"][-1]["argv"]
        opts = (["--ribbon-palette", palette] if palette != "classic" else []) + ["--color-by", "label"]
        forwarded = ["--plot-opts", " ".join(opts)] if build == G.build_multi else opts
        j = argv.index(forwarded[0])
        check(argv[j:j+len(forwarded)] == forwarded and argv[:j] + argv[j+len(forwarded):] == plain,
              build.__name__ + ": label colors with " + palette)
    raises(lambda: build(dict(params, ribbon_mode="bad"), env), "着色模式", build.__name__ + ": invalid mode")
for sep in (" ", "="):
    old_opts = "--order B,A,C --ribbon-palette clay"
    settings = dict(multi_spec, extra="--plot-opts" + sep + "'" + old_opts + "'")
    for palette, opts in (("classic", old_opts), ("dusk", "--ribbon-palette dusk " + old_opts)):
        argv = G.build_multi(dict(settings, ribbon_palette=palette), env)["steps"][-1]["argv"]
        check(argv[-4] == ("--plot-opts=" if sep == "=" else "") + opts and
              sum(a.startswith("--plot-opts") for a in argv) == 1, "multi: preserve advanced plot options")
raises(lambda: G.build_multi(dict(multi_spec, ribbon_palette="clay", extra="--plot-opts"), env),
       "缺少参数", "multi: incomplete forwarding option")

for first, last in ((" ", "="), ("=", " ")):
    advanced = "--plot-opts" + first + "'--order A,B,C' --plot-opts" + last + "'--width 900'"
    got = G.plot_args(dict(ribbon_palette="dusk", ribbon_mode="label", extra=advanced), multi=True)
    expected = advanced.replace("--width", "--ribbon-palette dusk --color-by label --width")
    check(got == G.opt_args(expected), "multi: only the last --plot-opts value takes effect")
raises(lambda: G.plot_args(dict(ribbon_mode="label", extra="--plot-opts='--width 900' --plot-opts"), multi=True),
       "缺少参数", "multi: incomplete final forwarding option")

# ---------------------------------------------------------------- jobs
state = os.path.join(tmp, "state")
jenv = FakeEnv()
jenv.settings = None
jenv.version = "test"
jenv.run_env = lambda: dict(os.environ)
jobs = G.Jobs(state, jenv)


def wait(j, ms=20000):
    t = time.time()
    while j["status"] in ("queued", "running") and time.time() - t < ms / 1000.0:
        time.sleep(0.05)
    return j["status"]


out1 = os.path.join(tmp, "job1")
j = jobs.submit({"kind": "pair", "title": "t1", "outdir": out1, "name": "x", "inputs": [], "steps": [
    {"argv": ["sh", "-c", "echo hello; echo err >&2"], "label": "one"},
    {"argv": ["sh", "-c", "echo to-file"], "stdout": os.path.join(out1, "o.txt"), "label": "two"}]})
check(wait(j) == "done" and j["rc"] == 0 and j["step"] == 2, "job: 2 steps done")
log = open(j["log"]).read()
check("hello" in log and "err" in log and "== 完成" in log, "job: output and errors in the log")
check(open(os.path.join(out1, "o.txt")).read() == "to-file\n", "job: standard output to a file")
j2 = jobs.submit({"kind": "pair", "title": "t2", "outdir": os.path.join(tmp, "job2"), "name": "x", "inputs": [],
                  "steps": [{"argv": ["sh", "-c", "exit 3"], "label": "bad"}, {"argv": ["true"], "label": "never"}]})
check(wait(j2) == "failed" and j2["rc"] == 3 and "第 1 步" in j2["error"] and j2["step"] == 1, "job: failure stops the job")
j3 = jobs.submit({"kind": "pair", "title": "t3", "outdir": os.path.join(tmp, "job3"), "name": "x", "inputs": [],
                  "steps": [{"argv": ["sh", "-c", "sleep 30"], "label": "long"}]})
j4 = jobs.submit({"kind": "pair", "title": "t4", "outdir": os.path.join(tmp, "job4"), "name": "x", "inputs": [],
                  "steps": [{"argv": ["true"], "label": "q"}]})
for _ in range(100):
    if j3["status"] == "running":
        break
    time.sleep(0.05)
check(j4["status"] == "queued", "job: one job at a time, the next one queued")
jobs.cancel(j4["id"])
check(j4["status"] == "cancelled", "job: queued job cancelled")
t0 = time.time()
jobs.cancel(j3["id"])
check(wait(j3) == "cancelled" and time.time() - t0 < 5, "job: running job cancelled (process group stopped)")
r = jobs.rerun(j2["id"])
check(r and r["id"] != j2["id"] and r["steps"] == j2["steps"], "job: re-run")
wait(r)
check(jobs.remove(j2["id"]) and not os.path.exists(j2["log"]) and jobs.get(j2["id"]) is None, "job: record removed")
cv = jobs.submit({"kind": "pair", "title": "lf", "outdir": os.path.join(tmp, "job5"), "name": "x", "inputs": [],
                  "steps": G.lf_inputs([W], os.path.join(tmp, "job5"))[1]})
check(wait(cv) == "done" and open(os.path.join(tmp, "job5", "input", "W.fa"), "rb").read() == b">w1\nACGT\nAC\n",
      "job: CRLF conversion step")
slow = jobs.submit({"kind": "pair", "title": "slow", "outdir": os.path.join(tmp, "job6"), "name": "x", "inputs": [],
                    "steps": [{"argv": ["sh", "-c", "sleep 30"], "label": "long"}]})
for _ in range(100):
    if slow["status"] == "running":
        break
    time.sleep(0.05)
jobs.stop_all()
check(slow["status"] == "interrupted", "job: stopped when the interface closes")
again = G.Jobs(state, jenv)
check(again.get(slow["id"])["status"] == "interrupted" and again.get(j["id"])["status"] == "done",
      "job: list kept between starts")

# ---------------------------------------------------------------- result lists
rd = os.path.join(tmp, "res")
for f in ("report.html", "diff/report.html", "methods.tsv", "mummer/report.html", "mummer/plots/karyotype.png",
          "mummer/plots/karyotype.pdf", "mummer/plots/dotplot_A__B.html", "mummer/plots/dotplot_A__B.pdf",
          "minimap2/report.html", "minimap2/plots/matrix.pdf", "mummer/phylo/species_tree.pdf"):
    write("res/" + f, "x")
res, prev = G.results_of({"kind": "multi", "outdir": rd, "name": "r"})
labels = [x["label"] for x in res]
check(labels[0].startswith("总报告") and "各比对引擎结果的差异" in labels, "results: overall report, differences")
check("交互式点图 A vs B" in labels and "共线性图（PDF）" in labels and "物种树（PDF）" in labels, "results: figure names")
check(prev == "mummer/plots/karyotype.png", "results: synteny figure as preview")
check(set(x["group"] for x in res) == {"", "mummer", "minimap2"}, "results: grouped by engine")
pd = os.path.join(tmp, "pres")
for f in ("p.dotplot.html", "p.dotplot.png", "p.delta"):
    write("pres/" + f, "x")
res, prev = G.results_of({"kind": "pair", "outdir": pd, "name": "p"})
check(res[0]["rel"] == "p.dotplot.html" and prev == "p.dotplot.png", "results of two genomes")

# ---------------------------------------------------------------- sequences for the dot plot pages
import random
rng = random.Random(7)
seqs = [("s1", "".join(rng.choice("ACGT") for _ in range(25000))), ("s2", "".join(rng.choice("acgtN") for _ in range(777))),
        ("s3", "".join(rng.choice("ACGT") for _ in range(5003)))]


def fa_text(width, eol="\n", irregular=False):
    out = []
    for n, q in seqs:
        out.append(">" + n + " description" + eol)
        i = 0
        while i < len(q):
            w = rng.randint(1, 90) if irregular else width
            out.append(q[i:i + w] + eol)
            i += w
    return "".join(out)


truth = dict(seqs)
for label, text, gz in (("60 bp lines", fa_text(60), False), ("irregular lines", fa_text(0, irregular=True), False),
                        ("CRLF", fa_text(70, "\r\n"), False), ("gzip", fa_text(80), True)):
    f = write("seq/%s.fa%s" % (label.replace(" ", "_"), ".gz" if gz else ""), text, gz=gz)
    si = G.SeqIndex(os.path.join(tmp, "seqstate_" + label.replace(" ", "_")))
    si.CP = 1000                                        # many checkpoints
    plain, idx = si.get(f)
    good = sorted(idx) == ["s1", "s2", "s3"] and idx["s1"][0] == 25000 and len(idx["s1"][1]) == 25
    for n, a, b in [("s1", 1, 1), ("s1", 999, 1002), ("s1", 1000, 1000), ("s1", 1001, 3001), ("s1", 1, 25000), ("s2", 770, 777),
                    ("s3", 4999, 5003)] + [(n, x, x + rng.randint(0, 4000)) for n in ("s1", "s3") for x in
                                         (rng.randint(1, 4000) for _ in range(10))]:
        got = si.fetch(f, n, a, b).decode()
        good = good and got == truth[n][a - 1:min(b, len(truth[n]))]
    check(good, "sequences (%s): index, ranges read back exactly" % label)
    if gz:
        check(plain != f and plain.startswith(si.dir), "sequences (gzip): decompressed once into the cache folder")
    si2 = G.SeqIndex(si.dir[:-4])
    si2.CP = 1000
    si2.build = lambda p: (_ for _ in ()).throw(AssertionError("index built again"))
    try:
        check(si2.fetch(f, "s3", 10, 20).decode() == truth["s3"][9:20], "sequences (%s): index cached on disk" % label)
    except AssertionError as e:
        check(False, "sequences (%s): %s" % (label, e))
try:
    G.SeqIndex(os.path.join(tmp, "seqx")).fetch(f, "nope", 1, 2)
    check(False, "sequences: unknown sequence")
except ValueError:
    check(True, "sequences: unknown sequence refused")

# ---------------------------------------------------------------- web server
args = argparse.Namespace(token="tok123", state_dir=os.path.join(tmp, "wstate"), workdir=os.path.join(tmp, "wwork"),
                          host="127.0.0.1")
app = G.App(args)
srv = G.ThreadingHTTPServer(("127.0.0.1", 0), G.make_handler(app))
app.server, app.port = srv, srv.server_address[1]
threading.Thread(target=srv.serve_forever, daemon=True).start()


def req(method, url, body=None, token="tok123", host=None, raw=False, headers=None):
    c = http.client.HTTPConnection("127.0.0.1", app.port, timeout=20)
    h = dict(headers or {})
    if token:
        h["X-Token"] = token
    if host:
        h["Host"] = host
    data = body if isinstance(body, (bytes, type(None))) else json.dumps(body).encode()
    c.request(method, url, body=data, headers=h)
    r = c.getresponse()
    d = r.read()
    c.close()
    if raw:
        return r.status, d, dict(r.getheaders())
    try:
        return r.status, json.loads(d.decode() or "null")
    except ValueError:
        return r.status, d


check(req("GET", "/api/info", token=None)[0] == 403, "server: no token, no access")
check(req("GET", "/api/info", token="wrong")[0] == 403, "server: wrong token refused")
check(req("GET", "/api/info", host="evil.example:%d" % app.port)[0] == 403, "server: other host names refused")
st, info = req("GET", "/api/info")
check(st == 200 and info["workdir"] == os.path.join(tmp, "wwork") and "engines" in info, "server: info")
st, page, hd = req("GET", "/?token=tok123", token=None, raw=True)
check(st == 200 and b"GenoAstra" in page and "mxg_token=tok123" in hd.get("Set-Cookie", "") and
      "HttpOnly" in hd.get("Set-Cookie", ""), "server: page with the token cookie")
check(req("GET", "/api/info", token=None, headers={"Cookie": "mxg_token=tok123"})[0] == 200, "server: cookie accepted")
st, ls = req("GET", "/api/ls?path=" + os.path.join(tmp, "g"))
check(st == 200 and [e["name"] for e in ls["entries"]][:1] == ["A.fa"] and ls["parent"] == tmp, "server: folder listing")
st, ls = req("GET", "/api/ls?path=" + fa)
check(st == 200 and ls["select"] == "A.fa" and ls["path"] == os.path.dirname(fa), "server: a file path opens its folder")
check(req("GET", "/api/ls?path=/no/such/dir")[0] == 400, "server: missing folder")
data = b">up\nACGTACGT\n"
st, r = req("POST", "/api/upload?check=1&size=%d&name=up.fa" % len(data), data[:5])
check(st == 200 and r["path"] is None, "upload: new file")
st, r = req("POST", "/api/upload?size=%d&name=up.fa" % len(data), data)
up = r["path"]
check(st == 200 and open(up, "rb").read() == data and up.startswith(os.path.join(tmp, "wwork", "genomes")),
      "upload: copied to the results folder")
st, r = req("POST", "/api/upload?check=1&size=%d&name=up.fa" % len(data), data[:5])
check(r["path"] == up and r["reused"], "upload: same file re-used")
st, r = req("POST", "/api/upload?size=%d&name=up.fa" % len(data), b">up\nTTTTTTTT\n")
check(r["path"].endswith("up_2.fa"), "upload: other file of the same name kept apart")
st, r = req("POST", "/api/run", {"kind": "pair", "ref": fa, "qry": B, "check": True})
if app.env.tools.get("nucmer"):
    check(st == 200 and len(r["commands"]) == 4 and r["outdir"].startswith(os.path.join(tmp, "wwork")),
          "server: command preview")
else:
    check(st == 400, "server: no nucmer next to the script")
check(req("POST", "/api/run", {"kind": "zzz"})[0] == 400, "server: unknown job kind")
if app.env.tools.get("mumsyn"):
    for _ in range(300):
        st, ai = req("GET", "/api/inspect_aln?path=" + pf)
        if ai.get("status") != "pending":
            break
        time.sleep(0.1)
    check(ai.get("status") == "done" and ai["format"] == "paf" and ai["pairs"][0]["ref"] == "A" and
          ai["pairs"][0]["alignments"] == 1, "server: alignment file inspected (mumsyn import --inspect)")
    for _ in range(300):
        st, ai = req("GET", "/api/inspect_aln?path=" + os.path.join(tmp, "g", "bad.fa"))
        if ai.get("status") != "pending":
            break
        time.sleep(0.1)
    check(ai.get("status") == "error", "server: not an alignment file")
st, r = req("POST", "/api/upload?size=4&name=x.paf&dir=alignments", b"abcd")
check(st == 200 and os.path.dirname(r["path"]).endswith(os.path.join("wwork", "alignments")), "upload: alignment files in their own folder")
# results served by job key, in a sandbox
jd = os.path.join(tmp, "served")
write("served/a.html", "<p>hi</p>")
write("served/sub/b.tsv", "x\ty\n")
jj = app.jobs.submit({"kind": "pair", "title": "s", "outdir": jd, "name": "a", "inputs": [], "steps": [{"argv": ["true"], "label": "t"}]})
wait(jj)
st, jl = req("GET", "/api/jobs/" + jj["id"])
base = jl["files"]
st, body, hd = req("GET", base + "a.html", token=None, raw=True)
check(st == 200 and body == b"<p>hi</p>" and "sandbox" in hd.get("Content-Security-Policy", ""),
      "results: served by job key, HTML in a sandbox")
st, body, hd = req("GET", base + "sub/b.tsv", token=None, raw=True)
check(st == 200 and hd["Content-Type"].startswith("text/plain"), "results: tables as text")
check(req("GET", base.replace(jj["key"], "x" * 16) + "a.html", token=None, raw=True)[0] == 404, "results: wrong key")
check(req("GET", base + "%2e%2e/%2e%2e/etc/passwd", token=None, raw=True)[0] == 404, "results: no way out of the folder")
check("key" not in jl and jl["files"].count("/") == 4, "results: key only inside the address")
# sequences for the dot plot pages of a job: CORS, the job's files only
sfa = write("served/genome.fa", ">g1\n" + "ACGT" * 500 + "\n")
other = write("other/elsewhere.fa", ">o1\nAAAA\n")
inp = write("seq/input.fa", ">i1\n" + "GATTACA" * 100 + "\n")
jx = app.jobs.submit({"kind": "pair", "title": "seq", "outdir": jd, "name": "a", "inputs": [inp], "steps": [{"argv": ["true"], "label": "t"}]})
wait(jx)
st, jl2 = req("GET", "/api/jobs/" + jx["id"])
b2 = jl2["files"]
st, body, hd = req("GET", b2 + "_mxg/info", token=None, raw=True)
check(st == 200 and json.loads(body.decode())["ok"] and hd.get("Access-Control-Allow-Origin") == "*",
      "dot plot pages: the interface answers (open to the sandboxed pages)")
st, body, hd = req("GET", b2 + "_mxg/seq?path=%s&name=i1&start=8&end=21" % inp, token=None, raw=True)
check(st == 200 and body == b"GATTACAGATTACA" and hd.get("Access-Control-Allow-Origin") == "*", "dot plot pages: range of an input genome")
st, body, hd = req("GET", b2 + "_mxg/seq?path=%s&name=g1&start=1&end=8" % sfa, token=None, raw=True)
check(st == 200 and body == b"ACGTACGT", "dot plot pages: a file in the result folder (decompressed or converted copies)")
check(req("GET", b2 + "_mxg/seq?path=%s&name=o1&start=1&end=4" % other, token=None, raw=True)[0] == 403,
      "dot plot pages: other files refused")
check(req("GET", b2.replace(jx["key"], "y" * 16) + "_mxg/seq?path=%s&name=i1&start=1&end=4" % inp, token=None, raw=True)[0] == 404,
      "dot plot pages: wrong job key")
check(req("GET", b2 + "_mxg/seq?path=%s&name=nope&start=1&end=4" % inp, token=None, raw=True)[0] == 400 and
      req("GET", b2 + "_mxg/seq?path=%s&name=i1&start=1&end=300000000" % inp, token=None, raw=True)[0] == 400,
      "dot plot pages: unknown sequence, too long a range")
# alignments of a window of a dot plot page (pages holding only some of them): from the job's delta file
if app.env.tools.get("mumsyn"):
    st, body, hd = req("GET", b2 + "_mxg/info", token=None, raw=True)
    check(json.loads(body.decode()).get("dotwin") is True, "dot plot pages: window queries offered")
    write("served/w.delta", "/x/A.fa /x/B.fa\nNUCMER\n>r1 q1 10000 8000\n100 600 200 700 3 3 0\n0\n2000 2600 5000 4400 0 0 0\n0\n"
          "9000 9500 100 600 0 0 0\n0\n>r2 q1 5000 8000\n10 400 7000 7390 0 0 0\n0\n")
    win = lambda b: req("POST", b2 + "_mxg/dotwin", json.dumps(b).encode(), token=None, raw=True,
                        headers={"Content-Type": "text/plain"})
    st, body, hd = win({"path": "w.delta", "x": [["r1", 1, 3000], ["r2", 1, 100]], "y": [["q1", 1, 8000]]})
    j = json.loads(body.decode()) if st == 200 else {}
    got = sorted(tuple(j["recs"][k:k + 8]) for k in range(0, len(j.get("recs", [])), 8))
    check(st == 200 and hd.get("Access-Control-Allow-Origin") == "*" and j["names"] and len(got) == 3 and
          sorted((j["names"][g[0]], g[1], g[6]) for g in got) == [("r1", 100, 1), ("r1", 2000, 0), ("r2", 10, 1)],
          "dot plot pages: the alignments of a window (both strands, two sequences)")
    st, body, hd = win({"path": "w.delta", "swap": True, "x": [["q1", 1, 650]], "y": [["r1", 1, 10000]], "min_len": 450})
    j = json.loads(body.decode())
    check(st == 200 and j["n"] == 2, "dot plot pages: query along the horizontal axis (swapped), filters of the plot")
    check(win({"path": "../other/elsewhere.fa", "x": [], "y": []})[0] == 404 and win({"path": "a.html", "x": [], "y": []})[0] == 404,
          "dot plot pages: window queries read the job's delta files only")
    check(req("POST", b2.replace(jx["key"], "y" * 16) + "_mxg/dotwin", b"{}", token=None, raw=True)[0] == 404,
          "dot plot pages: window queries need the job key")
# settings: more folders of programs
bind = os.path.join(tmp, "bin")
os.makedirs(bind)
with open(os.path.join(bind, "mafft"), "w") as f:
    f.write("#!/bin/sh\n")
os.chmod(os.path.join(bind, "mafft"), 0o755)
st, info = req("POST", "/api/settings", {"path_extra": [bind]})
check(st == 200 and info["ext"]["mafft"] == os.path.join(bind, "mafft"), "settings: programs found in added folders")
check(json.load(open(os.path.join(tmp, "wstate", "settings.json")))["path_extra"] == [bind], "settings saved")
check(app.env.run_env()["PATH"].startswith(bind + os.pathsep), "settings: jobs run with the added folders")
st, info = req("POST", "/api/settings", {"workdir": os.path.join(tmp, "w2")})
check(info["workdir"] == os.path.join(tmp, "w2") and os.path.isdir(os.path.join(tmp, "w2")), "settings: results folder")
# GPU: what nucmer --gpu-info says, the self-test in the background (emulated GPU: no CUDA needed)
gi = G.parse_gpu_info("gpu: cuda\ncuda-runtime: 12.9\ncuda-driver: 13.0\nwsl: yes\ndevices: 1\n"
                      "GPU0: NVIDIA GeForce RTX 4070 | cc 8.9 | memory 12282 MiB | free 11050 MiB | SMs 46 | "
                      "kernel-timeout yes | memory-pools yes | kernels ok (ptx 89, binary 89)\n")
check(gi["cuda"] and gi["wsl"] and gi["runtime"] == "12.9" and gi["driver"] == "13.0" and gi["devices"] == [
    {"id": 0, "name": "NVIDIA GeForce RTX 4070", "cc": "8.9", "memory_mib": 12282, "free_mib": 11050, "sms": 46,
     "kernel_timeout": True, "memory_pools": True, "kernels": "ok (ptx 89, binary 89)"}], "GPU: nucmer --gpu-info parsed")
gi = G.parse_gpu_info("gpu: cuda\ncuda-runtime: 12.9\ncuda-driver: none\nwsl: no\ndevices: 0\n"
                      "error: cudaErrorNoDevice: no CUDA-capable device is detected\n")
check(gi["devices"] == [] and gi["driver"] is None and gi["error"].startswith("cudaErrorNoDevice"), "GPU: no device, the error")
st, info = req("GET", "/api/info")
check(st == 200 and "gpu" in info and info["gpu_test"]["running"] is False, "GPU: details and self-test state in the info")
st, e = req("POST", "/api/gpu_test", {})
check(st == 400 and "没有启用 GPU" in e["error"], "GPU self-test refused without CUDA")
st, g = req("POST", "/api/gpu_test", {"emulate": True})
check(st == 200 and g["running"], "GPU self-test started (emulated GPU)")
for i in range(600):
    st, g = req("GET", "/api/gpu_test")
    if not g["running"]:
        break
    time.sleep(0.2)
check(g["result"] and g["result"]["ok"] and g["result"]["identical"] and g["result"]["finished"],
      "GPU self-test: result (alignments identical to the CPU)")
check(json.load(open(os.path.join(tmp, "wstate", "gpu_test.json")))["ok"], "GPU self-test: result kept for the next start")
check(req("POST", "/api/quit", {})[0] == 200, "server: quit")
time.sleep(0.3)

shutil.rmtree(tmp, ignore_errors=True)
print("%d failure(s)" % fails if fails else "all server tests passed")
sys.exit(1 if fails else 0)
