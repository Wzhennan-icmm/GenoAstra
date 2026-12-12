#!/usr/bin/env python3
"""Test of the syntenic regions: mumsyn extract (a region or a synteny block of one genome, its counterparts in
the other genomes through the alignments, their sequences) and the same functions in the graphical interface
(mumsyn-gui: /api/jobs/ID/synteny, project, links, extract).

    extract_test.py BUILD_DIR GENOME_DIR WORK_DIR

GENOME_DIR: A.fa B.fa C.fa of gen_synteny_genomes.py multi (scale 0.2): A Chr1 60-140 kb is inverted in B b1 and
C c1a, A Chr2 after 160 kb is on b3 after 120 kb (translocation), A Chr4 is reverse complemented in b4 and at the start of c45.
Three results are made in WORK_DIR: nucmer --multi A B C, a pair A vs C (nucmer, delta-filter -1) as made by the
interface, and mumsyn import of A vs C and B vs C (SAM): B is reached from A through C.
"""
import importlib.machinery
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.error
import urllib.request

B, GDIR, W = [os.path.abspath(x) for x in sys.argv[1:4]]
fails = 0


def check(cond, what):
    global fails
    print(("ok   " if cond else "FAIL ") + what)
    if not cond:
        fails += 1


def run(argv, **kw):
    r = subprocess.run(argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True, **kw)
    return r.returncode, r.stdout, r.stderr


def read_fasta(p):
    res, name, buf = {}, None, []
    with open(p) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    res[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        res[name] = "".join(buf)
    return res


COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def rc(s):
    return s.translate(COMP)[::-1]


def fasta_records(text):
    recs, cur = [], None
    for line in text.splitlines():
        if line.startswith(">"):
            cur = [line[1:], []]
            recs.append(cur)
        elif cur is not None:
            cur[1].append(line.strip())
    return [(h, "".join(s)) for h, s in recs]


def check_records(recs, genomes, what):
    """each record >GENOME|SEQ:START-END(STRAND) is the slice of the genome (reverse complemented for -)"""
    good = bool(recs)
    for hd, sq in recs:
        m = re.match(r"^([^|]+)\|(.+):(\d+)-(\d+)\(([+-])\)", hd)
        if not m:
            good = False
            continue
        g, seq, s, e, st = m.group(1), m.group(2), int(m.group(3)), int(m.group(4)), m.group(5)
        ref = genomes[g][seq][s - 1:e]
        good = good and sq == (rc(ref) if st == "-" else ref) and len(sq) == e - s + 1
    check(good, what)


def near(x, y, tol):
    return abs(x - y) <= tol


os.makedirs(W, exist_ok=True)
FA = dict((g, os.path.join(GDIR, g + ".fa")) for g in "ABC")
SEQS = dict((g, read_fasta(p)) for g, p in FA.items())
nucmer, mumsyn = os.path.join(B, "nucmer"), os.path.join(B, "mumsyn")

# ---------------------------------------------------------------- three results
multi = os.path.join(W, "multi")
if not os.path.isfile(os.path.join(multi, "mumsyn.json")):
    rc_, o, e = run([nucmer, "--multi", "-p", multi, "-t", "2", "A=" + FA["A"], "B=" + FA["B"], "C=" + FA["C"]])
    check(rc_ == 0, "nucmer --multi A B C" + ("" if rc_ == 0 else ": " + e[-400:]))
pair = os.path.join(W, "pair")
os.makedirs(pair, exist_ok=True)
pre = os.path.join(pair, "A_vs_C")
if not os.path.isfile(pre + ".filter.delta"):
    run([nucmer, "-t", "2", "-p", pre, FA["A"], FA["C"]])
    with open(pre + ".filter.delta", "w") as f:
        subprocess.run([os.path.join(B, "delta-filter"), "-1", pre + ".delta"], stdout=f)
check(os.path.getsize(pre + ".filter.delta") > 1000, "pair A vs C: nucmer, delta-filter -1")
for a in "AB":
    sam = os.path.join(GDIR, "%s_vs_C.sam" % a)
    if not os.path.isfile(sam):
        run([nucmer, "-t", "2", "--sam-long", sam, FA[a], FA["C"]])
imp = os.path.join(W, "imp")
if not os.path.isfile(os.path.join(imp, "mumsyn.json")):
    rc_, o, e = run([mumsyn, "import", "-o", imp, "--genome", "C=" + FA["C"], "A:C=" + os.path.join(GDIR, "A_vs_C.sam"),
                     "B:C=" + os.path.join(GDIR, "B_vs_C.sam")])
    check(rc_ == 0, "mumsyn import A:C, B:C (SAM), FASTA of C only" + ("" if rc_ == 0 else ": " + e[-400:]))
for d in (multi, pair, imp):
    shutil.rmtree(os.path.join(d, "extracted"), ignore_errors=True)


def table(out):
    rows = []
    for line in out.splitlines():
        if line.startswith("#") or not line.strip():
            continue
        t = line.split("\t")
        rows.append({"genome": t[0], "seq": t[1], "start": int(t[2]), "end": int(t[3]), "length": int(t[4]),
                     "strand": t[5], "role": t[6], "coverage": t[7], "identity": t[8], "via": t[9]})
    return rows


def main_of(rows, g):
    return next((r for r in rows if r["genome"] == g and r["role"] in ("main", "source")), None)


# ---------------------------------------------------------------- mumsyn extract
rc_, o, e = run([mumsyn, "extract", "-o", multi, "--region", "A:Chr1:100k-120k"])
T = table(o)
b, c = main_of(T, "B"), main_of(T, "C")
check(rc_ == 0 and T[0]["role"] == "source" and T[0]["start"] == 100000 and T[0]["end"] == 120000,
      "region A:Chr1:100k-120k (k accepted), the source first")
check(b and b["seq"] == "b1" and b["strand"] == "-" and near(b["start"], 80000, 1500) and near(b["end"], 100000, 1500),
      "inversion: A Chr1 100-120 kb on the other strand of B b1 80-100 kb (%s)" % (b and "%d-%d" % (b["start"], b["end"])))
check(c and c["seq"] == "c1a" and c["strand"] == "-" and near(c["start"], 80000, 2000),
      "inversion: and of C c1a (%s)" % (c and "%d-%d" % (c["start"], c["end"])))
check(all(float(r["coverage"]) > 95 for r in (b, c) if r), "counterparts cover the region")
rc_, o, e = run([mumsyn, "extract", "-o", multi, "--region", "A:Chr2:200,000-230,000"])
b = main_of(table(o), "B")
check(b and b["seq"] == "b3" and b["strand"] == "+" and near(b["start"], 160000, 2500),
      "translocation: A Chr2 200-230 kb on B b3 160 kb (%s)" % (b and "%s:%d" % (b["seq"], b["start"])))
rc_, o, e = run([mumsyn, "extract", "-o", multi, "--region", "A:Chr2:140000-170000"])
T = table(o)
others = [r for r in T if r["genome"] == "B" and r["role"] == "other"]
check(main_of(T, "B")["seq"] == "b2" and any(r["seq"] == "b3" for r in others),
      "region across the translocation breakpoint: main counterpart b2, the other part on b3")
rc_, o, e = run([mumsyn, "extract", "-o", multi, "--region", "A:Chr4"])
b = main_of(table(o), "B")
check(b and b["seq"] == "b4" and b["strand"] == "-" and float(b["coverage"]) > 95, "a whole sequence (GENOME:SEQ): A Chr4 on the other strand of b4")

# blocks
blk = [l.rstrip("\n").split("\t") for l in open(os.path.join(multi, "pairs", "A__B.blocks.tsv")) if not l.startswith("#")]
k = next(i for i, t in enumerate(blk) if t[0] == "Chr1" and t[6] == "-") + 1
rc_, o, e = run([mumsyn, "extract", "-o", multi, "--block", "A:B:%d" % k])
T = table(o)
src = [r for r in T if r["role"] == "source"]
t = blk[k - 1]
check(len(src) == 2 and (src[0]["seq"], src[0]["start"], src[0]["end"]) == (t[0], int(t[1]), int(t[2])) and
      (src[1]["seq"], src[1]["start"], src[1]["end"], src[1]["strand"]) == (t[3], int(t[4]), int(t[5]), "-"),
      "block A:B:%d: both sides of the block (blocks.tsv), B on the other strand" % k)
c = main_of(T, "C")
check(c and c["seq"] == "c1a" and c["strand"] == "-", "block: the counterpart in C")

# sequences
fa = os.path.join(W, "x.fa")
rc_, o, e = run([mumsyn, "extract", "-o", multi, "--region", "A:Chr1:100000-120000", "--fasta", fa, "--flank", "50"])
recs = fasta_records(open(fa).read())
check(rc_ == 0 and len(recs) == 3 and recs[0][0].startswith("A|Chr1:99950-120050(+) source") and
      "reverse_complement" in recs[1][0], "--fasta --flank 50: 3 records, the counterparts on the other strand reverse complemented")
check_records(recs, SEQS, "--fasta: every record is the slice of its genome (reverse complement for -)")
# the counterparts in the orientation of the region: they align to it on the forward strand
d = os.path.join(W, "chk")
os.makedirs(d, exist_ok=True)
for i, (hd, sq) in enumerate(recs):
    with open(os.path.join(d, "r%d.fa" % i), "w") as f:
        f.write(">r%d\n%s\n" % (i, sq))
fwd = True
for i in (1, 2):
    run([nucmer, "-p", os.path.join(d, "q%d" % i), os.path.join(d, "r0.fa"), os.path.join(d, "r%d.fa" % i)])
    rc_, o, e = run([os.path.join(B, "show-coords"), "-rclTH", os.path.join(d, "q%d.delta" % i)])
    rows = [l.split("\t") for l in o.splitlines() if l.strip()]
    cov = sum(int(r[1]) - int(r[0]) + 1 for r in rows if int(r[2]) < int(r[3]))
    fwd = fwd and cov > 0.9 * len(recs[0][1])
check(fwd, "the counterparts align to the region on the forward strand (nucmer)")
rc_, o, e = run([mumsyn, "extract", "-o", multi, "--region", "A:Chr1:100000-120000", "--fasta", fa, "--no-orient"])
recs = fasta_records(open(fa).read())
check(all("(+)" in h for h, _ in recs), "--no-orient: the counterparts as they are in their genome")
check_records(recs, SEQS, "--no-orient: slices of the genomes")
rc_, o, e = run([mumsyn, "extract", "-o", multi, "--region", "A:Chr2:140000-170000", "--fasta", fa, "--all-hits", "--table"])
check(len(fasta_records(open(fa).read())) == len(table(o)) > 3, "--all-hits: also the other counterparts; --table")

# JSON
rc_, o, e = run([mumsyn, "extract", "-o", multi, "--region", "A:Chr1:100000-120000", "--json"])
J = json.loads(o)
check(set(J) >= {"sources", "regions", "unreached"} and J["regions"][1]["identity"] > 90 and
      J["regions"][1]["from"] == "A", "--json: sources, regions (identity, mapped from), unreached")

# through a third genome: A and B were not aligned together
rc_, o, e = run([mumsyn, "extract", "-o", imp, "--region", "A:Chr1:100000-120000"])
T = table(o)
b = main_of(T, "B")
check(b and b["seq"] == "b1" and b["strand"] == "-" and b["via"] == "C" and near(b["start"], 80000, 2000),
      "import A:C, B:C: B reached through C (%s)" % (b and "%s %d %s via %s" % (b["seq"], b["start"], b["strand"], b["via"])))
rc_, o, e = run([mumsyn, "extract", "-o", imp, "--region", "A:Chr1:100000-120000", "--fasta", fa])
check(rc_ == 1 and "no FASTA file for A, B" in e and "--genome NAME=FASTA" in e, "imported without FASTA: --fasta asks for the FASTA files")
rc_, o, e = run([mumsyn, "extract", "-o", imp, "--region", "A:Chr1:100000-120000", "--fasta", fa, "--genome", "A=" + FA["A"],
                 "--genome", "B=" + FA["B"]])
recs = fasta_records(open(fa).read())
check(rc_ == 0 and len(recs) == 3, "--genome NAME=FASTA for the genomes imported without FASTA")
check_records(recs, SEQS, "imported result: slices of the genomes")

# errors
for args, msg, what in ((["--region", "A:Chr9:1-10"], "no sequence Chr9 in A", "unknown sequence"),
                        (["--region", "Z:Chr1:1-10"], "no genome Z", "unknown genome"),
                        (["--region", "A:Chr1:900000-1000000"], "outside of Chr1", "range outside of the sequence"),
                        (["--region", "A:Chr1:x-y"], "bad range", "bad range"),
                        (["--block", "A:B:999"], "block 999", "block number"),
                        (["--block", "A:Z:1"], "--block A:B:K", "block of an unknown pair"),
                        ([], "--region GENOME:SEQ:START-END, --regions FILE or --block A:B:K", "nothing selected"),
                        (["--region", "A:Chr1", "--method", "lastz"], None, "--method of a single-method result ignored")):
    rc_, o, e = run([mumsyn, "extract", "-o", multi] + args)
    check((rc_ == 1 and msg in e) if msg else rc_ == 0, "error: " + what + ("" if not msg else " (%s)" % e.strip()[-80:]))

# ---------------------------------------------------------------- the interface: functions
loader = importlib.machinery.SourceFileLoader("G", os.path.join(B, "mumsyn-gui"))
G = importlib.util.module_from_spec(importlib.util.spec_from_loader("G", loader))
loader.exec_module(G)


class Env(object):
    tools = {"mumsyn": mumsyn}


class AppStub(object):
    pass


app = AppStub()
app.env = Env()
app.seqs = G.SeqIndex(os.path.join(W, "state0"))
S = G.Synteny(app)
now = time.time()
JM = {"id": "m1", "key": "k1", "kind": "multi", "status": "done", "outdir": multi, "name": "multi", "title": "A B C",
      "steps": [], "inputs": []}
JP = {"id": "p1", "key": "k2", "kind": "pair", "status": "done", "outdir": pair, "name": "A_vs_C", "title": "A vs C",
      "steps": [{"argv": [nucmer, "-t", "2", "-p", pre, FA["A"], FA["C"]], "label": "比对（nucmer）"}], "inputs": []}
JI = {"id": "i1", "key": "k3", "kind": "import", "status": "done", "outdir": imp, "name": "imp", "title": "import",
      "steps": [], "inputs": []}

d = S.summary(JM)
check([g["name"] for g in d["genomes"]] == ["A", "B", "C"] and all(g["fasta"] for g in d["genomes"]) and
      len(d["pairs"]) == 3 and all(len(d["blocks"][k]) > 3 for k in d["blocks"]),
      "interface, multi: genomes with FASTA, 3 pairs, synteny blocks")
check(d["dots"].get("A__B") == "plots/dotplot_A__B.html", "interface, multi: interactive dot plot of each pair")
k = next(i for i, t in enumerate(d["blocks"]["A__B"]) if t[0] == "Chr1" and t[6] == "-") + 1
r = S.project(JM, {"block": {"pair": "A__B", "index": k}})
roles = [(x["genome"], x["role"], x["strand"]) for x in r["regions"]]
check(roles[:3] == [("A", "source", "+"), ("B", "source", "-"), ("C", "main", "-")], "interface, block: both sides and C (%s)" % roles[:3])
r = S.project(JM, {"region": {"genome": "A", "seq": "Chr1", "start": 100000, "end": 120000}})
c = [x for x in r["regions"] if x["genome"] == "C" and x["role"] == "main"][0]
check(c["seq"] == "c1a" and c["strand"] == "-" and r["unreached"] == [], "interface, region: the counterparts")
rows = [{"genome": x["genome"], "seq": x["seq"], "start": x["start"], "end": x["end"]} for x in r["regions"] if x["role"] != "other"]
L = S.links(JM, {"rows": rows})["links"]
good = bool(L)
for l in L:     # the top start faces the bottom start: B b1 is reversed against A
    if l[0] == 0:
        good = good and l[1] < l[2] and l[3] > l[4]
check(good and {l[0] for l in L} == {0, 1}, "interface, zoomed rows: alignments between adjacent rows, oriented")
L2 = S.links(JM, {"rows": [rows[0], None, rows[2]]})["links"]
check(L2 == [], "interface, zoomed rows: no alignment across an empty row")
x = S.extract(JM, {"regions": r["regions"], "flank": 10, "name": "A Chr1 region", "orient": True})
text = open(x["path"]).read()
check(x["count"] == len(r["regions"]) and x["name"] == "A_Chr1_region.fa" and x["rel"] == "extracted/A_Chr1_region.fa" and
      text.startswith(x["preview"][:1000]), "interface, extract: file in extracted/, safe name, preview")
check_records(fasta_records(text), SEQS, "interface, extract: every record is the slice of its genome")
x2 = S.extract(JM, {"regions": r["regions"][:1], "name": "A Chr1 region"})
check(x2["name"] == "A_Chr1_region_2.fa", "interface, extract: an existing file is not replaced")
check("--fasta" not in x["preview"] and "|" in x["preview"].split("\n")[0], "interface, extract: headers as mumsyn extract")
d = S.summary(JP)
check([g["name"] for g in d["genomes"]] == ["A", "C"] and d["pairs"] == [["A", "C"]] and len(d["blocks"]["A__C"]) > 3 and
      d["dots"] == {}, "interface, pair job: two genomes, synteny blocks chained from the alignments")
r = S.project(JP, {"region": {"genome": "A", "seq": "Chr4", "start": 20000, "end": 60000}})
c = [x for x in r["regions"] if x["genome"] == "C"][0]
check(c["seq"] == "c45" and c["strand"] == "-", "interface, pair job: counterparts (A Chr4 reversed at the start of c45)")
x = S.extract(JP, {"regions": r["regions"], "name": "p"})
check_records(fasta_records(open(x["path"]).read()), SEQS, "interface, pair job: sequences")
d = S.summary(JI)
check([(g["name"], g["fasta"]) for g in d["genomes"]] == [("A", False), ("C", True), ("B", False)],
      "interface, import: genomes without FASTA flagged")
r = S.project(JI, {"region": {"genome": "A", "seq": "Chr1", "start": 100000, "end": 120000}})
bb = [x for x in r["regions"] if x["genome"] == "B" and x["role"] == "main"][0]
check(bb["via"] == ["C"] and bb["strand"] == "-", "interface, import: B through C")
for body, msg, what in (({"regions": r["regions"]}, "没有 FASTA 文件", "missing FASTA"),
                        ({"regions": r["regions"], "fasta": {"A": FA["B"]}}, "不在", "wrong FASTA file"),
                        ({"regions": []}, "没有选择", "nothing to extract"),
                        ({"regions": r["regions"][:1], "flank": -5}, "超出范围", "negative flank")):
    try:
        S.extract(JI, body)
        check(False, "interface, extract error: " + what)
    except ValueError as ex:
        check(msg in str(ex), "interface, extract error: %s (%s)" % (what, ex))
x = S.extract(JI, {"regions": r["regions"], "fasta": {"A": FA["A"], "B": FA["B"]}, "name": "imp"})
check_records(fasta_records(open(x["path"]).read()), SEQS, "interface, import: FASTA files chosen on the page")
for body, msg, what in (({"region": {"genome": "Z", "seq": "x"}}, "没有这个基因组", "unknown genome"),
                        ({"region": {"genome": "A", "seq": "nope"}}, "没有序列", "unknown sequence"),
                        ({"region": {"genome": "A", "seq": "Chr1", "start": 10 ** 9}}, "只有", "start after the end"),
                        ({"block": {"pair": "X__Y", "index": 1}}, "没有这对基因组", "unknown pair"),
                        ({"block": {"pair": "A__B", "index": 999}}, "没有这个共线性区块", "block number")):
    try:
        S.project(JM, body)
        check(False, "interface, error: " + what)
    except ValueError as ex:
        check(msg in str(ex), "interface, error: %s (%s)" % (what, ex))
try:
    S.summary(dict(JM, status="running"))
    check(False, "interface: unfinished job refused")
except ValueError as ex:
    check("还没有完成" in str(ex), "interface: unfinished job refused")

# ---------------------------------------------------------------- the interface: web server
state = os.path.join(W, "gui_state")
shutil.rmtree(state, ignore_errors=True)
os.makedirs(state)
jobs = []
for j in (JM, JP, JI):
    jobs.append(dict(j, created=now, started=now, ended=now, rc=0, step=len(j["steps"]), error=None,
                     log=os.path.join(state, j["id"] + ".log")))
json.dump(jobs, open(os.path.join(state, "jobs.json"), "w"))
port = 21000 + os.getpid() % 20000
srv = subprocess.Popen([os.path.join(B, "mumsyn-gui"), "--no-browser", "--port", str(port), "--token", "TK",
                        "--workdir", os.path.join(W, "gui_work"), "--state-dir", state],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
base = "http://127.0.0.1:%d" % port


def call(path, body=None, token="TK"):
    req = urllib.request.Request(base + path, data=None if body is None else json.dumps(body).encode(),
                                 headers=dict({"Content-Type": "application/json"}, **({"X-Token": token} if token else {})))
    try:
        with urllib.request.urlopen(req, timeout=60) as r:
            return r.status, json.loads(r.read().decode())
    except urllib.error.HTTPError as e:
        return e.code, json.loads(e.read().decode() or "{}")


try:
    for i in range(100):
        try:
            if call("/api/info")[0] == 200:
                break
        except OSError:
            time.sleep(0.1)
    code, d = call("/api/jobs/m1/synteny")
    check(code == 200 and d["files"] == "/files/m1/k1/" and len(d["pairs"]) == 3, "web: GET /api/jobs/ID/synteny")
    check(call("/api/jobs/m1/synteny", token=None)[0] == 403 and call("/api/jobs/m1/project", {}, token="bad")[0] == 403,
          "web: access token required")
    check(call("/api/jobs/zz/synteny")[0] == 404 and call("/api/jobs/zz/extract", {})[0] == 404, "web: unknown job")
    code, r = call("/api/jobs/m1/project", {"region": {"genome": "A", "seq": "Chr1", "start": "100000", "end": "120000"}})
    check(code == 200 and len(r["regions"]) >= 3, "web: POST project")
    code, e = call("/api/jobs/m1/project", {"region": {"genome": "A", "seq": "nope"}})
    check(code == 400 and "没有序列" in e["error"], "web: errors as messages (400)")
    code, e = call("/api/jobs/m1/project", {"region": "x"})
    check(code == 400 and e.get("error"), "web: malformed request answered (400)")
    code, l = call("/api/jobs/m1/links", {"rows": [{"genome": x["genome"], "seq": x["seq"], "start": x["start"], "end": x["end"]}
                                                   for x in r["regions"] if x["role"] != "other"]})
    check(code == 200 and len(l["links"]) > 0, "web: POST links")
    code, x = call("/api/jobs/i1/extract", {"regions": r["regions"][:1], "fasta": {"A": FA["A"]}, "name": "web"})
    check(code == 200 and x["count"] == 1, "web: POST extract")
    with urllib.request.urlopen(base + "/files/i1/k3/" + x["rel"], timeout=30) as f:
        got = f.read().decode()
    check_records(fasta_records(got), SEQS, "web: extracted file served with the results of the job")
finally:
    srv.terminate()
    srv.wait(10)

print("%d failure(s)" % fails if fails else "all extract checks passed")
sys.exit(1 if fails else 0)
