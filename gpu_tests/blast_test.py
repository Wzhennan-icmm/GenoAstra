#!/usr/bin/env python3
"""Test of mumsyn blast and of the BLAST page of the interface: DNA / RNA queries (parsing, RNA, GenBank numbering,
proteins refused), the BLAST databases (made once, made again when the genome changes), blastn options, the hits
grouped into loci (the exons of a transcript), the files, every HSP checked against the query and the genome; then
the interface (background search, history, errors, cancel, the web API).

    blast_test.py BUILD_DIR GENOME_DIR WORK_DIR

There is no NCBI BLAST+ on the development machine: blastn and makeblastdb are the stand-ins of gpu_tests/blast_stub
(the command line and the tabular output of BLAST+, the alignments made by nucmer). With BLAST_REAL=1 the BLAST+
found in the PATH is used instead, and only the checks that do not depend on the stand-in are made.

GENOME_DIR: A.fa B.fa C.fa of gen_synteny_genomes.py multi (scale 0.2); WORK_DIR: the results of extract_test.py
(made here when missing): multi (nucmer --multi A B C), pair (A vs C), imp (mumsyn import A:C, B:C; only C has its
FASTA file).
"""
import gzip
import importlib.machinery
import importlib.util
import json
import os
import random
import shutil
import subprocess
import sys
import time
import urllib.error
import urllib.request

B, GDIR, W = [os.path.abspath(x) for x in sys.argv[1:4]]
SRC = os.path.dirname(os.path.abspath(__file__))
REAL = os.environ.get("BLAST_REAL") == "1"
STUB = os.path.join(SRC, "blast_stub")
ENV = dict(os.environ, PATH=(os.environ["PATH"] if REAL else STUB + os.pathsep + B + os.pathsep + os.environ["PATH"]))
LOG = os.path.join(W, "blast_stub.log")
ENV["BLAST_STUB_LOG"] = LOG
fails = 0


def check(cond, what):
    global fails
    print(("ok   " if cond else "FAIL ") + what)
    if not cond:
        fails += 1


def run(argv, env=None, **kw):
    r = subprocess.run(argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True, env=env or ENV, **kw)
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


os.makedirs(W, exist_ok=True)
FA = dict((g, os.path.join(GDIR, g + ".fa")) for g in "ABC")
SEQS = dict((g, read_fasta(p)) for g, p in FA.items())
nucmer, mumsyn = os.path.join(B, "nucmer"), os.path.join(B, "mumsyn")
loader = importlib.machinery.SourceFileLoader("M", mumsyn)
M = importlib.util.module_from_spec(importlib.util.spec_from_loader("M", loader))
loader.exec_module(M)

multi, pair, imp = [os.path.join(W, x) for x in ("multi", "pair", "imp")]
if not os.path.isfile(os.path.join(multi, "mumsyn.json")):
    run([nucmer, "--multi", "-p", multi, "-t", "2", "A=" + FA["A"], "B=" + FA["B"], "C=" + FA["C"]])
os.makedirs(pair, exist_ok=True)
pre = os.path.join(pair, "A_vs_C")
if not os.path.isfile(pre + ".filter.delta"):
    run([nucmer, "-t", "2", "-p", pre, FA["A"], FA["C"]])
    with open(pre + ".filter.delta", "w") as f:
        subprocess.run([os.path.join(B, "delta-filter"), "-1", pre + ".delta"], stdout=f)
if not os.path.isfile(os.path.join(imp, "mumsyn.json")):
    for a in "AB":
        sam = os.path.join(W, "%s_vs_C.sam" % a)
        if not os.path.isfile(sam):
            run([nucmer, "-t", "2", "--sam-long", sam, FA[a], FA["C"]])
    run([mumsyn, "import", "-o", imp, "--genome", "C=" + FA["C"], "A:C=" + os.path.join(W, "A_vs_C.sam"),
         "B:C=" + os.path.join(W, "B_vs_C.sam")])
check(all(os.path.isfile(os.path.join(d, "mumsyn.json")) for d in (multi, imp)) and os.path.isfile(pre + ".filter.delta"),
      "results: nucmer --multi A B C, pair A vs C, import A:C B:C")
for d in (multi, pair, imp):
    for x in ("blast", "blastdb"):
        shutil.rmtree(os.path.join(d, x), ignore_errors=True)
if REAL:
    t = M.blast_tools()
    if not all(t.values()):
        print("no BLAST+ in the PATH: nothing to test with BLAST_REAL=1")
        sys.exit(77)
    print("real BLAST+: %s (%s)" % (t["blastn"], M.blast_version(t["blastn"])))

# ---------------------------------------------------------------- the queries of the user
if not REAL:
    Q = M.parse_queries(">g1 first gene\nACGTACGTAC GTACGTACGT\n>g2\nacgtacgtacgtacgt\n")
    check([(n, t, s) for n, t, s in Q] == [("g1", "g1 first gene", "ACGTACGTACGTACGTACGT"), ("g2", "g2", "acgtacgtacgtacgt")],
          "queries: FASTA records, names (first word), titles, spaces removed")
    check(M.parse_queries("ACGUACGUACGUAAA\n")[0][:3:2] == ("query_1", "ACGTACGTACGTAAA"), "queries: a bare RNA sequence (U read as T)")
    gb = "        1 acgtacgtac gtacgtacgt acgtacgtac\n       31 ggggcccc\n"
    check(M.parse_queries(gb)[0][2] == "acgtacgtacgtacgtacgtacgtacgtacggggcccc", "queries: GenBank numbering and blocks removed")
    check(M.parse_queries(">x\nAC-GTN-NRYacgu.uu\n")[0][2] == "ACGTNNRYacgttt", "queries: IUPAC codes kept, gaps removed, u read as t")
    check([n for n, t, s in M.parse_queries(">x\nACGTACGTACGT\n>x\nTTTTACGTACGT\n>x\nGGGGACGTACGT\n")] == ["x", "x_2", "x_3"],
          "queries: repeated names made unique")

    def qerr(text, mx=None):
        try:
            M.parse_queries(text, mx)
            return ""
        except ValueError as e:
            return str(e)
    check("p1: looks like a protein" in qerr(">p1\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ\n"), "queries: a protein refused")
    check("characters that are not nucleotides: !" in qerr(">a\nACGTACGTACGT!ACGT\n"), "queries: other characters named")
    check("a: 6 bases, too short" in qerr(">a\nACGTAC\n"), "queries: shorter than 10 bases")
    check(qerr(">a\n>b\nACGTACGTACGTACGT\n") == "a: empty sequence" and qerr("\n\n") == "no sequence", "queries: empty record, nothing")
    check("3 sequences, at most 2" in qerr(">a\nACGTACGTACGT\n>b\nACGTACGTACGT\n>c\nACGTACGTACGT\n", 2), "queries: at most N sequences")

    # loci: the HSPs of a query near each other on one strand of one sequence
    def hsp(seq, s, e, strand, qs, qe, bits=100.0, idy=99.0, ln=None):
        return {"seq": seq, "start": s, "end": e, "strand": strand, "qstart": qs, "qend": qe, "qlen": 1000, "identity": idy,
                "length": ln or (qe - qs + 1), "evalue": 1e-30, "bitscore": bits}
    L = M.blast_loci([hsp("c1", 1000, 1300, "+", 1, 300), hsp("c1", 3000, 3300, "+", 301, 600, 120.0, 95.0),
                      hsp("c1", 9000, 9400, "+", 550, 1000), hsp("c1", 200000, 200300, "+", 1, 300, 300.0),
                      hsp("c1", 1500, 1600, "-", 1, 100, 50.0), hsp("c2", 10, 300, "+", 1, 290, 20.0)], 50000, 3)
    check([(x["seq"], x["start"], x["end"], x["strand"], len(x["hsps"])) for x in L] ==
          [("c1", 1000, 9400, "+", 3), ("c1", 200000, 200300, "+", 1), ("c1", 1500, 1600, "-", 1)],
          "loci: HSPs grouped by sequence, strand and distance; the highest total score first; at most max_hits")
    check(L[0]["qcov"] == 100.0 and L[0]["bitscore"] == 320.0 and L[0]["evalue"] == 1e-30 and
          abs(L[0]["identity"] - (99.0 * 300 + 95.0 * 300 + 99.0 * 451) / 1051) < 0.01 and L[1]["qcov"] == 30.0,
          "loci: query coverage (overlaps counted once), total bit score, best E-value, identity weighted by length")

# ---------------------------------------------------------------- mumsyn blast
rng = random.Random(3)
A = SEQS["A"]
queries = [(">q_inv inside the inversion of A Chr1", A["Chr1"][105000:106000]),
           (">q_rna RNA of A Chr3", A["Chr3"][50000:50600].replace("T", "U")),
           (">q_dna DNA of A Chr3", A["Chr3"][50000:50600]),
           (">q_tx three exons of A Chr2", A["Chr2"][10000:10300] + A["Chr2"][12000:12300] + A["Chr2"][15000:15300]),
           (">q_rc reverse complement of A Chr4", rc(A["Chr4"][30000:31000])),
           (">q_rand", "".join(rng.choice("ACGT") for _ in range(600)))]
qf = os.path.join(W, "cand.fa")
with open(qf, "w") as f:
    for h, s in queries:
        f.write("%s\n%s\n" % (h, "\n".join(s[k:k + 70] for k in range(0, len(s), 70))))
QS = dict((h[1:].split()[0], s.replace("U", "T")) for h, s in queries)
if os.path.exists(LOG):
    os.remove(LOG)
rc_, o, e = run([mumsyn, "blast", "-o", multi, "--query", qf, "-t", "2"])
D = os.path.join(multi, "blast", "cand")
check(rc_ == 0 and "6 queries" in e and "no hit: q_rand" in e and D in e, "mumsyn blast -o RUN --query FILE: 6 queries -> RUN/blast/cand")
J = json.load(open(os.path.join(D, "hits.json"))) if rc_ == 0 else {"loci": [], "hsps": [], "queries": []}
check(sorted(os.listdir(D)) == ["hits.json", "hits.tsv", "loci.tsv", "query.fa", "raw", "summary.json"] and
      sorted(os.listdir(os.path.join(D, "raw"))) == ["A.tsv", "B.tsv", "C.tsv", "query_ids.fa"] and
      sorted(os.listdir(os.path.join(multi, "blastdb"))) == ["A", "B", "C"], "files: hits.tsv, loci.tsv, hits.json, query.fa, raw/, one database per genome in RUN/blastdb")
qn = [q["name"] for q in J["queries"]]


def loci(q, g):
    return [lc for lc in J["loci"] if qn[lc["q"]] == q and lc["genome"] == g]


a = loci("q_inv", "A")
check(len(a) >= 1 and (a[0]["seq"], a[0]["strand"]) == ("Chr1", "+") and abs(a[0]["start"] - 105001) <= 3 and
      abs(a[0]["end"] - 106000) <= 3 and a[0]["identity"] > 99.5 and a[0]["qcov"] > 99, "q_inv: its own place in A first (Chr1:105,001-106,000, +, 100%)")
b, c = loci("q_inv", "B"), loci("q_inv", "C")
check(b and c and (b[0]["seq"], b[0]["strand"], c[0]["seq"], c[0]["strand"]) == ("b1", "-", "c1a", "-") and abs(b[0]["start"] - 94047) < 1500 and
      90 < b[0]["identity"] < 99.5, "q_inv: in B b1 and C c1a on the other strand (the inversion), 96% identity")
r, d = loci("q_rna", "A"), loci("q_dna", "A")
check(r and d and [(x["seq"], x["start"], x["end"], x["strand"]) for x in r] == [(x["seq"], x["start"], x["end"], x["strand"]) for x in d] and
      (r[0]["seq"], abs(r[0]["start"] - 50001) <= 3) == ("Chr3", True), "RNA query: the same hits as its DNA")
t = loci("q_tx", "A")
check(t and len(t[0]["hsps"]) >= 3 and t[0]["qcov"] > 99 and abs(t[0]["start"] - 10001) <= 3 and abs(t[0]["end"] - 15300) <= 3 and
      all(len(loci("q_tx", g)) >= 1 and len(loci("q_tx", g)[0]["hsps"]) >= 3 for g in "BC"),
      "transcript: its 3 exons are one locus (3 HSPs, 100% of the query) in each genome")
x = loci("q_rc", "A")
check(x and (x[0]["seq"], x[0]["strand"]) == ("Chr4", "-") and abs(x[0]["start"] - 30001) <= 3, "a reverse complemented query: on the - strand")
check(not any(loci("q_rand", g) for g in "ABC") and J["no_hit"] == ["q_rand"] and J["found"][qn.index("q_rand")] == [0, 0, 0],
      "a random sequence: no hit")
good = bool(J["hsps"])
for hp in J["hsps"]:
    qs = QS[qn[hp["q"]]]
    ref = SEQS[hp["genome"]][hp["seq"]][hp["start"] - 1:hp["end"]]
    cols = sum(1 for u, v in zip(hp["qseq"], hp["sseq"]) if u != "-" and v != "-" and u.upper() == v.upper())
    good = good and hp["qseq"].replace("-", "").upper() == qs[hp["qstart"] - 1:hp["qend"]].upper() and \
        hp["sseq"].replace("-", "").upper() == (rc(ref) if hp["strand"] == "-" else ref).upper() and \
        len(hp["qseq"]) == len(hp["sseq"]) == hp["length"] and abs(100.0 * cols / hp["length"] - hp["identity"]) < 0.05
check(good, "every HSP: the aligned query = the query from qstart to qend, the aligned subject = the genome (reverse "
            "complement on -), identity = the identical columns (%d HSPs)" % len(J["hsps"]))
T = [l.rstrip("\n").split("\t") for l in open(os.path.join(D, "hits.tsv")) if not l.startswith("#")]
L2 = [l.rstrip("\n").split("\t") for l in open(os.path.join(D, "loci.tsv")) if not l.startswith("#")]
check(len(T) == len(J["hsps"]) and len(L2) == len(J["loci"]) and T[0][0] == "q_inv" and L2[0][1:4] == ["q_inv", "A", "Chr1"] and
      open(os.path.join(D, "query.fa")).readline() == ">q_inv inside the inversion of A Chr1\n",
      "hits.tsv (one line per HSP, its locus), loci.tsv, query.fa with the names of the user")
if not REAL:
    calls = open(LOG).read().splitlines()
    check(sum(c.startswith("makeblastdb ") for c in calls) == 3 and all("-in - -dbtype nucl -out db -title" in c for c in calls if c.startswith("makeblastdb")),
          "makeblastdb: once per genome, the FASTA file through the standard input")
    bl = [c for c in calls if c.startswith("blastn -task")]
    check(len(bl) == 3 and all("-task megablast" in c and "-evalue 1e-05" in c and "-dust yes" in c and "-num_threads 2" in c and
                               "-max_hsps 200" in c and "-db db" in c for c in bl), "blastn: once per genome, default options")
    os.remove(LOG)
    rc_, o, e = run([mumsyn, "blast", "-o", multi, "--query", qf, "--genomes", "B", "--task", "dc-megablast", "--evalue", "1e-20",
                     "--min-identity", "50", "--no-dust", "--max-hsps", "7", "--word-size", "16", "-t", "3", "--json"])
    S2 = json.loads(o) if rc_ == 0 else {}
    calls = open(LOG).read().splitlines()
    check(rc_ == 0 and S2.get("genomes") == ["B"] and S2.get("name") == "cand_2" and S2.get("databases_made") == [] and
          not any(c.startswith("makeblastdb") for c in calls), "--genomes B: one genome; the database of B used again; RUN/blast/cand_2; --json")
    check(any(all(k in c for k in ("-task dc-megablast", "-evalue 1e-20", "-perc_identity 50", "-dust no", "-max_hsps 7", "-word_size 16",
                                   "-num_threads 3")) for c in calls), "options passed to blastn (task, E-value, identity, dust, HSPs, word size, threads)")
    rc_, o, e = run([mumsyn, "blast", "-o", multi, "--query", qf, "--genomes", "B", "--min-identity", "99", "--dest", os.path.join(W, "bl99")])
    J2 = json.load(open(os.path.join(W, "bl99", "hits.json")))
    check(rc_ == 0 and all(lc["identity"] >= 99 for lc in J2["loci"]) and not any(lc["genome"] == "B" and J2["queries"][lc["q"]]["name"] == "q_inv"
                                                                                  for lc in J2["loci"]), "--min-identity 99: the 96% hits in B left out; --dest")
# the database made again when the genome file changes
fa2 = os.path.join(W, "Bcopy.fa.gz")
with open(FA["B"], "rb") as fi, gzip.open(fa2, "wb") as fo:
    fo.write(fi.read().replace(b"\n", b"\r\n"))
rc_, o, e = run([mumsyn, "blast", "-o", imp, "--query", qf, "--genome", "A=" + FA["A"], "--genome", "B=" + fa2, "--json"])
S3 = json.loads(o) if rc_ == 0 else {}
J3 = json.load(open(os.path.join(imp, "blast", "cand", "hits.json"))) if rc_ == 0 else {"loci": [], "queries": []}
check(rc_ == 0 and S3.get("databases_made") == ["A", "C", "B"] and any(lc["genome"] == "B" for lc in J3["loci"]),
      "imported result, --genome NAME=FASTA (a gzip file with CR LF lines): databases made, B searched")
os.utime(fa2, (time.time() + 5, time.time() + 5))
rc_, o, e = run([mumsyn, "blast", "-o", imp, "--query", qf, "--genome", "A=" + FA["A"], "--genome", "B=" + fa2, "--json"])
S4 = json.loads(o) if rc_ == 0 else {}
check(rc_ == 0 and S4.get("databases_made") == ["B"], "a genome file changed: its database made again, the others used again")
rc_, o, e = run([mumsyn, "blast", "-o", imp, "--query", qf])
check(rc_ == 1 and "no FASTA file for A, B" in e, "imported result without FASTA files: asked for")
rc_, o, e = run([mumsyn, "blast", "-o", imp, "--query", qf, "--genomes", "C", "--dest", os.path.join(W, "onlyC")])
check(rc_ == 0 and json.load(open(os.path.join(W, "onlyC", "summary.json")))["genomes"] == ["C"], "--genomes C: only the genome with its FASTA file")
for args, msg, what in ((["--genomes", "Z"], "--genomes: no genome Z", "unknown genome"),
                        (["--query", os.path.join(W, "none.fa")], "--query:", "missing query file")):
    rc_, o, e = run([mumsyn, "blast", "-o", multi, "--query", qf] + args)
    check(rc_ == 1 and msg in e, "error: %s (%s)" % (what, e.strip()[-80:]))
prot = os.path.join(W, "prot.fa")
with open(prot, "w") as f:
    f.write(">p1\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ\n")
rc_, o, e = run([mumsyn, "blast", "-o", multi, "--query", prot])
check(rc_ == 1 and "p1: looks like a protein" in e, "a protein query refused")
rc_, o, e = run([mumsyn, "blast", "-o", multi, "--query", qf], env=dict(ENV, PATH="/usr/bin:/bin"))
check(rc_ == 1 and "not found" in e and "apt install ncbi-blast+" in e and "brew install blast" in e,
      "no BLAST+: how to install it (%s)" % e.strip()[-60:])
if not REAL:
    rc_, o, e = run([mumsyn, "blast", "-o", multi, "--query", qf, "--dest", os.path.join(W, "fail")], env=dict(ENV, BLAST_STUB_FAIL="1"))
    check(rc_ == 1 and "blastn failed for A: BLAST engine error" in e, "blastn failing: its message")
    p = subprocess.Popen([mumsyn, "blast", "-o", multi, "--query", "-", "--genomes", "C", "--json", "--dest", os.path.join(W, "stdin")],
                         stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=ENV, universal_newlines=True)
    o, e = p.communicate(A["Chr5"][1000:1600])
    check(p.returncode == 0 and json.loads(o)["loci"] >= 1, "--query - : a bare sequence from the standard input")

# ---------------------------------------------------------------- the interface: functions
loader = importlib.machinery.SourceFileLoader("G", os.path.join(B, "mumsyn-gui"))
GU = importlib.util.module_from_spec(importlib.util.spec_from_loader("G", loader))
loader.exec_module(GU)
BT = M.blast_tools(path=ENV["PATH"])


class Env(object):
    tools = {"mumsyn": mumsyn}
    ext = {"blastn": BT["blastn"], "makeblastdb": BT["makeblastdb"]}
    cpus = 2


class AppStub(object):
    pass


app = AppStub()
app.env = Env()
app.seqs = GU.SeqIndex(os.path.join(W, "state_bl"))
app.synteny = GU.Synteny(app)
BL = GU.Blast(app)
os.environ.update(PATH=ENV["PATH"], BLAST_STUB_LOG=LOG)
JM = {"id": "m1", "key": "k1", "kind": "multi", "status": "done", "outdir": multi, "name": "multi", "title": "A B C",
      "steps": [], "inputs": []}
JP = {"id": "p1", "key": "k2", "kind": "pair", "status": "done", "outdir": pair, "name": "A_vs_C", "title": "A vs C",
      "steps": [{"argv": [nucmer, "-t", "2", "-p", pre, FA["A"], FA["C"]], "label": "比对（nucmer）"}], "inputs": []}
JI = {"id": "i1", "key": "k3", "kind": "import", "status": "done", "outdir": imp, "name": "imp", "title": "import",
      "steps": [], "inputs": []}


def wait(j, t=300):
    t0 = time.time()
    while BL.status(j)["running"] and time.time() - t0 < t:
        time.sleep(0.05)
    return BL.status(j)


info = BL.info()
check(info["blastn"] and info["version"] and info["install"], "interface: BLAST+ found, its version (%s)" % info["version"])
st = BL.start(JM, {"text": ">x1\n" + A["Chr1"][105000:106000] + "\n", "file": qf, "name": "web 1", "task": "megablast"})
check(st["running"] and st["queries"] == 7 and st["rel"] == "blast/web_1", "interface: the search runs in the background (text and file: 7 queries) -> blast/web_1")
st = wait(JM)
r = st["result"] or {}
check(st["error"] is None and r.get("queries") == 7 and r.get("rel") == "blast/web_1" and r.get("genomes") == ["A", "B", "C"] and
      os.path.isfile(os.path.join(multi, "blast", "web_1", "hits.json")), "interface: done, the summary")
check([x["name"] for x in st["searches"]][:1] == ["web_1"] and {"cand", "web_1"} <= set(x["name"] for x in st["searches"]),
      "interface: the searches of this result, the last one first")
for body, msg, what in (({"text": ">p\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ\n"}, "查询序列有误：p：看起来是蛋白质序列", "a protein, in Chinese"),
                        ({"text": " \n"}, "没有查询序列", "no sequence"),
                        ({"text": "ACGTACGTACGTACGT", "genomes": []}, "请至少选择一个基因组", "no genome"),
                        ({"text": "ACGTACGTACGTACGT", "genomes": ["Z"]}, "没有这个基因组", "unknown genome"),
                        ({"text": "ACGTACGTACGTACGT", "evalue": "x"}, "E 值上限应为数字", "bad E-value"),
                        ({"text": "ACGTACGTACGTACGT", "evalue": 0}, "E 值上限应大于 0", "zero E-value"),
                        ({"text": "ACGTACGTACGTACGT", "min_identity": 101}, "0 到 100", "identity out of range"),
                        ({"text": "ACGTACGTACGTACGT", "max_hits": 0}, "超出范围", "no locus kept"),
                        ({"text": "ACGTACGTACGTACGT", "task": "tblastx"}, "未知的程序", "unknown task"),
                        ({"text": "ACGTACGTACGTACGT", "file": os.path.join(W, "none.fa")}, "找不到序列文件", "missing file")):
    try:
        BL.start(JM, body)
        check(False, "interface error: " + what)
    except ValueError as ex:
        check(msg in str(ex), "interface error: %s (%s)" % (what, ex))
try:
    BL.start(JI, {"text": A["Chr1"][105000:106000]})
    check(False, "interface: imported genomes without FASTA")
except ValueError as ex:
    check("A、B 没有 FASTA 文件" in str(ex), "interface, import: the genomes without FASTA file named (%s)" % ex)
BL.start(JI, {"text": A["Chr1"][105000:106000], "fasta": {"A": FA["A"], "B": FA["B"]}, "name": "imp"})
st = wait(JI)
check(st["error"] is None and st["result"]["genomes"] == ["A", "C", "B"], "interface, import: with the FASTA files chosen on the page")
BL.start(JP, {"text": A["Chr4"][20000:21000], "genomes": ["C"]})
st = wait(JP)
check(st["error"] is None and st["result"]["genomes"] == ["C"] and st["result"]["loci"] >= 1, "interface, pair job: one genome chosen")
if not REAL:
    Env.ext = {"blastn": None, "makeblastdb": BT["makeblastdb"]}
    try:
        BL.start(JM, {"text": "ACGTACGTACGTACGT"})
        check(False, "interface: no blastn")
    except ValueError as ex:
        check("没有找到 BLAST+（blastn）" in str(ex) and "ncbi-blast+" in str(ex), "interface: no BLAST+, how to install it (%s)" % ex)
    Env.ext = {"blastn": BT["blastn"], "makeblastdb": BT["makeblastdb"]}
    os.environ["BLAST_STUB_SLEEP"] = "20"
    BL.start(JM, {"text": A["Chr2"][1000:2000], "name": "slow"})
    for i in range(100):
        if BL.status(JM)["phase"] == "search":
            break
        time.sleep(0.05)
    try:
        BL.start(JM, {"text": "ACGTACGTACGTACGT"})
        check(False, "interface: one search at a time")
    except ValueError as ex:
        check("请等它完成" in str(ex), "interface: one search at a time per result")
    t0 = time.time()
    check(BL.cancel(JM)["ok"], "interface: cancel")
    st = wait(JM, 30)
    check(st["error"] == "已取消" and time.time() - t0 < 10 and not os.path.exists(os.path.join(multi, "blast", "slow")),
          "interface: cancelled, blastn stopped, the folder removed")
    del os.environ["BLAST_STUB_SLEEP"]
    os.environ["BLAST_STUB_FAIL"] = "1"
    BL.start(JM, {"text": A["Chr2"][1000:2000], "name": "bad"})
    st = wait(JM)
    check(st["error"] and st["error"].startswith("blastn 搜索 A 失败") and not os.path.exists(os.path.join(multi, "blast", "bad")),
          "interface: blastn failing, the message (%s)" % st["error"])
    del os.environ["BLAST_STUB_FAIL"]

# ---------------------------------------------------------------- the interface: web server
state = os.path.join(W, "gui_state_bl")
shutil.rmtree(state, ignore_errors=True)
os.makedirs(state)
now = time.time()
json.dump([dict(j, created=now, started=now, ended=now, rc=0, step=len(j["steps"]), error=None,
                log=os.path.join(state, j["id"] + ".log")) for j in (JM, JP, JI)], open(os.path.join(state, "jobs.json"), "w"))
port = 21000 + (os.getpid() + 11) % 20000
srv = subprocess.Popen([os.path.join(B, "mumsyn-gui"), "--no-browser", "--port", str(port), "--token", "TK",
                        "--workdir", os.path.join(W, "gui_work_bl"), "--state-dir", state],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=ENV)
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
    code, info = call("/api/info")
    check(code == 200 and info["ext"].get("blastn") and info["ext"].get("makeblastdb"), "web: /api/info lists blastn and makeblastdb")
    code, st = call("/api/jobs/m1/blast")
    check(code == 200 and not st["running"] and len(st["searches"]) >= 2 and st["blast"]["version"], "web: GET /api/jobs/ID/blast: earlier searches, BLAST+")
    code, st = call("/api/jobs/m1/blast", {"text": ">w\n" + A["Chr3"][7000:8000], "name": "web"})
    check(code == 200 and st["running"] and st["rel"] == "blast/web", "web: POST /api/jobs/ID/blast starts it")
    for i in range(600):
        code, st = call("/api/jobs/m1/blast")
        if not st["running"]:
            break
        time.sleep(0.1)
    check(st["result"] and st["result"]["loci"] >= 1 and st["searches"][0]["name"] == "web", "web: polled until done")
    with urllib.request.urlopen(base + "/files/m1/k1/blast/web/hits.json", timeout=30) as f:
        d = json.loads(f.read().decode())
    check(d["queries"][0]["name"] == "w" and d["loci"][0]["genome"] == "A" and d["hsps"][0]["qseq"], "web: hits.json served with the results of the job")
    code, e = call("/api/jobs/m1/blast", {"text": ">p\nMKTAYIAKQRQISFVKSHFSRQLEE"})
    check(code == 400 and "蛋白质" in e["error"], "web: errors as messages (400)")
    check(call("/api/jobs/m1/blast", {}, token=None)[0] == 403 and call("/api/jobs/zz/blast")[0] == 404 and
          call("/api/jobs/zz/blast_cancel", {})[0] == 404, "web: access token, unknown job")
    check(call("/api/jobs/m1/blast_cancel", {}) == (200, {"ok": False}), "web: cancel when nothing runs")
finally:
    srv.terminate()
    srv.wait(10)

print("%d failure(s)" % fails if fails else "all BLAST checks passed")
sys.exit(1 if fails else 0)
