#!/usr/bin/env python3
"""Independent whole-assembly BLASTN check of fixed GenoAstra loci.

python3 audit.py run/phylo input screen --ref Osat --threads 4
For parallel jobs, add --target SPECIES to each one, combine the screen/
files, then repeat the command with --merge (no input FASTAs required).
Use uncut chromosome coordinates. Keep unplaced records in the input FASTA.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import tempfile
from typing import NamedTuple

PRIMARY = {str(i) for i in range(1, 13)}
RC = bytes.maketrans(b"ACGTRYKMSWBDHVN", b"TGCAYRMKSWVHDBN")
FORMAT = "qseqid sseqid qlen qstart qend sstart send pident bitscore evalue"
OPTS = ("-task blastn -word_size 11 -dust yes -soft_masking true "
        "-evalue 1e-10 -perc_identity 70 -qcov_hsp_perc 20").split()


class Region(NamedTuple):
    chrom: str
    lo: int
    hi: int
    strand: str


def fasta(path):
    name, block = None, []
    with path.open("rb") as f:
        for s in f:
            if s.startswith(b">"):
                if name is not None:
                    yield name, b"".join(block).upper()
                name = s[1:].split()[0].decode()
                block = []
            elif s.strip():
                if name is None:
                    raise ValueError("Missing FASTA header in " + str(path))
                block.append(s.strip())
    if name is not None:
        yield name, b"".join(block).upper()


def read_sample(phylo, ref):
    table = phylo / "loci.tsv"
    sig = hashlib.sha256(table.read_bytes())
    spans, dna, loci, names = {}, {}, [], []
    with table.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            locus, sp = r["locus"], r["species"]
            a, b = int(r["start"]), int(r["end"])
            if not re.fullmatch(r"locus_\d+", locus) or not re.fullmatch(r"[\w.-]+", sp):
                raise ValueError("Bad locus or genome name")
            if ((locus, sp) in spans or r["strand"] not in ("+", "-") or a < 1 or b < a
                    or int(r["length"]) != b-a+1 or (sp == ref and r["strand"] != "+")):
                raise ValueError("Invalid coordinates at " + locus + " " + sp)
            spans[locus, sp] = Region(r["sequence"], a, b, r["strand"])
            if locus not in loci:
                loci.append(locus)
            if sp not in names:
                names.append(sp)
    if ref not in names or len(names) < 2 or len(spans) != len(loci) * len(names):
        raise ValueError("Incomplete multi-species sample or unknown reference")
    for locus in loci:
        for sp, seq in fasta(phylo / "loci" / (locus + ".fa")):
            key = locus, sp
            p = spans[key]
            if key in dna or len(seq) != p.hi-p.lo+1:
                raise ValueError("Sequence/coordinate mismatch at " + str(key))
            dna[key] = seq
            sig.update((locus + "\t" + sp + "\t").encode() + seq + b"\n")
    if dna.keys() != spans.keys():
        raise ValueError("Incomplete locus FASTAs")
    return loci, names, spans, dna, sig.hexdigest()


def build_db(src, target, spans, dna, db):
    wanted = defaultdict(list)
    for key, p in spans.items():
        if key[1] == target:
            wanted[p.chrom].append((key, p))
    # Alias numeric chromosome names and very long scaffold IDs for BLAST.
    aliases, seen, bases = {}, set(), 0
    cmd = ["makeblastdb", "-in", "-", "-title", target, "-out", str(db),
           "-dbtype", "nucl", "-parse_seqids"]
    with subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.DEVNULL) as proc:
        with proc.stdin as out:
            for chrom, seq in fasta(src):
                if chrom in seen or not seq:
                    raise ValueError("Duplicate or empty record in " + str(src) + " " + chrom)
                seen.add(chrom)
                bases += len(seq)
                for key, p in wanted.pop(chrom, []):
                    frag = seq[p.lo-1:p.hi]
                    if p.strand == "-":
                        frag = frag.translate(RC)[::-1]
                    if frag != dna[key]:
                        raise ValueError("Source FASTA disagrees with " + str(key))
                alias = "ctg_" + str(len(aliases)+1)
                aliases[alias] = chrom
                out.write((">" + alias + "\n").encode())
                for i in range(0, len(seq), 65536):
                    out.write(seq[i:i+65536] + b"\n")
        if proc.wait():
            raise RuntimeError("makeblastdb failed for " + target)
    if wanted:
        raise ValueError("Missing chromosomes for " + target + " " + str(list(wanted)))
    return aliases, bases


class HSP(NamedTuple):
    # Both axes increase in the query direction. Reverse positions are negative.
    a: int
    b: int
    x: int
    y: int
    ident: float
    bits: float


class PathHit(NamedTuple):
    qbp: int
    target_bp: int
    min_id: float
    pieces: int
    start: int
    end: int


def overlap(x, y, lo, hi):
    return max(0, min(y, hi) - max(x, lo) + 1)


def qualifying_paths(parts, length, expected=None):
    """Find single HSPs and local chains with >=80% union query coverage.

    Ends must both advance. Each join allows <=20% gap and <=5% overlap on
    each axis, with gap sizes differing by <=15% of query length. Retain
    non-dominated (query, target) union lengths at each endpoint.
    """
    order = sorted(parts, key=lambda h: (h.x, h.a, h.y, h.b, h.ident))
    width = max((h.y-h.x+1 for h in order), default=0)
    prior = []
    lo, hi = expected if expected else (1, 0)
    for i, h in enumerate(order):
        base = PathHit(h.b-h.a+1, overlap(h.x, h.y, lo, hi), h.ident, 1, h.x, h.y)
        candidates = [base]
        for j in range(i-1, -1, -1):
            g = order[j]
            if h.x-g.x > width + length//5:
                break
            if not (h.a > g.a and h.b > g.b and h.x > g.x and h.y > g.y):
                continue
            dq, ds = h.a-g.b-1, h.x-g.y-1
            if (20*min(dq, ds) < -length or 5*max(dq, ds) > length
                    or 20*abs(dq-ds) > 3*length):
                continue
            for prev in prior[j]:
                candidates.append(PathHit(
                    prev.qbp + h.b-max(h.a, g.b+1)+1,
                    prev.target_bp + overlap(max(h.x, g.y+1), h.y, lo, hi),
                    min(prev.min_id, h.ident), prev.pieces+1, prev.start, h.y))
        keep = []
        for hit in sorted(candidates, key=lambda r: (-r.qbp, -r.target_bp, r.pieces, -r.min_id)):
            if 5*hit.qbp >= 4*length and 5*hit.target_bp >= 4*(hi-lo+1):
                yield hit
            if not keep or hit.target_bp > keep[-1].target_bp:
                keep.append(hit)
        prior.append(keep)


def assess(matches, length, region):
    chrom, a, b, strand = region
    expected, disjoint = [], defaultdict(list)
    for seq, h in matches:
        u, v = sorted((abs(h.x), abs(h.y)))
        if seq == chrom and overlap(u, v, a, b):
            if (h.x < 0) == (strand == "-"):
                expected.append(h)
        elif h.ident >= 80:
            # Never bridge the selected interval with two flanking segments.
            disjoint[seq, h.x < 0, seq == chrom and v < a].append(h)
    bounds = (a, b) if strand == "+" else (-b, -a)
    exp = min(qualifying_paths(expected, length, bounds),
              key=lambda h: (h.pieces, -h.qbp, -h.target_bp), default=None)
    primary, aux, single, best = False, False, False, None
    for (seq, reverse, _), parts in disjoint.items():
        for hit in qualifying_paths(parts, length):
            primary |= seq in PRIMARY
            aux |= seq not in PRIMARY
            single |= hit.pieces == 1
            x, y = sorted((abs(hit.start), abs(hit.end)))
            location = f"{seq}:{x}-{y}({'-' if reverse else '+'})"
            # Show one witness per query. Do not claim a genomic copy count.
            key = (hit.pieces, -hit.qbp, -hit.min_id, location)
            if best is None or key < best[0]:
                best = key, hit, location
    return {
        "expected": int(exp is not None), "expected_hsps": exp.pieces if exp else 0,
        "expected_qbp": exp.qbp if exp else 0, "expected_target_bp": exp.target_bp if exp else 0,
        "other_primary": int(primary), "other_unplaced": int(aux),
        "other_single": int(single), "other_chain_only": int(bool(best) and not single),
        "other_location": best[2] if best else ".", "other_hsps": best[1].pieces if best else 0,
        "other_qbp": best[1].qbp if best else 0, "other_min_identity": best[1].min_id if best else ".",
    }


def query_set(loci, names, ref, target):
    return [(lid, sp) for lid in loci for sp in names if sp == target or ref in (sp, target)]


def write_table(path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def run_target(args, sample, target):
    loci, names, spans, dna, sig = sample
    out, ref = args.screen, args.ref
    queries = query_set(loci, names, ref, target)
    print(f"Searching {target} ({len(queries)} queries)", flush=True)
    with tempfile.TemporaryDirectory(dir=out) as td:
        db, fa, raw = (Path(td) / f for f in ("genome", "queries.fa", "blast.tsv"))
        aliases, bp = build_db(args.input / (target + ".fa"), target, spans, dna, db)
        with fa.open("wb") as f:
            for i, key in enumerate(queries):
                f.write(f">q{i}\n".encode() + dna[key] + b"\n")
        subprocess.run(["blastn", "-db", str(db), "-query", str(fa), *OPTS,
                        "-max_target_seqs", str(max(10, len(aliases))),
                        "-num_threads", str(args.threads), "-outfmt", "6 " + FORMAT,
                        "-out", str(raw)], check=True)
        hits = defaultdict(list)
        with raw.open() as f, gzip.open(out / (target+".hsps.tsv.gz"), "wt", compresslevel=2) as h:
            print("locus\tsource\tsequence\tqlen\tqstart\tqend\tsstart\tsend\tidentity\tbits\tevalue", file=h)
            for line in f:
                q, seq, n, qa, qb, sa, sb, ident, bits, e = line.split()
                key = queries[int(q[1:])]
                chrom = aliases[seq.removeprefix("lcl|")]
                print(*key, chrom, n, qa, qb, sa, sb, ident, bits, e, sep="\t", file=h)
                a, b, x, y = map(int, (qa, qb, sa, sb))
                if a > b:
                    a, b, x, y = b, a, y, x
                if x > y:
                    x, y = -x, -y
                if int(n) != len(dna[key]) or a < 1 or b > int(n):
                    raise ValueError("BLAST query coordinates disagree with " + str(key))
                if 5*(b-a+1) >= int(n) and float(ident) >= 70:
                    hits[key].append((chrom, HSP(a, b, x, y, float(ident), float(bits))))
    rows = []
    for lid, sp in queries:
        key = lid, sp
        rows.append(dict(locus=lid, source=sp, target=target, qlen=len(dna[key]),
                         **assess(hits[key], len(dna[key]), spans[lid, target])))
    part = out / (target + ".searches.tsv")
    write_table(part, rows)
    meta = dict(target=target, reference=ref, sample_sha256=sig, assembly_bp=bp, queries=len(rows),
                records=len(aliases), primary_present=sorted(PRIMARY & set(aliases.values())),
                blastn=subprocess.check_output(["blastn", "-version"], text=True).splitlines()[0],
                search_sha256=hashlib.sha256(part.read_bytes()).hexdigest())
    (out / (target + ".json")).write_text(json.dumps(meta, indent=2) + "\n")
    print("Completed", target, bp, "bp", flush=True)


def merge(args, sample):
    loci, names, spans, dna, sig = sample
    ref, out = args.ref, args.screen
    groups, totals, rows = defaultdict(list), Counter(), []
    for target in names:
        meta = json.loads((out / (target + ".json")).read_text())
        part = out / (target + ".searches.tsv")
        if (meta["sample_sha256"] != sig or meta["reference"] != ref or meta["target"] != target
                or meta["search_sha256"] != hashlib.sha256(part.read_bytes()).hexdigest()):
            raise ValueError("Mismatched screen output for " + target)
        with part.open() as f:
            records = list(csv.DictReader(f, delimiter="\t"))
        observed = [(r["locus"], r["source"], r["target"]) for r in records]
        if observed != [(*k, target) for k in query_set(loci, names, ref, target)]:
            raise ValueError("Missing or reordered searches for " + target)
        for r in records:
            groups[r["locus"]].append(r)
    summary = []
    for lid in loci:
        counts = Counter()
        for r in groups[lid]:
            rows.append(r)
            src, tgt = r["source"], r["target"]
            mode = "self" if src == tgt else "forward" if src == ref else "return"
            counts[mode+"_found"] += int(r["expected"])
            counts["missing"] += 1-int(r["expected"])
            for key in ("other_primary", "other_unplaced", "other_single", "other_chain_only"):
                counts[key] += int(r[key])
            counts["expected_chain_only"] += int(r["expected_hsps"]) > 1
        counts["other"] = counts["other_single"] + counts["other_chain_only"]
        status = "competing" if counts["other"] else "unsupported" if counts["missing"] else "supported"
        summary.append(dict(locus=lid, **counts, status=status))
        totals.update(counts)
    write_table(out / "screen.tsv", summary)
    write_table(out / "searches.tsv", rows)
    for name, accepted in (("supported", {"supported"}), ("no_competition", {"supported", "unsupported"})):
        ids = [r["locus"] for r in summary if r["status"] in accepted]
        (out / (name + ".txt")).write_text("".join(lid + "\n" for lid in ids))
    info = dict(species=names, reference=ref, loci=len(loci), searches=len(rows),
                expected_by_mode=dict(self=len(dna), forward=len(dna)-len(loci), return_=len(dna)-len(loci)),
                search_counts=dict(totals), locus_counts={k: sum(r["status"] == k for r in summary)
                    for k in ("competing", "unsupported", "supported")},
                loci_missing_any=sum(bool(r["missing"]) for r in summary),
                loci_flagged_single=sum(bool(r["other_single"]) for r in summary),
                loci_flagged_only_by_chains=sum(bool(r["other"]) and not r["other_single"] for r in summary),
                sample_sha256=sig)
    print("SCREEN_SUMMARY", json.dumps(info))
    (out / "summary.json").write_text(json.dumps(info, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("phylo", type=Path)
    p.add_argument("input", type=Path)
    p.add_argument("screen", type=Path)
    p.add_argument("--ref", required=True)
    p.add_argument("--threads", type=int, default=4)
    tasks = p.add_mutually_exclusive_group()
    tasks.add_argument("--target")
    tasks.add_argument("--merge", action="store_true")
    args = p.parse_args()
    sample = read_sample(args.phylo, args.ref)
    if args.target and args.target not in sample[1]:
        p.error("Unknown target " + args.target)
    args.screen.mkdir(parents=True, exist_ok=True)
    if not args.merge:
        for sp in ([args.target] if args.target else sample[1]):
            run_target(args, sample, sp)
    if not args.target:
        merge(args, sample)
