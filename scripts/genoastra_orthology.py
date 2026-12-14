"""Conservative pre-MSA orthology screen. Coordinates are 1-based inclusive.

A passed interval is conditional on assembly content and search sensitivity.
No competition is resolved by taking a single best-scoring hit.
"""
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
from typing import NamedTuple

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
    name, block = None, bytearray()
    with open(path, "rb") as src:
        zipped = src.read(2) == b"\x1f\x8b"
    with (gzip.open if zipped else open)(path, "rb") as f:
        for s in f:
            if s.startswith(b">"):
                if name is not None:
                    yield name, block
                if not s[1:].strip():
                    raise ValueError("Empty FASTA header")
                name = s[1:].split()[0].decode()
                block = bytearray()
            elif s.strip():
                if name is None:
                    raise ValueError("Missing FASTA header in " + str(path))
                block.extend(s.strip().upper())
    if name is not None:
        yield name, block


def _fingerprints(path):
    digest = {}
    for chrom, seq in fasta(path):
        if not seq or chrom in digest:
            raise ValueError("Duplicate or empty FASTA record %s in %s" % (chrom, path))
        digest[chrom] = hashlib.sha256(seq).digest()
    return digest


def build_db(src, target, spans, dna, db, aligned=None):
    wanted = defaultdict(list)
    for key, p in spans.items():
        if key[1] == target:
            wanted[p.chrom].append((key, p))
    # Alias numeric chromosome names and very long scaffold IDs for BLAST.
    required = _fingerprints(aligned) if aligned is not None else {}
    primary = set(required)
    aliases, seen, bases = {}, set(), 0
    cmd = ["makeblastdb", "-in", "-", "-title", "screen", "-out", db.name,
           "-dbtype", "nucl", "-parse_seqids"]
    with subprocess.Popen(cmd, cwd=str(db.parent), stdin=subprocess.PIPE, stdout=subprocess.DEVNULL) as proc:
        with proc.stdin as out:
            for chrom, seq in fasta(src):
                if chrom in seen or not seq:
                    raise ValueError("Duplicate or empty record in " + str(src) + " " + chrom)
                seen.add(chrom)
                if chrom in required and hashlib.sha256(seq).digest() != required.pop(chrom):
                    raise ValueError("Full FASTA disagrees with aligned record %s in %s" % (chrom, target))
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
    if wanted or required:
        raise ValueError("Missing aligned records in %s: %s" %
                         (target, sorted(set(wanted) | set(required))[:5]))
    return aliases, bases, primary if aligned is not None else seen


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


def qualifying_paths(parts, length, expected=None, coverage=80):
    """Find single HSPs and local chains with sufficient union query coverage.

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
            if 100*hit.qbp >= coverage*length and 100*hit.target_bp >= coverage*(hi-lo+1):
                yield hit
            if not keep or hit.target_bp > keep[-1].target_bp:
                keep.append(hit)
        prior.append(keep)


def assess(matches, length, region, primary_records=None, coverage=80, identity=80):
    chrom, a, b, strand = region
    expected, disjoint = [], defaultdict(list)
    for seq, h in matches:
        u, v = sorted((abs(h.x), abs(h.y)))
        shared = overlap(u, v, a, b) if seq == chrom else 0
        if shared and (h.x < 0) == (strand == "-"):
            expected.append(h)
        # A tandem neighbor may extend slightly into the expected site.
        # Never join across opposite sides of the selected interval.
        if h.ident >= identity and 5*shared <= min(v-u+1, b-a+1):
            disjoint[seq, h.x < 0, seq == chrom and u < a].append(h)
    bounds = (a, b) if strand == "+" else (-b, -a)
    exp = min(qualifying_paths(expected, length, bounds, coverage),
              key=lambda h: (h.pieces, -h.qbp, -h.target_bp), default=None)
    primary, aux, single, best = False, False, False, None
    for (seq, reverse, _), parts in disjoint.items():
        for hit in qualifying_paths(parts, length, coverage=coverage):
            primary |= primary_records is None or seq in primary_records
            aux |= primary_records is not None and seq not in primary_records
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


def _search(target, path, aligned, spans, dna, queries, outdir, threads, coverage, identity):
    with tempfile.TemporaryDirectory(dir=str(outdir)) as td:
        db = Path(td) / "genome"
        aliases, bp, primary = build_db(path, target, spans, dna, db, aligned)
        with (db.parent / "queries.fa").open("wb") as f:
            for i, key in enumerate(queries):
                f.write(f">q{i}\n".encode() + dna[key] + b"\n")
        # Lift BLAST's default subject limit to the number of FASTA records.
        cmd = ["blastn", "-db", db.name, "-query", "queries.fa", *OPTS,
               "-max_target_seqs", str(max(10, len(aliases))),
               "-num_threads", str(threads), "-outfmt", "6 " + FORMAT, "-out", "hits.tsv"]
        subprocess.run(cmd, check=True, cwd=td)
        rows = []

        def emit(index, hits):
            lid, sp = queries[index]
            size = len(dna[lid, sp])
            place = spans[lid, target]
            rows.append(dict(locus=lid, source=sp, target=target, qlen=size,
                             sequence=place.chrom, start=place.lo, end=place.hi, strand=place.strand,
                             **assess(hits, size, place, primary, coverage, identity)))

        # Parse query by query, including empty groups. Fail on reordered output.
        hits = []
        with (db.parent / "hits.tsv").open() as f:
            for line in f:
                q, seq, n, qa, qb, sa, sb, ident, bits, e = line.split()
                i = int(q[1:])
                if q != "q%d" % i or i < len(rows) or i >= len(queries):
                    raise ValueError("Unexpected BLAST query order for " + target)
                while i > len(rows):
                    emit(len(rows), hits)
                    hits = []
                chrom = aliases[seq[4:] if seq.startswith("lcl|") else seq]
                a, b, x, y = map(int, (qa, qb, sa, sb))
                if a > b:
                    a, b, x, y = b, a, y, x
                if x > y:
                    x, y = -x, -y
                if int(n) != len(dna[queries[i]]) or a < 1 or b > int(n):
                    raise ValueError("BLAST query coordinates disagree for " + target)
                if 5*(b-a+1) >= int(n) and float(ident) >= 70:
                    hits.append((chrom, HSP(a, b, x, y, float(ident), float(bits))))
        while len(rows) < len(queries):
            emit(len(rows), hits)
            hits = []
    return rows, dict(records=len(aliases), bases=bp, extra_records=len(aliases)-len(primary))


def _sample(candidates, ref):
    if not candidates:
        raise ValueError("No candidate intervals")
    names = list(candidates[0][0])
    if ref not in names or len(names) < 2:
        raise ValueError("Invalid reference or incomplete genome set")
    spans, dna, loci = {}, {}, []
    for i, (regions, recs) in enumerate(candidates, 1):
        lid = "locus_%04d" % i
        loci.append(lid)
        if set(regions) != set(names) or len(recs) != len(names) or set(dict(recs)) != set(names):
            raise ValueError("Duplicate or missing species for " + lid)
        for name, seq in recs:
            p = Region(*regions[name][:4])
            if (p.lo < 1 or p.hi < p.lo or p.strand not in ("+", "-") or
                    (name == ref and p.strand != "+") or p.hi-p.lo+1 != len(seq)):
                raise ValueError("Invalid candidate for " + lid + " " + name)
            spans[lid, name] = p
            dna[lid, name] = seq.upper().encode("ascii")
    return loci, names, spans, dna


def screen(candidates, paths, ref, outdir, threads=2, targets=None, aligned_paths=None,
           coverage=80, identity=80):
    """Self, reference -> other and other -> reference. Targets is for tests only."""
    if not (50 <= coverage <= 100 and 70 <= identity <= 100 and threads >= 1):
        raise ValueError("Require 50-100 percent coverage, 70-100 percent identity and positive threads")
    loci, names, spans, dna = _sample(candidates, ref)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    targets = names if targets is None else list(targets)
    if (not targets or len(targets) != len(set(targets)) or
            not set(targets) <= set(names) & set(paths)):
        raise ValueError("Missing or duplicate screen assembly")
    groups = defaultdict(list)
    meta = {}
    for target in targets:
        queries = query_set(loci, names, ref, target)
        batch, meta[target] = _search(target, paths[target], (aligned_paths or {}).get(target),
                                      spans, dna, queries, outdir, threads, coverage, identity)
        for row in batch:
            groups[row["locus"]].append(row)
    summary, rows, calls = [], [], []
    for lid in loci:
        counts = Counter()
        for r in groups[lid]:
            rows.append(r)
            src, tgt = r["source"], r["target"]
            mode = "self" if src == tgt else "forward" if src == ref else "return"
            counts[mode+"_found"] += r["expected"]
            counts["missing"] += 1-r["expected"]
            for key in ("other_primary", "other_unplaced", "other_single", "other_chain_only"):
                counts[key] += r[key]
            counts["expected_chain_only"] += r["expected_hsps"] > 1
        counts["other"] = counts["other_single"] + counts["other_chain_only"]
        status = "competing" if counts["other"] else "unsupported" if counts["missing"] else "supported"
        summary.append(dict(locus=lid, **counts, status=status))
        calls.append(status)
    write_table(outdir / "searches.tsv", rows)
    write_table(outdir / "screen.tsv", summary)
    info = dict(reference=ref, targets=meta, searches=len(rows), complete=set(names)==set(targets),
                loci=len(loci), counts=dict(Counter(calls)), coverage_pct=coverage,
                competing_identity_pct=identity, blastn_options=OPTS,
                blastn=subprocess.check_output(["blastn", "-version"], universal_newlines=True).splitlines()[0])
    (outdir / "screen.json").write_text(json.dumps(info, indent=2) + "\n")
    return calls


def _context_blocks(path, ref, query, reference_first):
    """Read native pair blocks in tree-reference order, with inclusive bounds."""
    if not isinstance(reference_first, bool):
        raise ValueError("Missing block file orientation for %s" % query)
    a, b = (ref, query) if reference_first else (query, ref)
    header = ("#%s_seq\tstart\tend\t%s_seq\tstart\tend\tstrand\talignments\t"
              "aligned_bp\tidentity" % (a, b))
    with open(path, encoding="utf-8") as f:
        if f.readline().rstrip("\r\n") != header:
            raise ValueError("Expected GenoAstra blocks for %s vs %s in %s" % (a, b, path))
        for line_no, line in enumerate(f, 2):
            try:
                x, lo, hi, y, u, v, strand, n, length, identity = line.rstrip("\r\n").split("\t")
                lo, hi, u, v, n, length = map(int, (lo, hi, u, v, n, length))
                if (not x.strip() or not y.strip() or strand not in ("+", "-")
                        or not 1 <= lo <= hi or not 1 <= u <= v or n < 1
                        or length < n or not 0 <= float(identity) <= 100):
                    raise ValueError
            except ValueError as e:
                raise ValueError("Invalid block at %s:%d" % (path, line_no)) from e
            # Swapping sides preserves relative strand. Length always describes
            # aligned bases on the first side of the original pair file.
            if not reference_first:
                x, lo, hi, y, u, v = y, u, v, x, lo, hi
            yield x, lo, hi, y, u, v, strand, length


def context(candidates, ref, files, outdir):
    """Require a single compatible block envelope for both spans in every pair.

    This checks consistency with collinear chains, not individual anchor
    membership. Contigs can have unrelated names or numbering in each genome.
    """
    from bisect import bisect_left, bisect_right
    from pathlib import Path
    import csv

    species = set(files) | {ref}
    if not files or ref in files:
        raise ValueError("Expected one block file per non-reference genome")
    for regions, _ in candidates:
        if set(regions) != species or regions[ref][3] != "+":
            raise ValueError("Block files and candidate genomes or reference disagree")
        for chrom, lo, hi, strand, _ in regions.values():
            if not chrom or not 1 <= lo <= hi or strand not in ("+", "-"):
                raise ValueError("Invalid interval for block check")

    passed = [True] * len(candidates)
    with (Path(outdir) / "block_context.tsv").open("w", encoding="utf-8", newline="") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(("locus", "query", "supported", "covering_blocks", "max_aligned_bp", "reason"))
        for query, (path, ref_first) in files.items():
            # Index only the sampled windows; stream even very large block files.
            groups = {}
            for i, (regions, _) in enumerate(candidates):
                x, a, b, _, _ = regions[ref]
                y, c, d, strand, _ = regions[query]
                groups.setdefault((x, y, strand), []).append((a, b, c, d, i))
            starts = {}
            for key, windows in groups.items():
                windows.sort()
                starts[key] = [p[0] for p in windows]
            counts = [0] * len(candidates)
            lengths = [0] * len(candidates)
            reasons = ["reference_outside_block"] * len(candidates)
            pairs = {key[:2] for key in groups}
            observed = set()
            for x, lo, hi, y, u, v, strand, length in _context_blocks(path, ref, query, ref_first):
                key = x, y, strand
                if (x, y) in pairs:
                    observed.add(key)
                if key not in groups:
                    continue
                begin = bisect_left(starts[key], lo)
                end = bisect_right(starts[key], hi)
                for j in range(begin, end):
                    _, b, c, d, i = groups[key][j]
                    if b > hi:
                        continue
                    if u <= c and d <= v:
                        counts[i] += 1
                        lengths[i] = max(lengths[i], length)
                    else:
                        reasons[i] = "query_outside_block"
            for (x, y, strand), windows in groups.items():
                if (x, y, strand) not in observed:
                    other = "-" if strand == "+" else "+"
                    reason = "strand_mismatch" if (x, y, other) in observed else "no_contig_pair"
                    for _, _, _, _, i in windows:
                        reasons[i] = reason
            for i, count in enumerate(counts):
                passed[i] = passed[i] and count > 0
                w.writerow(("locus_%04d" % (i + 1), query, int(count > 0), count, lengths[i],
                            "covered" if count else reasons[i]))
    return passed


def _flank_chain(parts):
    """Maximum paired bp in a chain of non-overlapping clipped alignments.

    Coordinates of both axes increase. A clipped alignment is indivisible,
    so conflicting or partially overlapping pieces cannot inflate the sum.
    """
    from bisect import bisect_left, bisect_right
    from heapq import heappush, heappop
    if len(parts) < 2:
        return parts[0][-1] if parts else 0
    # Sweep x starts. Only pieces ending strictly before this x can join.
    # Fenwick prefixes store maximum chain weights by the previous y end.
    ends = sorted({p[3] for p in parts})
    best = [0] * (len(ends) + 1)
    pending, result = [], 0
    for x, u, y, v, paired in sorted(parts):
        while pending and pending[0][0] < x:
            _, j, score = heappop(pending)
            while j < len(best):
                best[j] = max(best[j], score)
                j += j & -j
        j, score = bisect_left(ends, y), 0
        while j:
            score = max(score, best[j])
            j -= j & -j
        heappush(pending, (u, bisect_right(ends, v), score + paired))
        result = max(result, score + paired)
    return result


def _flank_counts(candidates, ref, query, path, reference_first, radius):
    """Stream delta in its native order. Reverse query coordinates are negative."""
    from bisect import bisect_left, bisect_right
    from collections import defaultdict
    index = defaultdict(list)
    parts = [([], []) for _ in candidates]
    for i, (regions, _) in enumerate(candidates):
        a, b = regions[ref], regions[query]
        rev = b[3] == "-"
        if not reference_first:
            a, b = b, a
        x, u = a[1:3]
        y, v = (-b[2], -b[1]) if rev else b[1:3]
        # Left/right are always reported in the tree reference orientation.
        left = int(rev and not reference_first)
        dest = index[a[0], b[0], rev]
        dest.append((x - radius, y - radius, i, left))
        dest.append((u + 1, v + 1, i, 1 - left))
    for key, windows in index.items():
        windows.sort()
        index[key] = ([w[0] for w in windows], windows)

    with open(path, encoding="utf-8") as stream:
        stream.readline()
        if stream.readline().strip() != "NUCMER":
            raise ValueError("Flank check requires NUCMER delta: %s" % path)
        seqs = None
        for line in stream:
            if not line.strip():
                continue
            if line.startswith(">"):
                seqs = line[1:].split()[:2]
                continue
            fields = line.split()
            if not seqs or len(seqs) != 2 or len(fields) != 7:
                raise ValueError("Invalid delta alignment in %s" % path)
            x, u, y, v = map(int, fields[:4])
            if x < 1 or u < x or min(y, v) < 1:
                raise ValueError("Invalid delta coordinates in %s" % path)
            rev = y > v
            if rev:
                y, v = -y, -v
            starts, windows = index.get((seqs[0], seqs[1], rev), ((), ()))
            lo = bisect_right(starts, x - radius)
            hi = bisect_right(starts, u)
            active = [(a, b, idx, side) for a, b, idx, side in windows[lo:hi]
                      if b <= v and b + radius > y]
            # Store paired runs from at most one delta record. Each run
            # advances both coordinates by 1, including mismatches, never gaps.
            runs = []
            for gap in stream:
                d = int(gap)
                if not d:
                    break
                n = abs(d) - 1
                if active and n:
                    runs.append((x, y, n))
                x += n + (d > 0)
                y += n + (d < 0)
            else:
                raise ValueError("Truncated delta in %s" % path)
            if u - x < -1 or v - y != u - x:
                raise ValueError("Inconsistent delta endpoints in %s" % path)
            if not active:
                continue
            if x <= u:
                runs.append((x, y, u - x + 1))
            # Clip simultaneously on BOTH axes. A long hit spanning the
            # window may contribute bases outside it, but never the locus.
            for a, b, idx, side in active:
                total = 0
                j = max(0, bisect_left(runs, (a,)) - 1)
                while j < len(runs):
                    px, py, n = runs[j]
                    if px >= a + radius or py >= b + radius:
                        break
                    j += 1
                    start = max(0, a - px, b - py)
                    stop = min(n, a + radius - px, b + radius - py)
                    if start < stop:
                        if not total:
                            xs, ys = px + start, py + start
                        xe, ye = px + stop - 1, py + stop - 1
                        total += stop - start
                if total:
                    parts[idx][side].append((xs, xe, ys, ye, total))
    return [(_flank_chain(left), _flank_chain(right)) for left, right in parts]


def flanks(candidates, ref, files, outdir, flank_bp, radius):
    """Require two-sided local support within the same filtered alignments.

    This is contextual evidence, not independent confirmation of orthology.
    """
    import csv
    from pathlib import Path
    if not 1 <= flank_bp <= radius:
        raise ValueError("Flank threshold must be positive and at most the radius")
    if not candidates or not files or ref in files or any(
            set(regions) != set(files) | {ref} for regions, _ in candidates):
        raise ValueError("Flank check needs a delta file for every query genome")
    keep = [True] * len(candidates)
    with (Path(outdir) / "flanks.tsv").open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["locus", "query", "supported", "left_paired_bp", "right_paired_bp",
                         "required_bp", "radius_bp"])
        for query, (path, first) in files.items():
            counts = _flank_counts(candidates, ref, query, path, first, radius)
            for idx, (left, right) in enumerate(counts):
                ok = min(left, right) >= flank_bp
                writer.writerow(["locus_%04d" % (idx + 1), query, int(ok), left, right,
                                 flank_bp, radius])
                keep[idx] &= ok
    return keep

def validate_options(args, names=None):
    """Validate settings before invoking any external tools."""
    extra = {}
    for value in args.orthology_fasta:
        name, sep, path = value.partition("=")
        if not sep or not name or not path or name in extra or (names is not None and name not in names):
            raise ValueError("--orthology-fasta needs a known, unique NAME=FILE: " + value)
        if not Path(path).is_file():
            raise ValueError("Missing orthology FASTA " + path)
        extra[name] = str(Path(path).resolve())
    if not 1 <= args.orthology_min_loci <= args.loci:
        raise ValueError("--orthology-min-loci must be positive and no greater than --loci")
    if not (50 <= args.orthology_coverage <= 100 and 70 <= args.copy_identity <= 100):
        raise ValueError("Require coverage in [50,100] and copy identity in [70,100] (percent)")
    if not 1 <= args.flank_bp <= args.flank_radius:
        raise ValueError("Require 1 <= --flank-bp <= --flank-radius")
    if args.orthology != "flanked" and (args.flank_bp, args.flank_radius) != (1000, 50000):
        raise ValueError("Flank thresholds require --orthology flanked")
    for exe in ("blastn", "makeblastdb"):
        if not shutil.which(exe):
            raise ValueError("Install NCBI BLAST+ for --orthology (%s missing)" % exe)
    return extra


def select(candidates, ref, paths, args, outdir, deltas, blocks, params, extra):
    """Apply successive exclusion criteria without replacing or renaming sampled loci."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    mode = args.orthology
    ids = ["locus_%04d" % (i+1) for i in range(len(candidates))]
    regions = []
    for lid, (genomes, _) in zip(ids, candidates):
        for sp, (seq, lo, hi, strand, idy) in genomes.items():
            regions.append(dict(locus=lid, species=sp, sequence=seq, start=lo, end=hi,
                                strand=strand, length=hi-lo+1, alignment_identity="%.2f" % idy))
    write_table(outdir / "candidates.tsv", regions)
    sources = dict(paths)
    sources.update(extra)
    states = screen(candidates, sources, ref, outdir, threads=max(1, args.threads),
                    aligned_paths={n: paths[n] for n in extra},
                    coverage=args.orthology_coverage, identity=args.copy_identity)
    block_ok = [None] * len(ids)
    flank_ok = [None] * len(ids)
    if mode in ("synteny", "flanked"):
        block_ok = context(candidates, ref, blocks, outdir)
    if mode == "flanked":
        flank_ok = flanks(candidates, ref, deltas, outdir, args.flank_bp, args.flank_radius)
    decisions, keep = [], []
    for i, lid in enumerate(ids):
        reason = states[i]
        if reason == "supported":
            reason = ("no_block" if block_ok[i] is False else
                      "weak_flanks" if flank_ok[i] is False else "kept")
        if reason == "kept":
            keep.append(i)
        decisions.append(dict(locus=lid, sequence_screen=states[i],
                              block="NA" if block_ok[i] is None else int(block_ok[i]),
                              flanks="NA" if flank_ok[i] is None else int(flank_ok[i]),
                              reason=reason, kept=int(reason == "kept")))
    write_table(outdir / "decisions.tsv", decisions)
    stats = json.loads((outdir / "screen.json").read_text())
    stats.update(mode=mode, minimum_loci=args.orthology_min_loci, retained=len(keep),
                 decisions=dict(Counter(r["reason"] for r in decisions)), blocks=params,
                 flank_bp=args.flank_bp if mode == "flanked" else None,
                 flank_radius=args.flank_radius if mode == "flanked" else None)
    (outdir / "summary.json").write_text(json.dumps(stats, indent=2) + "\n")
    if len(keep) < args.orthology_min_loci:
        raise ValueError("Orthology screen retained %d/%d candidates, below minimum %d. "
                         "Inspect %s or increase --loci." %
                         (len(keep), len(ids), args.orthology_min_loci, outdir / "decisions.tsv"))
    return keep
