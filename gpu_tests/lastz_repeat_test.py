#!/usr/bin/env python3
"""End-to-end LASTZ seed filter checks with deterministic, synthetic FASTA.

Run python3 gpu_tests/lastz_repeat_test.py [BUILD_DIR] after building nucmer
and mummer-lastz. NUCMER and MUMMER_LASTZ can override the two binaries.
The optional lastz-mt check runs when that binary is in the build directory.
"""
from collections import Counter
import os
from pathlib import Path
import random
import re
import shutil
import subprocess
import sys
import tempfile


def check(condition, message):
    if not condition:
        raise AssertionError(message)
    print("ok  ", message, flush=True)


def executable(directory, name, variable):
    path = Path(os.environ.get(variable) or directory / name)
    if not path.is_file() and variable not in os.environ:
        path = Path(shutil.which(name) or path)
    if not path.is_file() or not os.access(path, os.X_OK):
        raise SystemExit("Missing executable: " + str(path))
    return str(path.resolve())


def write_fasta(path, records):
    with path.open("w") as out:
        for name, seq in records.items():
            out.write(">{}\n{}\n".format(name, seq))


def fixture():
    rng = random.Random(32159)

    def dna(n):
        return "".join(rng.choice("ACGT") for _ in range(n))

    repeated, twice = dna(200), dna(800)
    flank = dna(3600) + repeated + dna(3600)
    ref = {"bridge": flank, "twoA": twice, "twoB": twice, "poly": "A" * 260}
    ref.update(("copy%d" % i, repeated) for i in range(11))
    # An identical entire partition can trigger LASTZ's trivial match path
    # independently of seeding. Use a strictly internal probe instead.
    qry = {"repeat": repeated[20:-20], "whole": repeated,
           "reverse": twice.translate(str.maketrans("ACGT", "TGCA"))[::-1],
           "cross": flank[3300:4100]}
    return ref, qry


def expected(seqs, q, pattern="1111111111", step=1):
    """Independent counts on the forward target. Do not count across breaks."""
    counts = Counter()
    for seq in seqs:
        for end in range(len(pattern), len(seq) + 1):
            word = seq[end-len(pattern):end]
            if end % step == 0 and all(c in "ACGT" for c in word):
                counts["".join(c for c, bit in zip(word, pattern) if bit == "1")] += 1
    values = sorted(counts.values())
    cutoff = values[max(1, int(q * len(values))) - 1] if values else 0
    removed = [n for n in values if n > cutoff]
    return dict(distinct=len(values), cutoff=cutoff, positions=sum(values),
                removed_words=len(removed), removed_positions=sum(removed))


def check_stats(stderr, counts):
    lines = [line for line in stderr.splitlines() if "seed-quantile" in line and "cutoff=" in line]
    if not lines:
        raise AssertionError("No seed filter diagnostics in " + stderr[:2000])
    for line in lines:
        fields = dict(re.findall(r"(\w+)=(\d+)", line))
        if any(fields.get(k) != str(v) for k, v in counts.items()):
            raise AssertionError("Expected %s, got %s" % (counts, line))
    print("ok   oracle", counts, flush=True)


def main(build):
    nucmer = executable(build, "nucmer", "NUCMER")
    lastz = executable(build, "mummer-lastz", "MUMMER_LASTZ")
    env = dict(os.environ, MUMMER_LASTZ=lastz, LC_ALL="C")
    ref, qry = fixture()
    with tempfile.TemporaryDirectory(prefix="genoastra-seeds-") as tmp:
        work = Path(tmp)
        write_fasta(work / "ref.fa", ref)
        write_fasta(work / "qry.fa", qry)

        def run(*args, fail=False):
            p = subprocess.run(args, cwd=work, env=env, stdout=subprocess.PIPE,
                               stderr=subprocess.PIPE, text=True, timeout=90)
            if (p.returncode <= 0 if fail else p.returncode != 0):
                raise AssertionError("Unexpected exit %d: %r\n%s" % (p.returncode, args, p.stderr[:2000]))
            return p

        seed = "--seed=match10"
        inputs = ["ref.fa[multiple]", "qry.fa", "--format=paf", seed]

        def align(mode=None, threads=1, extra=""):
            opts = ["--lastz-repeat", mode] if mode is not None else []
            for suffix in (".paf", ".delta"):
                path = work / ("test" + suffix)
                if path.exists():
                    path.unlink()
            p = run(nucmer, "--aligner", "lastz", "-t", str(threads), *opts,
                    "--engine-opts", (seed + " " + extra).strip(), "-p", "test",
                    "--paf", "test.paf", "ref.fa", "qry.fa")
            return (work / "test.paf").read_text(), (work / "test.delta").read_text(), p.stderr

        base = align()
        check(base[0] and base[0] == run(lastz, *inputs).stdout,
              "default nucmer PAF matches unfiltered LASTZ")
        check(align("off")[:2] == base[:2], "off preserves PAF and delta")
        check("seed-quantile" not in base[2], "default emits no new diagnostic")

        auto = align("auto")
        check_stats(auto[2], expected(ref.values(), 0.9998))
        check(auto[:2] == align("0.9998")[:2], "auto matches explicit q=0.9998")

        counts = expected(ref.values(), 0.95)
        check(counts["cutoff"] == 2, "test quantile keeps two-copy words")
        selected = align("0.95")
        check_stats(selected[2], counts)
        check(selected[:2] == align(extra="--maxwordcount=2")[:2],
              "adaptive cutoff matches the explicit LASTZ limit")
        threaded = align("0.95", threads=3)
        check_stats(threaded[2], counts)
        check(selected[:2] == threaded[:2], "one and three threads agree across target contigs")
        quantile = "--seed-quantile=0.95"
        check(selected[0] == run(lastz, *inputs, quantile).stdout,
              "native and integrated LASTZ agree")
        mt = build / "lastz-mt"
        if mt.is_file():
            check(selected[0] == run(str(mt), "-t", "3", *inputs, quantile).stdout,
                  "lastz-mt uses the entire target index")

        def exact(paf, query, strand="+"):
            n = len(qry[query])
            return {(f[5], int(f[7]), int(f[8])) for f in map(str.split, paf.splitlines())
                    if f[0] == query and f[4] == strand and int(f[9]) == n and int(f[10]) == n}

        print("repeat-only placements before and after filtering:",
              sorted(exact(base[0], "repeat")), sorted(exact(selected[0], "repeat")), flush=True)
        check(len(exact(base[0], "repeat")) == 12 and not exact(selected[0], "repeat"),
              "internal repeat probe loses its 12 exact matches")
        check(len(exact(base[0], "whole")) == 12 and len(exact(selected[0], "whole")) == 1,
              "LASTZ still reports its trivial match to an entire identical partition")
        check(exact(selected[0], "reverse", "-") == {("twoA", 0, 800), ("twoB", 0, 800)},
              "reverse-strand matches at the cutoff are retained")
        check(("bridge", 3300, 4100) in exact(selected[0], "cross"),
              "unique flanks still extend through a suppressed repeat")

        # A spaced seed with a non-unit step tests the actual indexed keys.
        pattern = "1101011011011"
        sequence = ref["bridge"][:260] + "NNNN" + ref["bridge"][17:300].lower() + ref["bridge"][5:201]
        write_fasta(work / "sample.fa", {"sample": sequence})
        sparse = run(lastz, "sample.fa", "qry.fa", "--seed=" + pattern, "--step=3",
                     "--notransition", quantile, "--format=paf")
        check_stats(sparse.stderr, expected([sequence], 0.95, pattern, 3))
        for seq in ("N" * 100, "C" * 100):
            write_fasta(work / "edge.fa", {"edge": seq})
            edge = run(lastz, "edge.fa", "qry.fa", seed, quantile, "--format=paf")
            check_stats(edge.stderr, expected([seq], 0.95))

        for value in ("0", "1", "-1", "nan", "inf", "0.7x"):
            run(nucmer, "--aligner", "lastz", "--lastz-repeat", value,
                "ref.fa", "qry.fa", fail=True)
            run(lastz, *inputs, "--seed-quantile=" + value, fail=True)
        run(lastz, *inputs, quantile, "--maxwordcount=2", fail=True)
        run(lastz, *inputs, quantile, quantile, fail=True)
        run(nucmer, "--aligner", "lastz", "--lastz-repeat", "auto",
            "--engine-opts", "--maxwordcount=2", "ref.fa", "qry.fa", fail=True)
        run(nucmer, "--aligner", "mummer", "--lastz-repeat", "auto", "ref.fa", "qry.fa", fail=True)
        check(True, "invalid quantiles, duplicate filters, conflicting limits and wrong engine rejected")


if __name__ == "__main__":
    main(Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve())
