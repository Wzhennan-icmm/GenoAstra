#!/usr/bin/env python3
"""Check actual lastz-mt FASTA partitions without running an alignment."""
import argparse
from pathlib import Path
import random
import shutil
import subprocess
import tempfile


def optimum(lengths, count):
    """Independent DP oracle over all possible final cuts."""
    prefix = [0]
    for n in lengths:
        prefix.append(prefix[-1] + n)
    best = prefix[:]
    for k in range(2, count + 1):
        best = [0] * k + [
            min(max(best[j], prefix[i] - prefix[j]) for j in range(k - 1, i))
            for i in range(k, len(prefix))
        ]
    return best[-1]


def records(path):
    result = []
    for record in path.read_text().split(">")[1:]:
        name, *seq = record.splitlines()
        result.append((name, "".join(seq)))
    return result


def check(binary, lengths, threads, jobs=1, split_target=False, both_strands=False):
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        target = work / "ref.fa"
        query = work / "query.fa"
        # Seven equal records expose the old 1,1,1,4 tail at four groups.
        target.write_text("".join(">r%d\n%s\n" % (i, "A" * 80) for i in range(7)))
        query.write_text("".join(">q%d\n%s\n" % (i, "ACGT"[i % 4] * n)
                                 for i, n in enumerate(lengths)))
        # Inspect the scheduler's real temporary files; true simulates no hits.
        cmd = [str(binary), "--lastz", shutil.which("true"), "--keep-tmp",
               "--tmpdir", str(work), "--mt-jobs", str(jobs), "-t", str(threads),
               str(target) + "[multiple]", str(query), "--format=paf"]
        if not split_target:
            cmd += ["--seed-quantile=0.9998", "--step=20"]
        if not both_strands:
            cmd.append("--strand=plus")
        subprocess.run(cmd, cwd=work, check=True, timeout=30)
        directory, = work.glob("lastz-mt.*")
        if split_target:
            # Preserve LASTZ target boundaries, even when they are imbalanced.
            assert [len(records(directory / ("T%d.fa" % i))) for i in range(4)] == [1, 1, 1, 4]
            count = 4
        else:
            assert not list(directory.glob("T*.fa"))
            count = (threads * jobs + 1) // 2 if both_strands else threads * jobs
        count = min(count, len(lengths))
        assert len(list(directory.glob("Q*.fa"))) == count
        chunks = [records(directory / ("Q%d.fa" % i)) for i in range(count)]
        assert all(chunks) and sum(chunks, []) == records(query)
        actual = max(sum(len(seq) for _, seq in chunk) for chunk in chunks)
        assert actual == optimum(lengths, count), (lengths, count, actual)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", nargs="?", type=Path, default=Path.cwd())
    binary = parser.parse_args().build.resolve() / "lastz-mt"
    check(binary, [80] * 7, 4, jobs=4, split_target=True)
    check(binary, [80] * 23, 8, jobs=3, both_strands=True)
    check(binary, [1000, 1, 1, 1, 1, 1], 5)
    check(binary, [11, 77], 4)
    check(binary, [123], 3)
    rng = random.Random(8891)
    for k in range(2, 8):
        check(binary, [rng.randint(10, 250) for _ in range(17)], k)
    print("ok   LASTZ query partitions are ordered, nonempty and minimax")


if __name__ == "__main__":
    main()
