"""One-time comparison of old flanked and new auto on fixed Oryzeae loci."""
from collections import Counter, defaultdict
from pathlib import Path
import csv, hashlib, json, sys


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, records, fields=None):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields or list(records[0]),
                           delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(records)


def named(idx):
    return "locus_%04d" % idx


def panel(i):
    count = 100 if i == 4 else 650
    return {named(k) for k in range(1, count+1)
            if i == 4 or (i-1)*count//3 < k <= i*count//3}


def select(i):
    path = Path("prior/orthology/candidates.tsv")
    digest = hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
    expected = ("f3070fc4e4414e15275065d65203fa533a4df47dea2854c0aecf4db69dacced4"
                if i == 4 else "492c6b30a8afaf500890604d29249efb1498590014139db405850c21d343ec41")
    assert digest == expected, (path, digest)
    ids = panel(i)
    coords = [r for r in rows(path) if r["locus"] in ids]
    assert len(coords) == len(ids)*11
    write(Path("candidates.tsv"), coords)
    print("FROZEN", digest, i, min(ids), max(ids), len(ids))


def check(i):
    old, new = Path("prior/orthology"), Path("run/orthology")
    ids = panel(i)
    baseline = {r["locus"]:r for r in rows(old/"decisions.tsv") if r["locus"] in ids}
    calls = rows(new/"decisions.tsv")
    assert len(baseline) == len(calls) == len(ids)
    assert {r["locus"] for r in calls} == ids
    def keys(data):
        return Counter(tuple(r[k] for k in ("locus","species","sequence","start","end","strand","length"))
                       for r in data)
    assert keys(rows(Path("candidates.tsv"))) == keys(rows(new/"candidates.tsv"))
    kept = {r["locus"] for r in calls if r["kept"]=="1"}
    assert keys(rows(new/"loci.tsv")) == keys([r for r in rows(new/"candidates.tsv") if r["locus"] in kept])
    results = json.loads((new/"summary.json").read_text())
    assert results["mode"] == "auto" and results["retained"] == len(kept)
    assert results["targets"] == json.loads((old/"summary.json").read_text())["targets"]
    write(new/"baseline.tsv", list(baseline.values()))
    print("SHARD", i, len(ids), "old", Counter(r["reason"] for r in baseline.values()),
          "auto", Counter(r["reason"] for r in calls), "blast", results["blastn"])


def compare(name, parts, count):
    paths = [next(Path("shards/auto-shard-%d" % i).rglob("decisions.tsv")).parent for i in parts]
    out = Path("evidence",name)
    out.mkdir(parents=True,exist_ok=True)
    ids = {named(k) for k in range(1,count+1)}
    def table(stem, n):
        rows_all = [r for p in paths for r in rows(p/(stem+".tsv"))]
        assert Counter(r["locus"] for r in rows_all) == Counter(dict.fromkeys(ids,n)), stem
        write(out/(stem+".tsv"),rows_all)
        return rows_all
    old = {r["locus"]:r for r in table("baseline",1)}
    new = {r["locus"]:r for r in table("decisions",1)}
    table("candidates",11)
    table("block_context",10)
    flanks = table("flanks",10)
    pair = table("calls",10)
    queries = table("searches",31)
    assert len({(r["locus"],r["source"],r["target"]) for r in queries}) == len(queries)
    assert len({(r["locus"],r["query"]) for r in pair}) == len(pair)
    primary, extra, chained, single, forward, adaptive = (set() for _ in range(6))
    for r in queries:
        k = r["locus"]
        if r["other_primary"]=="1": primary.add(k)
        if r["other_unplaced"]=="1": extra.add(k)
        if r["other_chain_only"]=="1": chained.add(k)
        if r["other_single"]=="1": single.add(k)
        if r["other_primary"]=="1" or r["other_unplaced"]=="1":
            if r["source"]=="Osat" and r["target"]!="Osat": forward.add(k)
            if float(r["other_min_identity"])<80: adaptive.add(k)
    risk = primary | extra
    assert risk == chained | single
    changed, affected, dropped, gained = [], set(), set(), set()
    for k in sorted(ids):
        a, b = old[k], new[k]
        if a["reason"]!=b["reason"]: affected.add(k)
        if a["kept"]=="1" and b["kept"]=="0": dropped.add(k)
        if a["kept"]=="0" and b["kept"]=="1": gained.add(k)
        changed.append(dict(locus=k, old_reason=a["reason"], auto_reason=b["reason"],
                            old_kept=a["kept"], auto_kept=b["kept"], copy_flag=int(k in risk),
                            extra_only=int(k in extra-primary), chain_only=int(k in chained-single),
                            nonforward_only=int(k in risk-forward), witness_below_80=int(k in adaptive)))
    write(out/"changes.tsv",changed)
    write(out/"affected.tsv",[r for r in pair if r["locus"] in dropped|gained],list(pair[0]))
    stats = dict(panel=name, loci=count, searches=len(queries), pairs=len(pair),
                 baseline=Counter(r["reason"] for r in old.values()),
                 auto=Counter(r["reason"] for r in new.values()),
                 transitions=Counter(old[k]["reason"]+"->"+new[k]["reason"] for k in ids),
                 changed=len(affected), dropped=sorted(dropped), gained=sorted(gained),
                 dropped_reasons=Counter(new[k]["reason"] for k in dropped),
                 pair_status=Counter(r["status"] for r in pair),
                 copy_flagged=len(risk), primary=len(primary), extra_only=len(extra-primary),
                 chain_only=len(chained-single), nonforward_only=len(risk-forward),
                 witness_below_80=len(adaptive), flagged_among_dropped=len(dropped & risk),
                 new_copy_flags=len({k for k in risk if old[k]["reason"]!="competing"}))
    if count == 100:
        stats["old_57"] = new[named(57)]
        stats["old_57_Obra"] = next(r for r in flanks if r["query"]=="Obra" and r["locus"]==named(57))
    print("RESULT", json.dumps(stats,sort_keys=True))
    (out/"statistics.json").write_text(json.dumps(stats,sort_keys=True,indent=2)+"\n")
    assert stats["baseline"]["kept"] == (178 if count==650 else 31)
    assert not any(new[k]["kept"]=="1" for k in risk)


if __name__ == "__main__":
    if sys.argv[1]=="select": select(int(sys.argv[2]))
    elif sys.argv[1]=="check": check(int(sys.argv[2]))
    elif sys.argv[1]=="compare":
        compare("independent", [1,2,3], 650)
        compare("original", [4], 100)
