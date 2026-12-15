"""Rebuild the 17-track ribbons and heatmap with no genomic FASTAs or delta files.
Run from the extracted bundle root. Requires Python 3.9+ and, for PNG/PDF,
either librsvg2-bin or ReportLab with pdftoppm. Use --svg-only to avoid dependencies.
"""
import csv, json, sys
from pathlib import Path
import plot17 as p

def table(name):
    with Path("results",name+".tsv").open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f,delimiter="\t"))

def main():
    sizes=table("chromosomes")
    lengths={(r["id"],int(r["chromosome"])):int(r["length"]) for r in sizes}
    totals={s:sum(lengths[s,i] for i in p.CHRS) for s in p.IDS}
    raw=table("pairs")
    stats={}
    for a,b in p.PAIRS:
        [r] = [d for d in raw if {d["assembly_a"],d["assembly_b"]}=={a,b}]
        for k,v in r.items():
            if k in ("assembly_a","assembly_b","comparison_group","delta_sha256"):continue
            r[k]=float(v) if k.endswith("_pct") or k=="seconds" else int(v)
        stats[a,b]=r
    shown=table("displayed_blocks")
    for r in shown:
        for k,v in r.items():
            if k in ("assembly_a","assembly_b","strand"):continue
            r[k]=float(v) if k.endswith("_pct") else int(v)
    meta=p.summarize(lengths,totals,stats,shown,[])
    out=Path("figures")
    out.mkdir(exist_ok=True)
    for key in p.COLORS:
        xml,digest=p.ribbons(key,lengths,totals,stats,shown,meta)
        assert meta.setdefault("geometry_sha256",digest)==digest and xml.count("<path ")==len(shown)
        p.publish(out,"Rice17-"+key,xml,"--svg-only" in sys.argv)
    p.publish(out,"Rice17-heatmap",p.heatmap(stats,meta),"--svg-only" in sys.argv)
    assert meta==json.loads(Path("results/summary.json").read_text())
    print("Verified 136 comparisons and",len(shown),"displayed blocks",meta["geometry_sha256"])

if __name__=="__main__":main()
