#!/usr/bin/env python3
"""Stress implicit ancestry assumptions with single remaining copies.

Nucmer and delta-filter must be on PATH. Projections are fixed in advance
so all cases, including difficult ones, enter the same screening step.
"""
import csv
import json
import random
import subprocess
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import genoastra_orthology as ortho
import mumsyn as m

# A duplicated ancestral interval gives A and B. R and O retain A.
# In the loss cases S retains B. The amount of co-duplicated sequence
# is varied independently of divergence inside the central 1 kb.
CASES = {
    "ortholog": (True,True,True),
    "ortholog_rearranged": (True,True,False),
    "loss_isolated": (False,False,False),
    "loss_one_sided": (False,True,False),
    "loss_block": (False,True,True),
}


def run(folder):
    rng = random.Random(384217)
    def seq(n):
        return "".join(rng.choices("ACGT",k=n))
    def diverge(dna,n):
        copy=list(dna)
        for i in rng.sample(range(40,len(dna)-40),n):
            copy[i]=rng.choice("ACGT".replace(copy[i],""))
        return "".join(copy)

    paths={k:folder/(k+".fa") for k in ("R","S","O")}
    genomes={k:[] for k in paths}
    candidates,labels=[],[]
    for rep in range(10):
        for case,(same,left,right) in CASES.items():
            n=len(candidates)+1
            a,c,b=seq(7500),seq(1000),seq(7500)
            # A small matched margin on both sides keeps the prescribed
            # candidate away from noisy endpoints in every condition.
            fragments={"R":(a,c,b),"O":(diverge(a,200),diverge(c,30),diverge(b,200)),
                       "S":(diverge(a,250) if left else seq(7400)+a[-100:],
                            diverge(c,25 if same else 65),
                            diverge(b,250) if right else b[:100]+seq(7400))}
            regions={}
            for sp,(x,y,z) in fragments.items():
                ident=100.*sum(i==j for i,j in zip(y,c))/len(c)
                chrom=sp+str(n)
                genomes[sp].append((chrom,x+y+z))
                regions[sp]=(chrom,7501,8500,"+",ident)
            candidates.append((regions,[(sp,v[1]) for sp,v in fragments.items()]))
            labels.append((case,rep))
    for sp,records in genomes.items():
        m.write_fasta(str(paths[sp]),records)
    blocks, deltas, anchors = {}, {}, {}
    for q in ["S","O"]:
        subprocess.run(["nucmer","--maxmatch","-p",q,"R.fa",q+".fa"],cwd=folder,check=True)
        fd=folder/(q+".filter.delta")
        with fd.open("w") as out:
            subprocess.run(["delta-filter","-1",q+".delta"],cwd=folder,stdout=out,check=True)
        alns=m.parse_delta(fd)
        for i in range(1,len(candidates)+1):
            match=[v for v in alns if v.r=="R"+str(i) and v.rs<=7501 and v.re>=8500]
            assert len(match)==1
            v=match[0]
            assert v.q==q+str(i) and v.strand=="+" and v.qs<=7501 and v.qe>=8500
        dest=folder/(q+".blocks.tsv")
        chain = m.build_blocks(alns, 20000, 5000)
        anchors[q] = ortho.chain_support(candidates, "R", q, chain, True)
        m._write_blocks(dest, "R", q, chain)
        blocks[q]=(dest,True)
        deltas[q]=(fd,True)
    args=SimpleNamespace(orthology="flanked",threads=2,orthology_coverage=80,copy_identity=80,
                         flank_bp=1000,flank_radius=50000,orthology_min_loci=1)
    output=folder/"evidence"
    ortho.select(candidates,"R",paths,args,output,deltas,blocks,{}, {})
    def rows(file):
        with (output/file).open() as f:
            return list(csv.DictReader(f,delimiter="\t"))
    flank={x["locus"]:x for x in rows("flanks.tsv") if x["query"]=="S"}
    summary={case:[0]*4 for case in CASES}
    decisions=rows("decisions.tsv")
    assert len(decisions)==len(labels)
    for (case,rep),r in zip(labels,decisions):
        f=flank[r["locus"]]
        good=r["sequence_screen"]=="supported"
        block=good and r["block"]=="1"
        kept=r["kept"]=="1"
        summary[case]=[a+int(b) for a,b in zip(summary[case],(True,good,block,kept))]
        print("CASE",case,rep,r["locus"],int(good),int(block),int(kept),f["left_paired_bp"],f["right_paired_bp"])
    print("LOSS_SUMMARY",json.dumps(summary,sort_keys=True))
    assert summary=={"ortholog":[10,10,10,10],"ortholog_rearranged":[10,10,10,0],
                     "loss_isolated":[10,10,0,0],"loss_one_sided":[10,10,10,0],
                     "loss_block":[10,10,10,10]}
    args.orthology = "auto"
    selected = ortho.select(candidates, "R", paths, args, folder / "auto", deltas, blocks, {}, {},
                            anchors=anchors)
    counts = {case: sum(labels[i][0] == case for i in selected) for case in CASES}
    print("LOSS_AUTO_RETAINED", json.dumps(counts, sort_keys=True))
    assert counts == {case: totals[-1] for case, totals in summary.items()}


if __name__=="__main__":
    with tempfile.TemporaryDirectory() as tmp:
        run(Path(tmp).resolve())
