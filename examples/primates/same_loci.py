#!/usr/bin/env python3
"""Fit ML to the exact complete-case loci used by BPP for each group."""
from pathlib import Path
import sys,hashlib,shutil,subprocess,csv
import fit
sys.path.insert(0,str(Path('scripts').resolve()))
import mumsyn as ga
fit.ga=ga
import coalescent as co
base=Path(__file__).parent
data,out=map(Path,sys.argv[1:3])
meta={t['code']:t['species'] for t in csv.DictReader(open(base/'panel.tsv'),delimiter='\t')}
reference=ga.parse_newick((base/'reference.nwk').read_text().strip())
def go(group):
    src=data/group/'loci.phy'
    tips=co.PARAMS[group][0].split()
    db={t:[] for t in tips}
    it=iter(l for l in src.read_text().splitlines() if l.strip())
    loci=0
    for header in it:
        n,bp=map(int,header.split())
        assert n==len(tips)
        seen=set()
        for _ in range(n):
            label,seq=next(it).split()
            code=label.split('^')[-1]
            assert code not in seen and code in db and len(seq)==bp and set(seq)<=set('ACGT')
            seen.add(code)
            db[code].append(seq)
        loci+=1
    assert loci==co.PARAMS[group][1]
    d=out/group;d.mkdir(parents=True)
    ga.write_fasta(d/'alignment.fa',[(t,''.join(s)) for t,s in db.items()])
    class Options:
        timeout=1500
        nj_only=False
    tree=fit.run_ml(d,Options(),True)
    if not tree:raise RuntimeError((d/'execution.log').read_text()[-700:])
    r=fit.prune(reference,{meta[t] for t in tips})+';'
    for t in tips:r=r.replace(meta[t],t)
    splits,leaves,support=fit.split_info(tree)
    hist,old=ga.tree_splits(r)
    assert leaves==old==set(tips)
    (d/'tree.nwk').write_text(tree+'\n')
    (d/'reference_pruned.nwk').write_text(r+'\n')
    print(group,tree,flush=True)
    return [group,loci,sum(len(x) for x in db[tips[0]]),len(splits^hist),hashlib.sha256(src.read_bytes()).hexdigest()]
out.mkdir(parents=True,exist_ok=False)
from concurrent.futures import ThreadPoolExecutor
with ThreadPoolExecutor(max_workers=2) as workers:
    rows=list(workers.map(go,co.PARAMS))
fit.write(out/'summary.tsv','group loci bp RF_historical loci_phy_sha256'.split(),rows)
print((out/'summary.tsv').read_text())
