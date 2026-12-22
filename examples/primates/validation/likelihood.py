#!/usr/bin/env python3
"""Fit ML, with GTR+G4 and 1,000 UFBoot replicates. Fail closed on any error."""
from pathlib import Path
import csv,sys,subprocess,shutil,json
base=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(base),str(Path('scripts').resolve())]
import mumsyn as ga,fit
fit.ga=ga
group=sys.argv[1]
folder=Path(sys.argv[2])
panel={r['code']:r['species'] for r in csv.DictReader(open(base/'panel.tsv'),delimiter='\t')}
db=dict(ga.read_fasta_str(folder/'alignment.fa'))
# Ensure BPP observes the same columns and nonmissing sample sequences.
it=iter(x for x in open(folder/'loci.phy') if x.strip())
end=nloc=0
for header in it:
    n,length=map(int,header.split())
    observed={}
    for _ in range(n):
        tag,seq=next(it).split()
        t=panel[tag.split('^')[-1]]
        assert t in db and t not in observed and len(seq)==length
        observed[t]=seq
    for name,seq in db.items():
        assert seq[end:end+length]==observed.get(name,'-'*length)
    end+=length
    nloc+=1
assert all(len(s)==end for s in db.values())
print('VERIFY',group,len(db),nloc,end,flush=True)
exe=shutil.which('iqtree2') or shutil.which('iqtree')
assert exe
opts=[exe,'-s','alignment.fa','-m','GTR+G4','-bb','1000','-seed','41399','-nt','4','-pre','ml','-redo']
with open(folder/'execution.log','w') as log:
    print(' '.join(opts),file=log,flush=True)
    subprocess.run(opts,cwd=folder,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=4600)
tree=(folder/'ml.treefile').read_text().strip()
s,t,u=fit.split_info(tree)
assert t==set(db) and len(s)==len(t)-3 and set(s)==set(u)
(folder/'tree.nwk').write_text(tree+'\n')
summary=dict(group=group,tips=len(t),loci=nloc,sites=end,splits=len(s),strong=sum(float(x)>=95 for x in u.values()))
for label,path in [('previous',base/'results/current/all/tree.nwk'),('archive',base/'results/archive/all/tree.nwk'),('legacy',base/'reference.nwk')]:
    sub=fit.prune(ga.parse_newick(path.read_text().strip()),t)+';'
    q,names=ga.tree_splits(sub)
    assert names==t
    summary['RF_'+label]=len(q^s)
(folder/'ml.json').write_text(json.dumps(summary,indent=2)+'\n')
ga.draw_tree(str(folder/'tree.svg'),ga.parse_newick(tree),f'{group.capitalize()} | {len(db)} taxa, {nloc} held-out loci',
             'IQ-TREE GTR+G4 | 1,000 ultrafast bootstraps | unrooted, arbitrary display node',kind='cladogram')
print('SUMMARY',json.dumps(summary))
print('TREE',tree)
