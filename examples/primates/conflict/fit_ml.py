#!/usr/bin/env python3
"""Unconstrained concatenation estimates for the newly sampled taxa."""
import sys,shutil,subprocess
from pathlib import Path
from conflict_trees import parse,splits,fasta
folder=Path(sys.argv[1])
exe=shutil.which('iqtree2') or shutil.which('iqtree')
cmd=[exe,'-s','alignment.fa','-m','GTR+G4','-bb','1000','-seed','41399','-nt','4','-pre','ml','-redo']
with open(folder/'fit.log','w') as log:
    subprocess.run(cmd,cwd=folder,stdout=log,stderr=subprocess.STDOUT,check=True)
tree=(folder/'ml.treefile').read_text().strip()
t=parse(tree);assert t.leaves()==set(fasta(folder/'alignment.fa'))
assert len(splits(t))==len(t.leaves())-3
(folder/'tree.nwk').write_text(tree+'\n')
print('TREE',folder,tree,flush=True)
