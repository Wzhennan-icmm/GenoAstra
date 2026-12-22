#!/usr/bin/env python3
"""Recover the previous four group ML alignments on the BPP loci, changing labels only."""
from pathlib import Path
import sys,zipfile,csv,re
base=Path(__file__).resolve().parents[1]
meta={a['code']:a['species'] for a in csv.DictReader(open(base/'panel.tsv'),delimiter='\t')}
zipf=zipfile.ZipFile(base/'results/Primate55.zip')
for g in ('gibbon','papionini','platyrrhini','strepsirrhini'):
    out=Path(sys.argv[1])/g
    out.mkdir(parents=True)
    root='current/same_loci/'+g
    tree=(base/'results'/root/'tree.nwk').read_text()
    al=zipf.read('Primate55/'+root+'/alignment.fa').decode()
    for t,name in meta.items():
        tree=re.sub(r'(?<=[,(])'+t+r'(?=:)',name,tree)
        al=al.replace('>'+t+'\n','>'+name+'\n')
    (out/'tree.nwk').write_text(tree)
    (out/'alignment.fa').write_text(al)
