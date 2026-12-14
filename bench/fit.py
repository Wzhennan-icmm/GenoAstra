"""Refit original aligned loci and record unrooted splits, alignment QC and bootstrap supports."""
from pathlib import Path
import argparse,sys,csv,json,collections
sys.path.insert(0,str(Path("scripts").resolve()))
import mumsyn as m
from prepare import meta
names=list(meta)
base=Path('run/phylo')
rows=list(csv.DictReader((base/'loci.tsv').open(),delimiter='\t'))
loci=list(dict.fromkeys(r['locus'] for r in rows))
assert len(set((r['locus'],r['species']) for r in rows))==len(rows)==len(loci)*len(names)
refs={r['locus']:r for r in rows if r['species']=='Osat'}
for key,rr in __import__('itertools').groupby(sorted(rows,key=lambda r:(r['species'],r['sequence'],int(r['start']))),key=lambda r:(r['species'],r['sequence'])):
    prev=None
    for r in rr:
        if prev:assert int(r['start'])-prev-1>=10000
        prev=int(r['end'])
        assert int(r['length'])==prev-int(r['start'])+1
parts=m.alignment_files(str(base/'loci'),loci)
for lid,block in zip(loci,parts):
    raw=dict(m.read_fasta_str(str(base/'loci'/(lid+'.fa'))))
    assert set(block)==set(raw)==set(names) and len({len(s) for s in block.values()})==1
    assert all(set(s.upper())<=set('ACGT') and block[k].replace('-','').upper()==s.upper() for k,s in raw.items())
blocks=dict(zip(loci,parts))
orig=(base/"species_tree.treefile").read_text().strip()
splits,tips=m.tree_splits(orig)
assert tips==set(names)
parser=argparse.ArgumentParser()
m.add_tree_args(parser)
args=parser.parse_args(['--seed','37','--tree-methods','concat','--outgroup','Lper','--iqtree-model','GTR+G','--bootstrap','1000'])
tools=m.tree_tools(args,names,['concat'])
def report(what,ids,tree=None):
    assert len(set(ids))==len(ids) and set(ids)<=set(loci)
    if len(ids)<2:
        print('TOO_FEW',what,len(ids))
        return
    rec=[(k,''.join(blocks[l][k] for l in ids)) for k in names]
    chroms=collections.Counter(refs[x]['sequence'] for x in ids)
    dest=Path('result',what)
    dest.mkdir(parents=True,exist_ok=False)
    (dest/'kept.txt').write_text('\n'.join(ids)+'\n')
    aln=dest/'concat.fa'
    m.write_fasta(str(aln),rec)
    if tree is None:
        tree=m.run_concat_iqtree(args,tools['iqtree'],str(aln),None,names,str(dest),4)['newick']
    else:
        assert dict((k,v.upper()) for k,v in rec)==dict((k,v.upper()) for k,v in m.read_fasta_str(str(base/'concat.aln.fa')))
    sp,ts=m.tree_splits(tree)
    assert ts==tips
    info=dict(set=what,loci=len(ids),sites=m.alignment_stats(rec),reference_chromosomes=dict(chroms),
              rf_to_unfiltered=len(sp^splits),newick=tree.strip(),reverse_sequences=sum(r['strand']=='-' and r['locus'] in ids for r in rows))
    (dest/'info.json').write_text(json.dumps(info,indent=2)+'\n')
    (dest/'tree.nwk').write_text(tree.strip()+'\n')
    print('TREE',json.dumps(info),flush=True)
if '--screen' not in sys.argv:
    report('strict',loci,orig)
else:
    for variant in ('no_competition','supported'):
        report(variant,Path('screen',variant+'.txt').read_text().split())
