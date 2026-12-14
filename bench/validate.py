from pathlib import Path
import json,csv,sys
sys.path.insert(0,str(Path('scripts').resolve()))
import mumsyn as m
d=Path('run/phylo')
def read(f):return list(csv.DictReader((d/f).open(),delimiter='\t'))
info=json.loads((d/'tree.json').read_text())
qc=info['orthology']
r=read('orthology/decisions.tsv')
keep=[s['locus'] for s in r if int(s['kept'])]
print('PLANT',qc['counts'],qc['decisions'],info['alignment'],info['newick'])
print('RETAINED',keep)
assert len(r)==100 and len(keep)==info['loci']==qc['retained'] and qc['complete'] and qc['searches']==3100
assert sorted(s.stem for s in (d/'loci').glob('locus_*.fa') if '.aln.' not in s.name)==keep
assert sorted(s.name[:-7] for s in (d/'loci').glob('locus_*.aln.fa'))==keep
assert {s['locus'] for s in read('loci.tsv')}==set(keep)
pairs=read('orthology/searches.tsv')
assert len(pairs)==3100 and all(int(s['expected']) for s in pairs if s['source']==s['target'])
assert all(int(s['expected']) and not int(s['other_qbp']) for s in pairs if s['locus'] in keep)
assert all(int(s['supported']) for f in ['flanks','block_context'] for s in read('orthology/'+f+'.tsv') if s['locus'] in keep)
for lid in ['locus_0005','locus_0080']:
    hit=next(s for s in pairs if s['locus']==lid and s['source']==s['target']=='Ogla')
    assert lid not in keep and int(hit['other_qbp'])==1000 and float(hit['other_min_identity'])==100.
orig=m.tree_splits('((((((((Osat:0.0005213163,Oruf:0.0005280852)100:0.0010630083,Oniv:0.0017265238)100:0.0011509240,(Obar:0.0011016655,Ogla:0.0003704704)100:0.0017361691)100:0.0009417081,Oglu:0.0030249461)100:0.0054651782,Olon:0.0122625682)100:0.0030748454,Omer:0.0089713565)100:0.0227246935,Opun:0.0308839959)100:0.0405184396,Obra:0.1119645690,Lper:0.1145410535);')
new=m.tree_splits(info['newick'])
assert new[1]==orig[1] and len(new[1])==11
print('PLANT RF',len(orig[0]^new[0]))
assert m._current_tree('run',json.loads(Path('run/mumsyn.json').read_text()))
