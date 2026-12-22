#!/usr/bin/env python3
"""Constrained topology tests on the validation matrices, with identical taxa in all fits."""
import csv,re,sys,shutil,subprocess
from pathlib import Path
base=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(base),str(Path('scripts').resolve())]
import mumsyn as ga,fit

# Three resolutions of four units. Groups with >2 taxa remain internally multifurcating.
# The fourth unit specifies the other side of the unrooted split.
tests={
    "gibbon":("gibbon","Hagi,Hmue,Hklo,Hmol,Hpil","Nleu,Nsik,Ncon,Ngab","Hleu,Ssyn","Hsap"),
    "southern_baboons":("papionini","Pcyn","Purs","Pkin","Mmul,Panu,Mleu,Caty,Msph,Late,Pham,Ctor"),
    "northern_baboons":("papionini","Panu","Pham","Pcyn,Purs,Pkin","Mmul,Mleu,Caty,Msph,Late,Ctor"),
    "night_monkey":("platyrrhini","Anan","Cimi,Sbol","Cjac,Lros,Soed","Hsap,Afus,Ahyb,Apal,Pcup,Ccal"),
    "lemurs":("strepsirrhini","Alan,Pcoq","Cmaj,Cmed,Mmur","Eruf,Lcat,Psim,Vrub","Dmad,Ogar")
}
labels={t['code']:t['species'] for t in csv.DictReader(open(base/'panel.tsv'),delimiter='\t')}
exe=shutil.which('iqtree2') or shutil.which('iqtree')
def pack(g):
    s=','.join(labels[t] for t in g.split(','))
    return '('+s+')' if ',' in s else s
def run(test,src,dest):
    wd=dest/test
    wd.mkdir(parents=True)
    g,*units=tests[test]
    seq=src/g/'alignment.fa'
    shutil.copyfile(seq,wd/'input.fa')
    assert {n for n,s in ga.read_fasta_str(seq)}=={labels[t] for u in units for t in u.split(',')}
    args=[exe,'-s','input.fa','-m','GTR+G4','-seed','41399','-nt','4','-redo']
    def execute(prefix,extra):
        cmd=args+['-pre',prefix]+extra
        with open(wd/(prefix+'.txt'),'w') as f:
            print(*cmd,file=f,flush=True)
            subprocess.run(cmd,cwd=wd,stdout=f,stderr=subprocess.STDOUT,check=True)
    cases=[];trees=[];splits=[]
    for i,j,k in [(0,1,2),(0,2,1),(1,2,0)]:
        constraint=f'(({pack(units[i])},{pack(units[j])}),{pack(units[k])},{pack(units[3])});'
        name='pair_'+str(i)+str(j)
        cp=wd/(name+'.constraint')
        cp.write_text(constraint+'\n')
        execute(name,['-g',cp.name])
        tree=(wd/(name+'.treefile')).read_text().strip()
        s,t=ga.tree_splits(tree)
        q,x=ga.tree_splits(constraint)
        assert t==x and q<=s and s not in splits
        cases.append((units[i],units[j],units[k],units[3]))
        trees.append(tree);splits.append(s)
    unconstrained=(src/g/'tree.nwk').read_text().strip()
    u=ga.tree_splits(unconstrained)[0]
    if u not in splits:
        trees.append(unconstrained);cases.append(('unconstrained','NA','NA','NA'));splits.append(u)
    (wd/'candidates.nwk').write_text('\n'.join(trees)+'\n')
    execute('au',['-n','0','-z','candidates.nwk','-zb','10000','-au'])
    lines=(wd/'au.iqtree').read_text().splitlines()
    h=next(i for i,l in enumerate(lines) if 'p-AU' in l and 'logL' in l)
    rows=[]
    for l in lines[h+1:]:
        values=l.split()
        if len(values)<9 or not values[0].isdigit():continue
        i=int(values[0])-1
        assert i==len(rows)
        p=values[-2] if values[-1] in ('+','-') else values[-1]
        rows.append([test,g,i+1,*cases[i],int(u==splits[i]),values[1],values[2],p])
        if len(rows)==len(cases):break
    assert len(rows)==len(cases)
    return rows
if __name__=='__main__':
    src,out=map(Path,sys.argv[1:3]);rows=[]
    for test in tests:rows.extend(run(test,src,out))
    fit.write(out/'tests.tsv','test panel tree pair1 pair2 alternative outside ML_topology logL deltaL p_AU'.split(),rows)
    print((out/'tests.tsv').read_text(),flush=True)
