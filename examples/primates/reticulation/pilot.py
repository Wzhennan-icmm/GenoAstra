from pathlib import Path
import zipfile,sys,csv,itertools
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'conflict'))
import conflict_trees as ct
from design import panel,seed_tree
z=zipfile.ZipFile(Path(__file__).resolve().parents[1]/'conflict/results/PrimateConflict.zip')
for g,name in [('bab','plusP'),('ape','plusN')]:
    f,=[k for k in z.namelist() if k.endswith('/trees/'+name+'/genes_raw.nwk')]
    x=panel(g,'primary')
    top=[ct.parse(k) for k in z.read(f).decode().splitlines()]
    print('PILOT',len(top),top[0].leaves())
    assert set(x)<=top[0].leaves()
    dst=Path('test')/g;dst.mkdir(parents=True,exist_ok=True)
    (dst/'start.nwk').write_text(seed_tree(g,x))
    (dst/'root.txt').write_text(x[-1])
    with (dst/'CF.csv').open('w') as fh:
        w=csv.writer(fh)
        w.writerow('t1 t2 t3 t4 CF12_34 CF13_24 CF14_23 ngenes'.split())
        splits=[[set(s.split(',')) for s in ct.splits(t)] for t in top]
        for q in itertools.combinations(x,4):
            c=[0]*3
            for l in splits:
                for s in l:
                    if len(s.intersection(q))==2:
                        c[next(i for i,a in enumerate(q[1:]) if (q[0] in s)==(a in s))]+=1
                        break
            w.writerow([*q,*[v/sum(c) for v in c],sum(c)])
Path('test/demo.jobs').write_text('bab 3 871295\nape 3 658971\n')
