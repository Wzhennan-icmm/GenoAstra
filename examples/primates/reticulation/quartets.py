#!/usr/bin/env python3
"""Project ML gene tree splits to quartets. Count each resolved gene at most once."""
from pathlib import Path
import itertools,csv,sys,collections,hashlib,gzip,random,math
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'conflict'))
import conflict_trees as ct, introgression as ds
from design import groups,panel,variants,seed_tree
def upper(d):
    # Null sign invariance conditional on the absolute chromosome differences.
    if sum(d)<=0:return 1.
    return ds.exact(d)/2
def test(mat):
    tot=list(map(sum,zip(*mat)))
    p=[]
    for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
        diff=lambda a,b:[v[a]-v[b] for v in mat]
        p.append(min(1.,3*min(ds.exact(diff(j,k)),upper(diff(j,i)),upper(diff(k,i)))))
    return dict(resolved=sum(tot),n12=tot[0],n13=tot[1],n14=tot[2],p12=p[0],p13=p[1],p14=p[2],p_tree=max(p))
def spec(q,bit):
    a,b,c,d=map(bit.get,q)
    return (a|b|c|d,{a|b:0,c|d:0,a|c:1,b|d:1,a|d:2,b|c:2})
def resolve(splits,mask,index):
    for s in splits:
        z=s&mask
        if z in index:return index[z]
    return 3
def calibrate():
    ts='a b c d e'.split()
    bits={v:1<<i for i,v in enumerate(ts)}
    for tree,res in [('((a,b),c,(d,e));',0),('((c,a),b,d,e);',1),('((c,b),a,d,e);',2),('(a,b,c,(d,e));',3)]:
        node=ct.parse(tree)
        assert resolve([sum(bits[t] for t in k.split(',')) for k in ct.splits(node)],*spec(ts[:4],bits))==res
    assert test([[50,49,15]]*20)['p_tree']<1e-4
    assert test([[50,15,15]]*20)['p_tree']==1
def build(g,src,shards,dst,stats,job,bootstrap):
    d=dst/g;d.mkdir(parents=True,exist_ok=True)
    loci=ct.read(src/g/'loci.tsv')
    ts=sorted(r['code'] for r in ct.read(src/g/'taxa.tsv'))
    bits={t:1<<i for i,t in enumerate(ts)}
    data=sorted((line.rstrip().split('\t') for p in shards.glob(g+'.*.gz') for line in gzip.open(p,'rt')),key=lambda r:int(r[0]))
    assert len(data)==len(loci)
    ct.write(d/'genes.tsv','index anchor chr taxa sites PI seed status edges retained raw_sha256 newick',data)
    specs={};acc={}
    for v in variants(g):
        shrunk=v in ('weak','switchsh')
        for q in itertools.combinations(panel(g,v),4):
            specs[shrunk,q]=spec(q,bits)
            acc[shrunk,q]=collections.defaultdict(lambda:[0,0,0,0])
    lookup=[[(a,specs[a],v) for a,v in acc.items() if a[0]==b] for b in (False,True)]
    for i,(l,r) in enumerate(zip(loci,data),1):
        assert int(r[0])==i and r[1]==l['anchor'] and r[2]==l['chr']
        ch=int(r[2])
        t=None
        if r[-1]!='-':
            assert hashlib.sha256(r[-1].encode()).hexdigest()==r[-2]
            t=ct.parse(r[-1]);assert t.leaves()==set(ts)
        for h in range(2):
            if h and t:t.shrink()
            splits=[] if not t else [sum(bits[x] for x in key.split(',')) for key in ct.splits(t)]
            assert len(splits)==int(r[8+h])
            for a,sp,db in lookup[h]:
                z=resolve(splits,*sp)
                db[ch][z]+=1
                if i<=20:
                    q=a[1]
                    hit={sp[1][s&sp[0]] for s in splits if (s&sp[0]) in sp[1]}
                    assert hit==({z} if z!=3 else set())
    chrrows=[];randomizer=random.Random(321873)
    for v in variants(g):
        tips=panel(g,v);sh=v in ('weak','switchsh')
        tab={q:acc[sh,q] for q in itertools.combinations(tips,4)}
        chrs=sorted(next(iter(tab.values())))
        for q,db in tab.items():
            assert sum(map(sum,db.values()))==len(loci)
            out=dict(group=g,panel=v,quartet=','.join(q),ingroup=int(tips[-1] not in q),
                     focal=int(q==tuple(tips[:3]+tips[-1:])),loci=len(loci),unresolved=sum(r[-1] for r in db.values()),
                     **test([a[:3] for a in db.values()]))
            stats.append(out)
            for c in chrs:chrrows.append([v,*q,c,*db[c]])
        folds={'all':chrs,'odd':[c for c in chrs if c%2],'even':[c for c in chrs if not c%2]}
        if v in ('primary','switch'):
            for i in range(bootstrap):folds['boot%02d'%i]=randomizer.choices(chrs,k=len(chrs))
        for name,blocks in folds.items():
            rel=Path(g)/v/name
            path=dst/rel;path.mkdir(parents=True,exist_ok=True)
            (path/'start.nwk').write_text(seed_tree(g,tips))
            (path/'root.txt').write_text(tips[-1])
            (path/'blocks.txt').write_text(' '.join(map(str,blocks))+'\n')
            with (path/'CF.csv').open('w') as fh:
                w=csv.writer(fh,lineterminator='\n')
                w.writerow('t1 t2 t3 t4 CF12_34 CF13_24 CF14_23 ngenes'.split())
                for q,db in tab.items():
                    count=list(map(sum,zip(*(db[c] for c in blocks))))[:3];n=sum(count)
                    assert n>=50,(rel,q,n)
                    w.writerow([*q,*[c/n for c in count],n])
            nr=4 if name.startswith('boot') else (12 if name=='all' else 7)
            seed=int(hashlib.sha256(str(rel).encode()).hexdigest()[:7],16)+1
            job.append((str(rel),nr,seed))
    ct.write(d/'by_chr.tsv','panel t1 t2 t3 t4 chr n12 n13 n14 unresolved',chrrows)
    print('COUNT',g,len(data),len(specs),len(chrs),sum(r[7]=='included' for r in data))
def run(src,shards,dst,j=10,bootstrap=20):
    calibrate()
    rows=[];jobs=[]
    for g in groups:build(g,src,shards,dst,rows,jobs,bootstrap)
    for r in rows:r['holm_focus']=None;r['holm_ingroup']=None
    for selections in [('primary','switch'),('weak','switchsh')]:
        fam=[r for r in rows if r['panel'] in selections and r['focal']]
        assert len(fam)==4;ds.holm(fam,'p_tree','holm_focus')
    for v in ('primary','switch','weak','switchsh'):
        fam=[r for r in rows if r['panel']==v and r['ingroup']]
        assert len(fam)==20;ds.holm(fam,'p_tree','holm_ingroup')
    ds.save(dst,'quartets',rows)
    for r in rows:
        if r['focal'] or (r['holm_ingroup'] is not None and r['holm_ingroup']<.05):
            print('Q',*map(ds.fmt,r.values()))
    jobs.sort(key=lambda r:-r[1])
    for i in range(j):(dst/(str(i)+'.jobs')).write_text(''.join('%s %d %d\n'%r for r in jobs[i::j]))
if __name__=='__main__':run(*map(Path,sys.argv[1:4]),*map(int,sys.argv[4:]))
