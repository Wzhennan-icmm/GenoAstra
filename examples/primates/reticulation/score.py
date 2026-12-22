#!/usr/bin/env python3
"""Score predictions on held-out chromosomes and compare undirected cycle neighborhoods."""
import sys,math,csv,itertools,collections
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'conflict'))
import conflict_trees as ct,introgression as ds
from design import groups,panel,variants,swaps
def read(p):
    with open(p) as f:return list(csv.reader(f))[1:]
def graph(p):
    adj=collections.defaultdict(set);names={}
    for e,a,b,label,gamma,hybrid,major,l in read(p):
        adj[a].add(b);adj[b].add(a)
        names[b]=label
    # Suppress any degree-2 root. Find the cyclic core by leaf removal.
    tips={k:names[k] for k in adj if len(adj[k])==1}
    assert all(tips.values())
    for k in list(adj):
        if len(adj[k])==2:
            a,b=adj.pop(k)
            adj[a].remove(k);adj[b].remove(k)
            adj[a].add(b);adj[b].add(a)
    live=set(adj)
    while True:
        pend={k for k in live if len(adj[k]&live)<2}
        if not pend:break
        live-=pend
    if not live:return [],tips
    assert all(len(adj[k]&live)==2 for k in live)
    start=min(live);seq=[];v=start
    while v not in seq:
        seq.append(v)
        v=sorted((adj[v]&live)-set(seq[-2:]))[0]
    assert v==start and set(seq)==live
    def expand(k,avoid):
        if k in tips:return [tips[k]]
        return sum((expand(n,k) for n in adj[k] if n!=avoid),[])
    sides=[sorted(expand(next(iter(adj[k]-live)),k)) for k in seq]
    assert sorted(sum(sides,[]))==sorted(tips.values())
    return sides,tips
def sig(p,g,v):
    sides,_=graph(p)
    if not sides:return 'tree'
    sub={swaps[g][1]:swaps[g][0],'Pan0':'Panu'}
    if v!='families':sub[panel(g,v)[-1]]='O'
    x=['+'.join(sorted(sub.get(t,t) for t in s)) for s in sides]
    return min('|'.join(l[i:]+l[:i]) for l in [x,x[::-1]] for i in range(len(l)))
def pred(p,training):
    obs={tuple(r[:4]):list(map(float,r[4:7])) for r in read(training)}
    rows=read(p);res={}
    for a in rows:
        assert len(a)==10
        tip=tuple(a[:4]);pred=list(map(float,a[7:]))
        assert max(abs(x-y) for x,y in zip(map(float,a[4:7]),obs[tip]))<1e-7,(training,tip)
        assert min(pred)>-1e-8 and abs(sum(pred)-1)<1e-5
        res[tip]=pred
    assert len(rows)==len(res)
    return res
def run(src,fits,dst):
    dst.mkdir(parents=True,exist_ok=True)
    models=[];cv=[];byquartet=[];reps=[];perchr=[]
    for g in groups:
        raw=ct.read(src/g/'by_chr.tsv')
        for name in variants(g):
            ts=panel(g,name)
            table={(int(r['chr']),tuple(r[k] for k in ['t1','t2','t3','t4'])):tuple(int(r[k]) for k in ['n12','n13','n14']) for r in raw if r['panel']==name}
            chrs=sorted(set(c for c,q in table))
            qs=list(itertools.combinations(ts,4))
            assert len(table)==len(chrs)*len(qs)
            path=src/g/name
            hist=collections.Counter()
            fitters={}
            for f in sorted(path.iterdir()):
                tag=f.name
                work=fits/g/name/tag
                rows=ct.read(work/'models.tsv')
                assert [r['hmax'] for r in rows]==['0','1','2']
                for h,r in enumerate(rows):
                    assert int(r['hybrids'])<=h
                    signature=sig(work/'h1.edges.csv',g,name) if h==1 else '-'
                    models.append(dict(group=g,panel=name,train=tag,cycle=signature,**r))
                    if h==1:
                        if tag.startswith('boot'):hist[signature]+=1
                        if tag=='all':origin=signature
                    if not tag.startswith('boot'):
                        m=pred(work/('h%d.pred.csv'%h),f/'CF.csv')
                        assert set(m)==set(qs),(list(m)[:3],qs[:3])
                        fitters[tag,h]=m
            if hist:
                for s,n in hist.most_common():reps.append(dict(group=g,panel=name,signature=s,n=n,draws=sum(hist.values()),full=int(s==origin)))
                print('BOOT',g,name,origin,hist[origin],hist)
            agg={};vals={}
            for train in ('odd','even'):
                training=set(map(int,(path/train/'blocks.txt').read_text().split()))
                assert training=={c for c in chrs if (c%2==1)==(train=='odd')}
                for c in sorted(set(chrs)-training):
                    for q in qs:
                        a=table[c,q];n=sum(a)
                        # A proper log score on resolved quartets. Never refit a test chromosome.
                        scores=[sum(m*math.log(max(1e-12,v)) for m,v in zip(a,fitters[train,h][q])) for h in range(3)]
                        assert (c,q) not in vals
                        vals[c,q]=(n,*scores)
            def summarize(it):
                n,a,b,c=map(sum,zip(*(vals[k] for k in it)))
                return dict(obs=n,log0=a,log1=b,log2=c,gain1=1000*(b-a)/n,gain2=1000*(c-b)/n)
            assert len(vals)==len(table)
            for c in chrs:perchr.append(dict(group=g,panel=name,test_chr=c,**summarize([(c,q) for q in qs])))
            for q in qs:
                focused=set(ts[:3])<=set(q)
                byquartet.append(dict(group=g,panel=name,quartet=','.join(q),trio=int(focused),**summarize([(c,q) for c in chrs])))
            for fold in ['all','odd','even']:
                for subset in ['all','trio','external','rest']:
                    keys=[(c,q) for c,q in vals if (fold=='all' or (c%2==1)==(fold=='odd')) and
                         (subset=='all' or (subset=='external' and q==tuple(ts[:3]+ts[-1:])) or
                          (subset=='trio' and set(ts[:3])<=set(q)) or (subset=='rest' and not set(ts[:3])<=set(q)))]
                    rows=[summarize([(c,q) for cc,q in keys if cc==c]) for c in {c for c,q in keys}]
                    entry=dict(group=g,panel=name,test=fold,scope=subset,**summarize(keys),nchr=len(rows),
                            positive1=sum(r['gain1']>1e-8 for r in rows),positive2=sum(r['gain2']>1e-8 for r in rows))
                    cv.append(entry)
                    if fold=='all' and subset in ('all','trio','external'):print('CV',*map(ds.fmt,entry.values()))
    for r in models:
        if r['train']=='all' and r['hmax']=='1':print('CYCLE',r['group'],r['panel'],r['root_ok'],r['cycle'])
    for k,r in [('models',models),('cv',cv),('quartet_scores',byquartet),('cycle_bootstrap',reps),('chr_scores',perchr)]:ds.save(dst,k,r)
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
