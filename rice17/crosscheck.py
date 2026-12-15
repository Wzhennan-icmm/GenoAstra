"""Check each of the retained intervals against direct pairwise alignments.
One filtered alignment per pair; project on both axes of that same alignment.
The 120 non-reference pairs were not used to select reference-star loci.
"""
from phy17 import *
from hashlib import sha256
from itertools import combinations
import re
root=Path('input/phy17')
out=Path('crosscheck')
ids=re.findall(r'charset\s+(\w+)\s*=',(root/'partitions.nex').read_text())
coord={s:{} for s in ALL}
for r in read_table(root/'pool/loci.tsv'):
    if r['locus'] in ids:
        coord[r['species']][r['locus']]=(r['sequence'],int(r['start']),int(r['end']),r['strand'])
assert all(set(v)==set(ids) for v in coord.values())
def direct(index,fr,to):
    ch,l,h,strand=fr
    tc,u,v,tst=to
    ans=index.map(ch,l,h,strict=False)
    if not ans:return 'NA','.',0
    name,a,b,s,_=ans
    frac=max(0,min(v,b)-max(u,a)+1)/max(b-a+1,v-u+1) if name==tc else 0
    good=s==('+' if tst==strand else '-')
    result='same' if frac>=0.80 and good else 'other'
    return result,f'{name}:{a}-{b}:{s}',round(frac,6)
def pair(pair):
    a,b=pair
    if not Path('runs',a+'__'+b).is_dir():a,b=b,a
    tag=a+'__'+b
    p=Path('runs',tag)
    path=p/'pairs'/(tag+'.filter.delta')
    assert m.sha256_file(path)==json.loads((p/'stats.json').read_text())['delta_sha256']
    # Full-length projections must contain the complete interval on at least one axis.
    def needed(s):
        by=defaultdict(list)
        for seq,u,v,_ in coord[s].values():by[seq].append((u,v))
        return by
    left,right=needed(a),needed(b)
    data=path.read_bytes().split(b'\n0\n')
    assert not data[-1].strip()
    data[0]=data[0].split(b'\n',2)[-1]
    hits=[]
    for chunk in data[:-1]:
        if chunk.startswith(b'>'):
            hdr,chunk=chunk.split(b'\n',1)
            sc,tc=hdr[1:].decode().split()[:2]
        head,_,gap=chunk.partition(b'\n')
        x,y,u,v,err,_,_=map(int,head.split())
        lo,hi=sorted((u,v))
        if any(x<=l and y>=h for l,h in left[sc]) or any(lo<=l and hi>=h for l,h in right[tc]):
            hits.append(m.DeltaAln(sc,tc,x,y,u,v,err,list(map(int,gap.split()))))
    f=m.CoverIndex(hits,True);r=m.CoverIndex(hits,False)
    rows=[]
    for k in ids:
        x,y=coord[a][k],coord[b][k]
        st,loc,pct=direct(f,x,y)
        rt,rloc,rpct=direct(r,y,x)
        status=('both' if st==rt=='same' else 'discordant' if 'other' in (st,rt) else 'one' if 'same' in (st,rt) else 'unavailable')
        rows.append(dict(locus=k,pair=tag,subset='ref' if REF in pair else 'focus' if a in ALL[:10] and b in ALL[:10] else 'other',
                         status=status,forward=loc,overlap_forward=pct,reverse=rloc,overlap_reverse=rpct))
    return rows
if __name__=='__main__':
    out.mkdir()
    with cf.ProcessPoolExecutor(3) as pool:
        results=[r for chunk in pool.map(pair,combinations(ALL,2)) for r in chunk]
    table(out/'direct.tsv',results)
    vals=[]
    for k in ids:
        counts=Counter(x['status'] for x in results if x['locus']==k and x['subset']!='ref')
        focus=Counter(x['status'] for x in results if x['locus']==k and x['subset']=='focus')
        check=sum(x['status']=='both' for x in results if x['locus']==k and x['subset']=='ref')
        assert check==16 and sum(counts.values())==120 and sum(focus.values())==36
        vals.append(dict(locus=k,ref_check=check,**{p+s:c[s] for p,c in [('',counts),('focus_',focus)] for s in ('both','one','unavailable','discordant')}))
    table(out/'summary.tsv',vals)
    print('DIRECT',len(results),Counter(x['status'] for x in results if x['subset']!='ref'))
