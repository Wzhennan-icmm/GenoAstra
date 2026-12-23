#!/usr/bin/env python3
"""Chain exact shared markers, using native 1-based closed assembly coordinates."""
from pathlib import Path
import sys, re, struct, csv, gzip
from collections import defaultdict
from bisect import bisect_left, insort
sys.path.insert(0,str(Path(__file__).resolve().parents[4]/'scripts'))
import mumsyn as ga

codes='Panu Purs Pkin Pcyn Nleu Nsik Nann Ngab Ncon'.split()
I=range(len(codes))
fmt=struct.Struct('<Q18I')
D=Path('results')

def metadata():
    names=[]; chrom={}
    with open(D/'chromosomes.tsv','w') as out:
        print('code','chromosome','sequence','length',sep='\t',file=out)
        for i,c in enumerate(codes):
            ids={}
            for line in open(f'index/{c}.seq'):
                num,n,h=line.strip().split('\t',2)
                sid=h.split()[0]
                ids[int(num)]=(sid,int(n))
                if i not in (0,4): continue
                m=re.search(r'\bchromosome[: ]+(\d+)\b',h,re.I)
                if m and not re.search('unloc|unplaced|scaffold|alternate',h,re.I):
                    arm=re.search(r'chromosome 20 20([AB])\b',h)
                    label=m[1]+(arm[1] if arm else '')
                    chrom[i,int(num)]=label
                    print(c,label,sid,n,sep='\t',file=out)
            names.append(ids)
            if i in (0,4):
                group=[v for (k,_),v in chrom.items() if k==i]
                print(c,group,flush=True)
                assert len(set(group))==len(group)
                assert {int(re.match(r'\d+',v)[0]) for v in group}==set(range(1,21 if i==0 else 26))
    return names,chrom

def runs(chrom):
    # Require one consistent sequence and direction per assembly.
    # Positive steps of >=21 ensure disjoint k-mers within each retained run.
    a=[]; last=None; total=autosomal=0
    with open('shared.bin','rb') as f:
        while chunk:=f.read(fmt.size*65536):
            for r in fmt.iter_unpack(chunk):
                total+=1
                if (0,r[1]) not in chrom or (4,r[5]) not in chrom: continue
                autosomal+=1
                ids=r[1:10]
                signs=tuple(-1 if v>>31 else 1 for v in r[10:])
                p=tuple(v&0x7fffffff for v in r[10:])
                same=last==(ids,signs)
                if same:
                    step=tuple(s*(x-y) for s,x,y in zip(signs,p,a[-1][1]))
                    if 0<min(step) and max(step)<21: continue
                    same=min(step)>=21 and max(step)<=1500 and max(step)-min(step)<=100
                if not same:
                    if len(a)>=6: yield (*last,a)
                    a=[]; last=(ids,signs)
                a.append((r[0],p))
    if len(a)>=6: yield (*last,a)
    print('shared',total,'on two autosomal sets',autosomal,flush=True)

def validate(ids,signs,a):
    starts=[min(x,y) for x,y in zip(a[0][1],a[-1][1])]
    stops=[max(x,y)+20 for x,y in zip(a[0][1],a[-1][1])]
    if min(y-x+1 for x,y in zip(starts,stops))<5000: return
    for j in range(1,9):
        direction='+' if signs[j]==1 else '-'
        anchors=[ga.Aln(ids[0],ids[j],p[0],p[0]+20,p[j],p[j]+20,direction,100.) for key,p in a]
        b=ga.build_blocks(anchors,1500,5000,min_alns=6,lookback=1)
        if len(b)!=1 or b[0]['n']!=len(a): return
        assert (b[0]['qs'],b[0]['qe'])==(starts[j],stops[j])
    return tuple(zip(ids,starts,stops,signs)),a

def main():
    D.mkdir(exist_ok=True)
    names,chrom=metadata()
    candidates=[]
    for r in runs(chrom):
        b=validate(*r)
        if b: candidates.append(b)
    taken=defaultdict(list)
    kept=[]
    for block,a in sorted(candidates,key=lambda x:(-len(x[1]),x[0][0])):
        for i,(k,x,y,s) in enumerate(block):
            axis=taken[i,k]
            j=bisect_left(axis,(x,))
            if (j and axis[j-1][1]>=x) or (j<len(axis) and axis[j][0]<=y): break
        else:
            for i,(k,x,y,s) in enumerate(block): insort(taken[i,k],(x,y))
            kept.append((block,a))
    assert kept
    spans=[0]*9
    with gzip.open(D/'blocks.tsv.gz','wt') as out, gzip.open(D/'anchors.tsv.gz','wt') as pts:
        print('block','markers','code','sequence','start','end','strand',sep='\t',file=out)
        print('block','canonical_21mer_hex',*codes,sep='\t',file=pts)
        for n,(block,a) in enumerate(sorted(kept),1):
            for i,(k,x,y,s) in enumerate(block):
                sid,length=names[i][k]
                assert 1<=x<y<=length
                spans[i]+=y-x+1
                print(n,len(a),codes[i],sid,x,y,'+' if s==1 else '-',sep='\t',file=out)
            for key,p in a: print(n,format(key,'x'),*p,sep='\t',file=pts)
    print('candidates',len(candidates),'kept',len(kept),'anchors',sum(len(a) for b,a in kept),'spans',spans)
    print('longest minimum interval',max(min(y-x+1 for k,x,y,s in b) for b,a in kept))
    with open(D/'totals.tsv','w') as out:
        print('code','blocks','markers','span_bp','unique_in_assembly',sep='\t',file=out)
        m=sum(len(a) for b,a in kept)
        for c,n in zip(codes,spans):
            print(c,len(kept),m,n,Path('index/'+c+'.idx').stat().st_size//16,sep='\t',file=out)
if __name__=='__main__': main()
