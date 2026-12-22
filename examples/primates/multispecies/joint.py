#!/usr/bin/env python3
"""Select physically disjoint, synteny-supported loci before tree estimation."""
from pathlib import Path
from collections import defaultdict,Counter
import bisect,csv,gzip,hashlib,sys,statistics,math
import numpy as np
base=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(base),str(Path("scripts").resolve())]
import mumsyn as ga,coalescent as co,fit
from fit import write,coord
assert __debug__
def tsv(p):
    with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
def old_loci():
    tabs=sorted((base/'results').rglob('loci.tsv'))
    assert len(tabs)==22
    prev={str(p.relative_to(base/'results')):{r['anchor'] for r in tsv(p)} for p in tabs}
    prior=set.union(*prev.values())
    assert len(prior)==1541
    positions=defaultdict(list)
    for key in sorted(prior,key=coord):
        c,s=coord(key);positions[c].append(s)
    write(out/'previous.tsv',['table','count','shared_with_first_256'],[[name,len(keys),len(keys&prev['current/all/loci.tsv'])] for name,keys in prev.items()])
    def distance(k):
        c,s=coord(k);a=positions[c];i=bisect.bisect_left(a,s)
        return min(abs(s-p) for p in a[max(0,i-1):i+1])
    return distance
def file(pattern):
    p=list(data.rglob(pattern))
    if len(p)!=1:raise ValueError(str(p))
    return p[0]
def read_tips():
    for code in panel:
        seq={}
        with gzip.open(file(code+'.fa.gz'),'rt') as f:
            for k in f:
                assert k.startswith('>')
                key=k[1:].strip()
                s=next(f).strip().encode()
                assert len(s)==900 and key not in seq
                seq[key]=s
        blocks=set()
        for b in tsv(file(code+'.blocks.tsv')):
            members=b['keys'].split(',')
            assert len(members)==int(b['n']) and not blocks.intersection(members)
            blocks.update(members)
        qc=file(code+'.qc').read_text().split()
        assert qc[0]==code and qc[2]==registry[code]['NCBI_md5'] and int(qc[5])==len(seq) and int(qc[7])==len(blocks)
        assert blocks<=seq.keys()
        if code!='Hsap':assert seq.keys()<=db['Hsap'].keys()
        db[code]=seq
        called.update(seq.keys())
        if code in reps:count.update(blocks)
        if code=='Hsap':human.update(blocks)
        info.append(qc+[int(code in reps)])
    write(out/'mapping.tsv','code bytes md5 hits candidate_unique eligible blocks chained reverse anchor_panel'.split(),info)
def rank(k):
    return hashlib.sha256(('validation-v2/'+k).encode()).digest()
def select(keys,cap,full):
    # Sample by chromosome round robin. For the full panel prefer rarer taxa
    # but do not inspect nucleotide variation, tree support or reference splits.
    score=defaultdict(float)
    if full:
        for t in db:
            available=keys.intersection(db[t])
            w=min(6,len(keys)/max(1,len(available)))
            for k in available:score[k]+=w
    queues=defaultdict(list)
    for k in keys:
        c,p=coord(k)
        queues[c].append(k)
    for q in queues.values():q.sort(key=lambda k:(round(score[k],6),rank(k)))
    selected=[];positions=defaultdict(list)
    while len(selected)<cap:
        before=len(selected)
        for c in sorted(queues,key=lambda c:rank(str(c))):
            q=queues[c]
            while q:
                k=q.pop()
                pos=coord(k)[1]
                if all(abs(x-pos)>=2800000 for x in positions[c]):
                    positions[c].append(pos)
                    selected.append(k)
                    break
            if len(selected)==cap:break
        if before==len(selected):break
    return selected
def alignment(name,tips,chosen,full):
    dest=out/name
    dest.mkdir()
    keys=sorted(chosen,key=coord);matrix=[];loci=[];present=Counter()
    pos=0
    with open(dest/'loci.phy','w') as f:
        for k in keys:
            called_here=[t for t in tips if k in db[t]]
            x=np.stack([np.frombuffer(db[t].get(k,b'-'*900),dtype=np.uint8) for t in tips])
            keep=(x!=45).mean(axis=0)>=(.70 if full else 1.)
            n=int(keep.sum())
            assert n>=250 and len(called_here)>=math.ceil(.75*len(tips))
            x=x[:,keep]
            print(len(called_here),n,file=f)
            for t,seq in zip(tips,x):
                if t in called_here:
                    present[t]+=1
                    print(t+'^'+t,seq.tobytes().decode(),file=f)
            print(file=f)
            matrix.append(x)
            c,start=coord(k)
            loci.append([k,c,start+1050,start+1949,dist[k],count[k],len(called_here),pos+1,pos+n,n])
            pos+=n
    assert set(present)==set(tips)
    cat=np.concatenate(matrix,axis=1)
    mask=(cat!=45).astype(np.int32)
    pairs=mask@mask.T
    assert pairs.min()>=2500 and min(present.values())>=5
    num=np.stack([(cat==b).sum(axis=0) for b in b'ACGT'])
    ga.write_fasta(dest/'alignment.fa',[(panel[t]['species'],s.tobytes().decode()) for t,s in zip(tips,cat)])
    (dest/'imap.txt').write_text(''.join(t+' '+t+'\n' for t in tips))
    write(dest/'loci.tsv','anchor chr start1 end1 nearest_old_start_bp chained_species callable_taxa concat_start1 concat_end1 length'.split(),loci)
    write(dest/'taxa.tsv','code species callable_loci callable_bases min_pair_bp'.split(),[[t,panel[t]['species'],present[t],int(pairs[i,i]),int(pairs[i].min())] for i,t in enumerate(tips)])
    row=[name,len(tips),len(keys),len({coord(k)[0] for k in keys}),pos,int(((num>0).sum(axis=0)>=2).sum()),int(((num>1).sum(axis=0)>=2).sum()),pairs.min(),min(present.values()),min(dist[k] for k in keys),min(count[k] for k in keys)]
    print("SUMMARY",*row,flush=True)
    results.append(row)
if __name__=='__main__':
    data,out=map(Path,sys.argv[1:3])
    out.mkdir(parents=True,exist_ok=False)
    db={};called=Counter();count=Counter();human=set();info=[];results=[]
    panel={a['code']:a for a in tsv(base/'panel.tsv')}
    registry={a['code']:a for a in tsv(base/'assemblies.tsv')}
    reps={c for c,row in registry.items() if c!='Hsap' and row['selected_ncbi_level'] in ('Chromosome','Complete Genome')}
    assert len(reps)==24 and len(panel)==55
    read_tips()
    nearest=old_loci()
    dist={k:nearest(k) for k in db['Hsap']}
    assert min(dist.values())>=3000
    pool={k for k in human if count[k]>=12 and dist[k]>=40000}
    write(out/'pool.tsv','anchor nearest_old_start_bp chained_species callable_taxa'.split(),[[k,dist[k],count[k],called[k]] for k in sorted(pool,key=coord)])
    joint_pool={k for k in pool if called[k]>=42}
    print("PASS new candidates",len(dist),len(pool),len(joint_pool),flush=True)
    selected=select(joint_pool,384,True)
    assert len(selected)==384
    control=base/'validation/results/data'
    assert set(selected)=={r['anchor'] for r in tsv(control/'all/loci.tsv')}
    assert set(selected[:72])=={r['anchor'] for r in tsv(control/'joint/loci.tsv')}
    write(out/'order.tsv',['rank','anchor'],enumerate(selected,1))
    for size in (72,144,216):
        name='joint'+str(size)
        alignment(name,list(panel),selected[:size],True)
        if size==72:
            for fname in ['loci.tsv','taxa.tsv','imap.txt']:
                assert (out/name/fname).read_bytes()==(control/'joint'/fname).read_bytes()
        for i in [1,2]:
            d=out/name/('A01_'+str(i))
            d.mkdir()
            ctl=(control/'joint'/d.name/'bpp.ctl').read_text()
            ctl=ctl.replace('nloci = 72','nloci = '+str(size)).replace('threads = 1','threads = 3' if size>72 else 'threads = 1')
            (d/'bpp.ctl').write_text(ctl)
    write(out/'summary.tsv','panel tips loci chromosomes sites variable informative min_pair_bp min_callable_loci nearest_old_start_bp min_chained_species'.split(),results)
    import zipfile
    with zipfile.ZipFile(base/'validation/results/PrimateValidation.zip') as z:
        for file in ['loci.phy','alignment.fa']:
            assert (out/'joint72'/file).read_bytes()==z.read('PrimateValidation/data/joint/'+file)
    print("PASS exact 72-locus alignment and nested samples")
