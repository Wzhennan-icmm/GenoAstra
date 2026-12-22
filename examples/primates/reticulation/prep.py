#!/usr/bin/env python3
"""Select local autosomal anchors with a disjoint projection on human."""
from pathlib import Path
from collections import Counter,defaultdict
import csv,gzip,sys,re,hashlib,zipfile,io,bisect
import numpy as np
from map import inventory,refs
base=Path(__file__).resolve().parents[1]
def read(p):
    with (gzip.open(p,'rt') if str(p).endswith('.gz') else open(p)) as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,h,rows):
    with open(p,'w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(h.split());w.writerows(rows)
def older():
    starts=set()
    for d in (base/'results',base/'validation/results/data',base/'multispecies/results/data'):
        for p in d.rglob('loci.tsv'):starts.update(r['anchor'] for r in read(p))
    assert len(starts)==3063,len(starts)
    with zipfile.ZipFile(base/'conflict/results/HoldoutTrees.zip') as z:
        files=[f for f in z.namelist() if f.endswith('/loci.tsv')]
        assert len(files)==2
        for f in files:
            starts.update(r['anchor'] for r in csv.DictReader(io.StringIO(z.read(f).decode()),delimiter='\t'))
    db=defaultdict(list)
    for line in starts:
        ch,s=line.split('_')
        db[int(ch[3:])].append(int(s))
    print('EARLIER',len(starts))
    return {c:sorted(x) for c,x in db.items()}
def coords(k):
    t,n=k.split('_')
    return int(re.search(r'\d+',t)[0]),t,int(n)
def build(tag,src,dst):
    dst.mkdir(parents=True,exist_ok=True)
    meta=inventory()
    ref=refs[tag];tips=sorted(t for g,t in meta if g==tag)
    db={};blocks={};qc=[];orig=older()
    refchrom=read(src/'chromosomes.tsv')
    for t in tips:
        ver=(src/(t+'.verified')).read_text().strip().split()
        assert ver[:3]==[tag,t,meta[tag,t]['accession']]
        seq={}
        with gzip.open(src/(t+'.fa.gz'),'rt') as f:
            for line in f:
                assert line.startswith('>')
                seq[line.strip()[1:]]=next(f).strip().encode()
        x=(src/(t+'.qc')).read_text().strip().split()
        assert len(seq)==int(x[5]) and x[1:3]==ver[3:5]
        db[t]=seq
        blocks[t]={k for b in read(src/(t+'.blocks.tsv.gz')) for k in b['keys'].split(',')}
        qc.append([tag,t,meta[tag,t]['species'],*ver[2:],*x[3:],len(blocks[t])])
    write(dst/'verified.tsv','panel code species accession bytes md5 sha256 url hits unique mapped blocks chained reverse distinct_chained',qc)
    human={r['key']:r for r in read(src/'Hsap.anchors.tsv.gz')}
    # Keep one native coordinate per accession. The two chromosome 20 sequences
    # are a single block in all jackknives and cross-validation folds.
    common=set.intersection(*(set(d) for d in db.values()))
    cuts=Counter();segments=[];loci=[];offset=0;last=defaultdict(int)
    for k in sorted(common,key=coords):
        ch,contig,pos=coords(k)
        r=human[k];m=re.fullmatch(r'NC_0000(\d\d)\.\d+',r['q'])
        if not m or int(m[1]) not in orig:cuts['non_autosomal_human']+=1;continue
        c=int(m[1]);a=int(r['qs']);b=int(r['qe'])
        starts=orig[c];ind=bisect.bisect_left(starts,a)
        # Distance from a mapped 3 kb span to the nearest earlier query span.
        gap=min([a-(starts[ind-1]+2999) if ind else 10**10,starts[ind]-b if ind<len(starts) else 10**10])
        if gap<10000:cuts['near_previous']+=1;continue
        chain=sum(k in v for t,v in blocks.items() if t!=ref)
        if k not in blocks[ref] or chain<2:cuts['synteny']+=1;continue
        x=np.frombuffer(b''.join(db[t][k] for t in tips),dtype=np.uint8).reshape(len(tips),900)
        mask=((x==65)|(x==67)|(x==71)|(x==84)).all(axis=0)
        n=int(mask.sum())
        if n<650:cuts['short']+=1;continue
        assert not last[contig] or pos-last[contig]>=133000
        last[contig]=pos
        loci.append([k,ch,contig,pos+1050,pos+1949,chain,len(tips),offset+1,offset+n,n,c,a,b,r['strand'],gap,
                     'odd' if ch%2 else 'even',np.packbits(mask).tobytes().hex()])
        segments.append(x[:,mask]);offset+=n
    print('FILTERS',tag,len(db[ref]),len(common),cuts,len(loci),offset,flush=True)
    assert len(loci)>500 and len({r[1] for r in loci})>=18
    arr=np.concatenate(segments,axis=1)
    assert arr.shape==(len(tips),offset)
    write(dst/'loci.tsv','anchor chr sequence start1 end1 comparisons_chained callable_taxa concat_start1 concat_end1 length human_chr human_start1 human_end1 strand gap_to_old_bp fold column_mask_hex',loci)
    write(dst/'taxa.tsv','code species accession',[[t,meta[tag,t]['species'],meta[tag,t]['accession']] for t in tips])
    with open(dst/'alignment.fa','w') as fa:
        for t,seq in zip(tips,arr):
            print('>'+t,seq.tobytes().decode(),sep='\n',file=fa)
    write(dst/'filters.tsv','reference self_pass joint_presence excluded_human excluded_previous excluded_chaining excluded_short loci columns chromosomes',
        [[ref,len(db[ref]),len(common),cuts['non_autosomal_human'],cuts['near_previous'],cuts['synteny'],cuts['short'],len(loci),offset,len({r[1] for r in loci})]])
    (dst/'chromosomes.tsv').write_bytes((src/'chromosomes.tsv').read_bytes())
    print('PANEL',tag,*read(dst/'filters.tsv')[0].values())
if __name__=='__main__':
    for g in refs:build(g,Path(sys.argv[1])/g,Path(sys.argv[2])/g)
