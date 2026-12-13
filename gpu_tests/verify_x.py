"""Independently re-evaluate a five-species shared-locus run. Standard library only.
Run from the directory containing run/ and, optionally, x/ and initial/.
"""
from collections import Counter, defaultdict
from pathlib import Path
import csv, json, hashlib, re, sys, statistics, bisect

def fasta(f):
    d={}
    for s in Path(f).read_text().splitlines():
        if s.startswith('>'):
            n=s[1:].split()[0]
            assert n not in d
            d[n]=[]
        else:
            d[n].append(s.strip().upper())
    return {n:''.join(v) for n,v in d.items()}

def runs(file, starts, intervals):
    """Decode delta as matched segments, clipping only columns inside a reference window."""
    with file.open() as f:
        next(f)
        assert next(f).strip()=='NUCMER'
        for line in f:
            if line.startswith('>'):
                chrom,query=line[1:].split()[:2]
                continue
            v=line.split()
            if len(v)!=7: continue
            a,b,c,d,err=map(int,v[:5])
            i=bisect.bisect_left(starts,a)
            if i==len(starts) or intervals[starts[i]][0]>b: continue
            direction=1 if c<=d else -1
            x,y=a,c
            matched=[]
            for row in f:
                g=int(row)
                if not g: break
                span=abs(g)-1
                if span: matched.append((x,x+span-1,y))
                x+=span+(g>0)
                y+=direction*(span+(g<0))
            if x<=b: matched.append((x,b,y))
            assert y+direction*(b-x)==d
            while i<len(starts) and intervals[starts[i]][0]<=b:
                lo=starts[i]
                hi,key=intervals[lo]
                clipped=[(max(lo,p),min(hi,z),q+direction*(max(lo,p)-p)) for p,z,q in matched if p<=hi and z>=lo]
                if clipped:
                    first=clipped[0][2]
                    p,z,last=clipped[-1]
                    last+=direction*(z-p)
                    yield key,query, min(first,last),max(first,last),'+' if direction==1 else '-',clipped[0][0]-lo,hi-clipped[-1][1]
                i+=1

def summary(aln):
    counts=Counter()
    for col in zip(*aln.values()):
        val=Counter(c for c in col if c in 'ACGT')
        counts['complete']+=sum(val.values())==len(col)
        counts['variable']+=len(val)>1
        counts['informative']+=sum(v>=2 for v in val.values())>=2
        counts['complete_variable']+=sum(val.values())==len(col) and len(val)>1
        counts['gaps']+=col.count('-')
    counts['length']=len(next(iter(aln.values())))
    return dict(counts)

def main():
    root=Path('run')
    dest=Path('check')
    dest.mkdir(exist_ok=True)
    p=root/'phylo'
    ids=['hg38','panTro6','gorGor6','rheMac10','mm39']
    rows=list(csv.DictReader((p/'loci.tsv').open(),delimiter='\t'))
    groups=defaultdict(dict)
    for r in rows:
        l,s=r['locus'],r['species']
        assert s not in groups[l]
        groups[l][s]=r
    seqs={}
    intervals={}
    cat={s:'' for s in ids}
    alen={}
    size=0
    parts=[]
    for l,g in groups.items():
        raw=fasta(p/'loci'/(l+'.fa'))
        aln=fasta(p/'loci'/(l+'.aln.fa'))
        assert set(g)==set(ids)==set(raw)==set(aln)
        assert len({len(v) for v in aln.values()})==1
        ref=g['hg38']
        a,b=int(ref['start']),int(ref['end'])
        assert b-a+1==1000 and a not in intervals
        intervals[a]=(b,l)
        length=len(aln['hg38'])
        parts.append((l,size+1,size+length))
        size+=length
        for s in ids:
            t=g[s]
            seqs[l,s]=raw[s]
            assert len(raw[s])==int(t['length'])==int(t['end'])-int(t['start'])+1
            assert set(raw[s])<=set('ACGT') and aln[s].replace('-','')==raw[s]
            cat[s]+=aln[s]
    assert cat==fasta(p/'concat.aln.fa')
    assert parts==[(l,int(x),int(y)) for l,x,y in re.findall(r'charset (\w+) = (\d+)-(\d+);',(p/'partitions.nex').read_text())]
    stats=summary(cat)
    print('N_LOCI',len(groups),'N_SEQUENCES',len(rows),'STATS',stats)
    if (p/'bpp/loci.txt').exists():
        t=iter((p/'bpp/loci.txt').read_text().split())
        for l,i,j in parts:
            assert int(next(t))==len(ids) and int(next(t))==j-i+1
            for s in ids:
                name,seq=next(t),next(t)
                assert name==s+'^'+s and seq.upper()==cat[s][i-1:j]
        assert next(t,None)==None
        print('BPP records verified',len(rows))
    old_dup=(108479739,108480738)
    assert (old_dup[0] not in intervals or intervals[old_dup[0]][0]!=old_dup[1])
    if Path('initial').is_dir():
        before=list(csv.DictReader(Path('initial/loci.tsv').open(),delimiter='\t'))
        old={r['locus']:(int(r['start']),int(r['end'])) for r in before if r['species']=='hg38'}
        assert old['locus_0003']==old_dup
        now={(start,end) for start,(end,locus) in intervals.items()}
        removed=sorted(lid for lid,span in old.items() if span not in now)
        print('Previous windows excluded',removed)
        assert 'locus_0003' in removed
        if '--strict' in sys.argv:
            assert {'locus_0023','locus_0025','locus_0030'}<=set(removed)
    starts=sorted(intervals)
    assert all(intervals[i][0]<j for i,j in zip(starts,starts[1:]))
    results=[]
    per_species=[]
    for s in ids:
        hits=defaultdict(list)
        if s!='hg38':
            for key,q,a,b,st,x,y in runs(root/'pairs'/('hg38__'+s+'.filter.delta'),starts,intervals):
                hits[key].append((q,a,b,st,x,y))
        src=Path('x',s+'.fa')
        if src.exists():
            db=fasta(src)
        spans=[]
        for l,g in groups.items():
            t=g[s]
            q,a,b,st=t['sequence'],int(t['start']),int(t['end']),t['strand']
            if src.exists():
                dna=db[q][a-1:b]
                if st=='-': dna=dna.translate(str.maketrans('ACGT','TGCA'))[::-1]
                assert dna==seqs[l,s],(s,l)
            offset=0 if s=='hg38' else int(q.split('_')[1])
            spans.append((a+offset,b+offset,l))
            if s=='hg38': hits[l]=[(q,a,b,st,0,0)]
            opts=hits[l]
            assert opts,(l,s)
            best=min(opts,key=lambda z: (z[0]!=q or z[3]!=st,abs(a-z[1])+abs(b-z[2])))
            ok=best[:4]==(q,a,b,st)
            results.append(dict(locus=l,species=s,chr='chrX',start=a+offset,end=b+offset,strand=st,
                length=b-a+1,covering_blocks=len(opts),left_gap_bp=best[4],right_gap_bp=best[5],
                clipped_start=best[1]+offset,clipped_end=best[2]+offset,match=int(ok)))
        if src.exists(): del db
        spans.sort()
        sep=[b[0]-a[1]-1 for a,b in zip(spans,spans[1:])]
        rows1=[z for z in results if z['species']==s]
        lengths=[z['length'] for z in rows1]
        info=dict(species=s,records=len(lengths),reverse=sum(z['strand']=='-' for z in rows1),
                  min_bp=min(lengths),median_bp=statistics.median(lengths),max_bp=max(lengths),
                  min_spacing=min(sep) if sep else None,overlaps=sum(x<0 for x in sep),
                  multiple_hits=sum(z['covering_blocks']>1 for z in rows1),boundary_disagreement=sum(not z['match'] for z in rows1),
                  fasta_verified=src.exists())
        per_species.append(info)
        print('PER_SPECIES',info)
    for key,out in [('intervals',results),('coverage',per_species)]:
        with (dest/(key+'.tsv')).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(out[0]),delimiter='\t')
            w.writeheader()
            w.writerows(out)
    print('BOUNDARY_CASES',[z for z in results if not z['match']])
    invalid={z['locus'] for z in results if not z['match'] or z['covering_blocks']!=1 or z['left_gap_bp'] or z['right_gap_bp']}
    if '--strict' in sys.argv:
        assert len(groups)==50 and not invalid, (len(groups),invalid)
        assert all(not r['overlaps'] and r['min_spacing']>=1000 for r in per_species)
    else:
        assert len(groups)==50 and all(not r['multiple_hits'] and not r['boundary_disagreement'] for r in per_species)
    print('EXCLUDED from sensitivity analysis',sorted(invalid))
    # Optional downstream sensitivity analysis. Use only five-way ACGT columns.
    cleaned={s:[] for s in ids}
    kept=0
    with (dest/'retained.tsv').open('w') as out:
        out.write('locus\tstart\tend\n')
        for l,a,b in parts:
            if l in invalid: continue
            old=kept
            for i in range(a-1,b):
                if not all(cat[s][i] in 'ACGT' for s in ids): continue
                for s in ids: cleaned[s].append(cat[s][i])
                kept+=1
            if kept>old: out.write(f'{l}\t{old+1}\t{kept}\n')
    cleaned={s:''.join(v) for s,v in cleaned.items()}
    if kept:
        (dest/'complete.fa').write_text(''.join('>'+s+'\n'+v+'\n' for s,v in cleaned.items()))
    print('COMPLETE_AFTER_ENDPOINT_QC',summary(cleaned))
    (dest/'metrics.json').write_text(json.dumps(dict(stats=stats,species=per_species,excluded=sorted(invalid),cleaned=summary(cleaned)),indent=2))
if __name__=='__main__': main()
