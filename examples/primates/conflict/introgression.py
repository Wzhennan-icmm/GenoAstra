#!/usr/bin/env python3
"""Screen fixed quartet hypotheses for asymmetric sharing in assembled primate sequences.

Usage: python3 introgression.py data analysis/flow --check validation/data/all
Requires Python 3.9+, no third-party modules. The optional check removes overlap
with the corresponding group alignment, including sub-3-kb start separations.

Each assembly contributes a single called base. Counts use two alleles in a 2:2
pattern with the outgroup base called A. Under ((P1,P2),P3), positive D indicates
more P2-P3 sharing. A failure of symmetry alone cannot identify introgression,
its direction, or an admixture fraction. See Durand et al., doi:10.1093/molbev/msr048.
"""
import argparse
import csv
import itertools
import math
from collections import Counter
from pathlib import Path


def guides():
    # Fix P1,P2 before counting. Competing resolutions are reported separately.
    # Generic gibbon tree: Wang et al. (2026), doi:10.1016/j.cell.2025.10.016.
    # Hylobates hypotheses: Sundaic pairings discussed in PMC8405704.
    # Nomascus and the southern Papio pairing follow the earlier 256-window tree.
    # Papio north/south hypothesis: Rogers et al., doi:10.1126/sciadv.aau6947.
    # These guides are working hypotheses and can be wrong.
    for a,b,c in [('Hleu','Ssyn','Nleu'),('Hleu','Ssyn','Hmol'),
                  ('Hleu','Nleu','Hmol'),('Ssyn','Nleu','Hmol')]:
        yield 'gibbon_genera',a,b,c,'Hsap'
    for a,b in [('Hagi','Hmue'),('Hklo','Hmol')]:
        for c in ('Hagi','Hmue','Hklo','Hmol','Hpil'):
            if c not in (a,b):
                yield 'Hylobates',a,b,c,'Nleu'
    for a,b in itertools.product(('Hagi','Hmue'),('Hklo','Hmol')):
        yield 'Hylobates',a,b,'Hpil','Nleu'
    for c in ('Ngab','Ncon'):
        yield 'Nomascus','Nleu','Nsik',c,'Hmol'
    for a in ('Nleu','Nsik'):
        yield 'Nomascus',a,'Ngab','Ncon','Hmol'
    for c in ('Pcyn','Pkin','Purs'):
        yield 'Papio','Pham','Panu',c,'Late'
    for a,b in [('Purs','Pkin'),('Purs','Pcyn'),('Pcyn','Pkin')]:
        for c in ('Panu','Pham'):
            yield 'Papio',a,b,c,'Late'
    yield 'Papio','Purs','Pkin','Pcyn','Late'


def expanded():
    # Hypotheses for taxa added after the initial screen. Report all rotations.
    for group,tips,order,o in [
        ('Papio','Panu Ppap Pham Pkin Pcyn Purs',
         ['Panu Ppap','Pcyn Purs','Panu Ppap Pham','Pkin Pcyn Purs'],'Late'),
        ('Nomascus','Nleu Nsik Ncon Ngab Nann',
         ['Nleu Nsik','Ngab Nann','Nleu Nsik Ncon'],'Hmol')]:
        for trio in itertools.combinations(tips.split(),3):
            for clade in order:
                pair=[t for t in trio if t in clade.split()]
                if len(pair)==2:break
            assert len(pair)==2
            yield group,*pair,next(t for t in trio if t not in pair),o

def tsv(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def alignment(folder):
    records={r['species']:r['code'] for r in tsv(folder/'taxa.tsv')}
    seq={}
    with (folder/'alignment.fa').open('rb') as f:
        for line in f:
            if line.startswith(b'>'):
                t=records[line[1:].split()[0].decode()]
                assert t not in seq
                seq[t]=bytearray()
            else:
                seq[t].extend(line.strip().upper())
    rows=tsv(folder/'loci.tsv')
    end=0
    for r in rows:
        assert int(r['concat_start1'])==end+1
        end+=int(r['length'])
        assert int(r['concat_end1'])==end
    assert len({r['anchor'] for r in rows})==len(rows)
    assert all(len(s)==end for s in seq.values()) and set(seq)==set(records.values())
    return {t:bytes(s) for t,s in seq.items()},rows


def independent(rows,previous):
    # Exclude any overlap of the original 3-kb query, prior to column masking.
    positions=[tuple(map(int,r['anchor'][3:].split('_'))) for r in previous]
    def keep(key):
        c,s=map(int,key[3:].split('_'))
        return all(a!=c or abs(s-b)>=3000 for a,b in positions)
    return [r for r in rows if keep(r['anchor'])]


def patterns(a,b,c,o):
    # A valid informative site matches exactly one ingroup species to the outgroup.
    # A and B are states, not literal nucleotides.
    nucleotides={65,67,71,84}
    purines={65,71}
    n=0
    ab=ba=bb=tvab=tvba=tvbb=0
    for x,y,z,t in zip(a,b,c,o):
        if x not in nucleotides or y not in nucleotides or z not in nucleotides or t not in nucleotides:
            continue
        n+=1
        if x==y==z==t:
            continue
        if x==t and y==z:
            ab+=1
            tvab+=(y in purines)!=(t in purines)
        elif y==t and x==z:
            ba+=1
            tvba+=(x in purines)!=(t in purines)
        elif z==t and x==y:
            bb+=1
            tvbb+=(x in purines)!=(t in purines)
    return n,(ab,ba,bb),(tvab,tvba,tvbb)


def exact(delta):
    # Enumerate all chromosome-wise exchanges of P1 and P2 by dynamic programming.
    # This conditional test requires independent, sign-symmetric chromosome scores.
    # Zero scores cancel identically in numerator and denominator.
    hist=Counter({0:1})
    for x in delta:
        if x:
            new=Counter()
            for val,m in hist.items():
                new[val+x]+=m
                new[val-x]+=m
            hist=new
    return sum(v for k,v in hist.items() if abs(k)>=abs(sum(delta)))/sum(hist.values())


def contrast(records,mode,rotation,blocks=None):
    # Record order for ((P1,P2),P3): 23 (ABBA), 13 (BABA), 12 (BBAA).
    # Rotations swap P2/P3, then cycle (P2,P3,P1), preserving the outgroup.
    index=[(0,1,2),(0,2,1),(1,2,0)][rotation]
    x,y,z=index
    per_chr={}
    active=0
    for chrom,n,all_sites,tv in records:
        count=tv if mode=='tv' else all_sites
        vals=per_chr.setdefault(chrom,[0,0,0,0,0])
        vals[0]+=1
        vals[1]+=n
        vals[2]+=count[x]
        vals[3]+=count[y]
        vals[4]+=count[z]
        active+=int(count[x]+count[y]>0)
    if blocks is not None:
        blocks.update(per_chr)
    k=len(per_chr)
    assert k>=2
    nloc,callable_bp,a,b,c=map(sum,zip(*per_chr.values()))
    delta=[v[2]-v[3] for v in per_chr.values()]
    discord=a+b
    d=(a-b)/discord if discord else None
    informative=sum(u+v>0 for _,_,u,v,_ in per_chr.values())
    loo=[]
    se=lo=hi=zscore=p=None
    if informative>=2:
        for _,_,u,v,_ in per_chr.values():
            loo.append(((a-u)-(b-v))/(discord-u-v))
        avg=sum(loo)/k
        se=math.sqrt((k-1)/k*sum((u-avg)**2 for u in loo))
        lo,hi=min(loo),max(loo)
        if se>1e-14:
            zscore=d/se
            p=math.erfc(abs(zscore)/math.sqrt(2))
    return dict(loci=nloc,callable_bp=callable_bp,ABBA=a,BABA=b,BBAA=c,
                discordant_sites=discord,discordant_loci=active,chromosomes=k,
                discordant_chr=informative,nonzero_delta_chr=sum(x!=0 for x in delta),
                guide_strict_plurality=int(c>max(a,b)),
                D=d,SE_chr=se,Z=zscore,p_normal=p,loo_min=lo,loo_max=hi,p_flip=exact(delta))


def holm(rows,src,dest):
    # Use full family size, counting any untestable rows as p=1.
    running=0.
    for i,r in enumerate(sorted(rows,key=lambda a:a[src] if a[src] is not None else 1)):
        if r[src] is not None:
            running=max(running,min(1.,(len(rows)-i)*r[src]))
            r[dest]=running
        else:
            r[dest]=None


def fmt(x):
    if x is None:
        return 'NA'
    if isinstance(x,float):
        return f'{x:.9g}'
    return str(x)


def save(out,name,rows):
    keys=list(rows[0].keys())
    with (out/(name+'.tsv')).open('w') as f:
        print(*keys,sep='\t',file=f)
        for r in rows:
            assert r.keys()==rows[0].keys()
            print(*(fmt(r[k]) for k in keys),sep='\t',file=f)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('data',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--check',type=Path,help='Separate 384-window panel with loci.tsv, taxa.tsv and alignment.fa')
    p.add_argument('--expanded',action='store_true',help='Use additional genomes with all 6 Papio and 5 Nomascus')
    args=p.parse_args()
    assert patterns(b'AAGG-',b'GCAA-',b'GAGG-',b'AAAG-')[0]==4
    assert patterns(b'AAGG-',b'GAGA-',b'GGAG-',b'AAAA-')[1]==(1,1,1)
    assert exact([1,2,3])==0.25
    args.out.mkdir(parents=True,exist_ok=True)
    data={tag:alignment(args.data/tag) for tag in ['gibbon3','papionini3']}
    if args.expanded:
        assert not args.check
        assert {'Ppap','Tgel'}<=data['papionini3'][0].keys() and 'Nann' in data['gibbon3'][0]
    if args.check:
        seq,rows=alignment(args.check)
        for tag in list(data):
            sub=independent(rows,data[tag][1])
            data[tag+'_extra']=(seq,sub)
            print('VERIFY',tag,'other windows',len(sub),'overlap excluded',len(rows)-len(sub))
    primary=[];alternative=[];sensitivity=[];blocks=[];locus=[]
    seen=set()
    for j,(group,a,b,c,o) in enumerate(expanded() if args.expanded else guides(),1):
        ident=('E' if args.expanded else 'Q')+f'{j:02d}'
        base='papionini3' if group=='Papio' else 'gibbon3'
        assert len(set((a,b,c,o)))==4 and frozenset((a,b,c)) not in seen
        seen.add(frozenset((a,b,c)))
        tests=[('main',base,(a,b,c,o))]
        if group=='gibbon_genera':
            rep={'Hmol':'Hagi','Nleu':'Ngab'}
            tests.append(('replace_representatives',base,tuple(rep.get(t,t) for t in (a,b,c,o))))
        else:
            out={'Hylobates':'Hleu','Nomascus':'Ssyn','Papio':'Mmul'}[group]
            if args.expanded and group=='Papio':out='Tgel'
            tests.append(('replace_outgroup',base,(a,b,c,out)))
        if args.check:
            tests.append(('other_windows',base+'_extra',(a,b,c,o)))
        for treatment,panel,tips in tests:
            seq,rows=data[panel]
            aa,bb,cc,oo=tips
            desc=dict(id=ident,group=group,panel=panel,analysis=treatment,P1=aa,P2=bb,P3=cc,O=oo)
            records=[]
            for r in rows:
                start,end=int(r['concat_start1'])-1,int(r['concat_end1'])
                n,u,v=patterns(*(seq[t][start:end] for t in tips))
                records.append((r['chr'],n,u,v))
                if treatment=='main':
                    locus.append(dict(id=ident,anchor=r['anchor'],chr=r['chr'],callable_bp=n,
                                      ABBA=u[0],BABA=u[1],BBAA=u[2],tv_ABBA=v[0],tv_BABA=v[1],tv_BBAA=v[2]))
            if treatment!='main':
                sensitivity.append(dict(desc,**contrast(records,'all',0)))
                continue
            table={}
            row=dict(desc,**contrast(records,'all',0,table))
            primary.append(row)
            for ch,(nl,bp,x,y,z) in table.items():
                blocks.append(dict(id=ident,chr=ch,loci=nl,callable_bp=bp,ABBA=x,BABA=y,BBAA=z))
            sensitivity.append(dict(desc,analysis='transversions',**contrast(records,'tv',0)))
            ps=[row['p_flip']]
            for k,(t1,t2,t3) in enumerate(((a,c,b),(b,c,a)),1):
                alt=dict(desc,analysis='alternate_guide',P1=t1,P2=t2,P3=t3,**contrast(records,'all',k))
                alternative.append(alt)
                ps.append(alt['p_flip'])
            # Intersection-union test: require asymmetry even for the least
            # discordant of the three possible sister-pair hypotheses.
            row['p_any_guide']=max(ps)
    assert len(primary)==(30 if args.expanded else 28)
    holm(primary,'p_flip','holm_flip')
    holm(primary,'p_normal','holm_normal')
    holm(primary,'p_any_guide','holm_any_guide')
    for rows in [alternative,sensitivity]:
        for analysis in sorted({r['analysis'] for r in rows}):
            holm([r for r in rows if r['analysis']==analysis],'p_flip','holm_flip')
    for name,rows in [('primary',primary),('alternatives',alternative),('sensitivity',sensitivity),
                      ('chromosomes',blocks),('per_locus',locus)]:
        save(args.out,name,rows)
    print('PASS patterns',len(primary),'adjusted asymmetries',sum(r['holm_flip']<.05 for r in primary),
          'all guides',sum(r['holm_any_guide']<.05 for r in primary))
    for r in primary:
        print('DTEST',*(fmt(r[k]) for k in ('id','group','P1','P2','P3','O','ABBA','BABA','BBAA','D',
              'SE_chr','p_flip','holm_flip','holm_any_guide')))


if __name__=='__main__':
    main()
