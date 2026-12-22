#!/usr/bin/env python3
"""Overlay the selected human windows on the independently constructed chromosome map."""
from pathlib import Path
import sys,csv,collections
from chains import read,write
raw,data,atlas,dest=map(Path,sys.argv[1:5])
dest.mkdir(parents=True,exist_ok=True)
chrom={(r['code'],r['chromosome']):r['sequence'] for r in read(atlas/'chromosomes.tsv')}
by_chr=collections.defaultdict(list)
blocks=collections.defaultdict(dict)
taxa=[r['code'] for r in read(atlas/'panel.tsv')]
for r in read(atlas/'segments.tsv'):
    b,t=r['block'],r['code']
    x,y=int(r['start']),int(r['end'])
    blocks[b][t]=(r['seq'],x,y,r['strand'])
    if t=='Hsap':by_chr[r['seq']].append((x,y,b))
assert len(taxa)==12 and all(len(v)==12 for v in blocks.values())
panels=[r['panel'] for fn in ('summary.tsv','group_summary.tsv') for r in read(data/fn)]
locations={g:read(data/g/'loci.tsv') for g in panels}
keys={r['anchor'] for v in locations.values() for r in v}
maps={}
for t in taxa:
    f,=raw.rglob(t+'.anchors.tsv')
    with open(f) as inp:
        maps[t]={r['key']:r for r in csv.DictReader(inp,delimiter='\t') if r['key'] in keys}
details=[];stats=[];exceptions=[]
for g,locs in locations.items():
    counts=collections.Counter()
    for r in locs:
        k=r['anchor'];q=chrom['Hsap',r['chr']]
        start,end=int(r['start1']),int(r['end1'])
        assert start==int(k.split('_')[1])+1050 and end-start==899
        b=[i for u,v,i in by_chr[q] if u<=start and end<=v]
        assert len(b)<=1
        if not b:continue
        b=b[0];counts['covered']+=1
        same=[];missing=[];other=[]
        for t in taxa:
            a=maps[t].get(k)
            if not a:missing.append(t);continue
            seq,x,y,sign=blocks[b][t]
            # Midpoint of the aligned portion of the full query. Only a spatial consistency check.
            mid=(int(a['qs'])+int(a['qe']))/2
            if seq==a['q'] and sign==a['strand'] and x<=mid<=y:same.append(t)
            else:
                other.append(t)
                offset=min(0,mid-x)+max(0,mid-y) if a['q']==seq else 'NA'
                ex=[g,k,t,b,seq,x,y,sign,a['q'],a['qs'],a['qe'],a['strand'],offset,a['identity_pct'],a['mapq']]
                exceptions.append(ex)
                print('VERIFY exception',*ex)
        assert 'Hsap' in same
        counts['checked']+=11-len(missing)
        counts['consistent']+=len(same)-1
        counts['complete']+=int(len(same)==12)
        counts['mismatch']+=bool(other)
        details.append([g,k,b,len(same),','.join(missing) or '-',','.join(other) or '-'])
    row=[g,len(locs)]+[counts[x] for x in ('covered','checked','consistent','complete','mismatch')]
    stats.append(row);print('MAP',*row)
write(dest/'spatial.tsv','panel loci in_12way nonhuman_examined concordant all_12_consistent loci_with_mismatch',stats)
write(dest/'spatial_loci.tsv','panel anchor block consistent_including_Hsap missing mismatched',details)
write(dest/'exceptions.tsv','panel anchor code block expected_seq start end sign mapped_seq qs qe strand outside_bp identity_pct mapq',exceptions)
