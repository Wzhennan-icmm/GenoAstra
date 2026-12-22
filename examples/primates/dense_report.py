#!/usr/bin/env python3
"""Check and plot the independent 3 kb human chromosome 1 tiling run."""
from collections import Counter
from pathlib import Path
import csv,gzip,sys,html
from xml.etree import ElementTree as ET
# A long chain may list tens of thousands of window identifiers.
csv.field_size_limit(8*1024*1024)
root=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
panel=list(csv.DictReader(open(Path(__file__).with_name('panel.tsv')),delimiter='\t'))
N=248956422
def qpath(name):
    p=list(root.rglob(name))
    if len(p)!=1:raise ValueError(str(p))
    return p[0]
def read(code,kind):
    with gzip.open(qpath(code+'.'+kind+'.tsv.gz'),'rt') as f:
        yield from csv.DictReader(f,delimiter='\t')
def cell(k):return (int(k.split('_')[1])-1)//1000000
def writer(name,fields):
    w=csv.writer(open(out/name,'w'),delimiter='\t',lineterminator='\n')
    w.writerow(fields.split())
    return w
keys={a['key'] for a in read('Hsap','anchors')}
ref=Counter(cell(k) for k in keys)
stats=writer('summary.tsv','code species assembly windows eligible blocks forward_blocks reverse_blocks chained anchored_reference_bp target_sequences distinct_chr1_cells')
permb=writer('tiles_1Mb.tsv','code start1 end1 human_pass eligible chained_plus chained_minus')
targets=writer('targets.tsv','code sequence length chained plus minus')
dest=gzip.open(out/'blocks.tsv.gz','wt')
merged=csv.writer(dest,delimiter='\t',lineterminator='\n')
fields="r rs re q qs qe strand n aligned idy keys".split()
merged.writerow(['code']+fields)
examples=['Ptro','Ggor','Pabe','Mmul','Nleu','Ssyn']
fig={};totals=[0]*4
for meta in panel:
    code=meta['code']
    qc=qpath(code+'.qc').read_text().split()
    lengths={};av={}
    for a in read(code,'anchors'):
        assert a['r']=='chr1' and a['key'] in keys and a['key'] not in av
        lengths[a['q']]=int(a['qlength'])
        av[a['key']]=(a['q'],a['strand'],int(a['re'])-int(a['rs'])+1)
    hits=Counter(cell(k) for k in av)
    which=Counter();bins=Counter();seqs=Counter();seen=set();bp=0
    bs=list(read(code,'blocks'))
    for b in bs:
        q=b['q'];strand=b['strand']
        assert int(b['qe'])<=lengths[q] and 1<=int(b['rs'])<=int(b['re'])<=N
        members=b['keys'].split(',')
        assert len(members)==int(b['n'])>=3
        for k in members:
            assert k not in seen and av[k][:2]==(q,strand)
            seen.add(k);bp+=av[k][2]
            bins[(cell(k),strand)]+=1
            which[q]+=1;seqs[(q,strand)]+=1
        merged.writerow([code]+[b[k] for k in fields])
    rev=sum(b['strand']=='-' for b in bs)
    assert list(map(int,qc[5:]))==[len(av),len(bs),len(seen),rev]
    stats.writerow([code,meta['species'],meta['accession'],len(keys),len(av),len(bs),len(bs)-rev,rev,len(seen),bp,len(which),len({cell(k) for k in seen})])
    if code!='Hsap':totals=[a+b for a,b in zip(totals,[len(av),len(bs),len(seen),int(len(bs)>0)])]
    for q,n in which.most_common():
        targets.writerow([code,q,lengths[q],n,seqs[(q,'+')],seqs[(q,'-')]])
    for i in range(249):permb.writerow([code,i*1000000+1,min((i+1)*1000000,N),ref[i],hits[i],bins[(i,'+')],bins[(i,'-')]])
    if code in examples:fig[code]=(meta['species'].replace('_',' '),lengths,bs,which)
    print("DENSE",code,len(av),len(bs),len(seen),len(which),which.most_common(3))
dest.close()
print('DENSE TOTAL excluding Hsap',totals)
s=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1600 1320" width="1600" height="1320"><rect width="1600" height="1320" fill="#fff"/>']
navy='#132D45';slate='#48657D';teal='#067E78';rust='#C45723'
def line(x,y,t,z=16,color=navy,bold=0,anchor='start',italic=0):
    s.append(f'<text x="{x}" y="{y}" font-family="Arial, sans-serif" font-weight="{700 if bold else 400}" text-anchor="{anchor}" font-size="{z}" fill="{color}" font-style="{"italic" if italic else "normal"}">{html.escape(str(t))}</text>')
def rect(x,y,w,h,c):
    s.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" fill="{c}"/>')
line(46,44,'GENOASTRA     /     PRIMATES     /     GRCh38',17,teal,1)
line(44,99,'Where do human chromosome 1 anchors map?',43,navy,1)
line(46,139,'Every comparison starts from the same 3 kb tiles. Target sequences run in their deposited orientation.',22,slate)
for x,c,t in [(46,teal,'Forward'),(204,rust,'Reverse'),(375,'#AABBC8','Sequence extent')]:
    rect(x,162,27,12,c);line(x+37,175,t,18,slate)
for i,code in enumerate(examples):
    name,lens,bs,cnt=fig[code]
    x=48+(i%2)*776;y=214+(i//2)*330;w=710
    keep=[k for k,n in cnt.most_common(4) if n>=.02*sum(cnt.values())]
    assert keep
    draw=[v for v in bs if v['q'] in keep and int(v['n'])>=4]
    rect(x,y,w,1,'#B9C9D1')
    line(x,y+38,name,25,navy,1,italic=1)
    line(x+w,y+37,f"{sum(int(v['n']) for v in draw):,} chained tiles shown",17,slate,anchor='end')
    line(x,y+75,'Human chr1',16,slate,1)
    line(x+w,y+75,'249 Mb',16,slate,anchor='end')
    scale=(w-16*(len(keep)-1))/sum(lens[k] for k in keep)
    offsets={};offset=x;yt=y+96;yb=y+236
    for index,q in enumerate(keep):
        offsets[q]=offset
        ln=lens[q]*scale
        rect(offset,yb,ln,9,'#AABBC8')
        line(offset+ln/2,yb+30+index%2*21,q,14,slate,anchor='middle')
        offset+=ln+16
    rect(x,yt-9,w,9,'#AABBC8')
    for v in draw:
        f=v['strand']=='+';c=teal if f else rust
        l=x+(int(v['rs'])-1)*w/N;r=x+int(v['re'])*w/N
        a=offsets[v['q']]+(int(v['qs'])-1)*scale;b=offsets[v['q']]+int(v['qe'])*scale
        rect(l,yt-9,max(.23,r-l),9,c);rect(a,yb,max(.23,b-a),9,c)
        if not f:a,b=b,a
        mid=yt+70
        s.append(f'<path d="M{l:.2f},{yt} C{l:.2f},{mid} {a:.2f},{mid} {a:.2f},{yb} H{b:.2f} C{b:.2f},{mid} {r:.2f},{mid} {r:.2f},{yt} Z" fill="{c}" fill-opacity="0.46"><title>{v["r"]} {v["rs"]}–{v["re"]} / {v["q"]} {v["qs"]}–{v["qe"]} / {v["n"]} tiles</title></path>')
line(46,1228,'Top four target sequences carrying ≥2% of chained tiles each. Ribbons show blocks of ≥4 tiles. Tables retain all blocks of ≥3 tiles.',19,slate)
line(46,1264,'Human and target rows are scaled separately. Block spans include gaps. Reversed alignments alone do not establish inversions.',19,slate)
s.append('</svg>')
(out/'ribbons.svg').write_text('\n'.join(s))
ET.parse(out/'ribbons.svg')
