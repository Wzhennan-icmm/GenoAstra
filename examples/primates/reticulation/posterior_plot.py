#!/usr/bin/env python3
"""Compare unconstrained species topologies, MSC discordance and conditional pulse evidence."""
import sys,math,itertools,csv
from pathlib import Path
from bpp import design,ct
from drawing import Figure,ink,teal,gold,blue,slate,light
def make(src,dst):
    panels={r['panel']:r for r in ct.read(src/'bpp_summary.tsv')}
    chains=ct.read(src/'bpp_chains.tsv')
    fits={(r['panel'],r['model']):r for r in ct.read(src/'bpp_fits.tsv')}
    evidence={(r['panel'],r['model']):r for r in ct.read(src/'bpp_intervals.tsv') if float(r['eps'])==.05}
    assert len(panels)==18 and len(chains)==72 and len(fits)==72 and len(evidence)==54
    f=Figure(1750,1020,'GENOASTRA    /    CASE 03                                      BPP     •     04',
          'Does the evidence replicate across loci?',
          'Each triplet has two non-overlapping draws of 100 windows. Within every pair of columns the first draw is on the left.')
    f.txt(45,198,'Guide    ((X, Y), Z)',23,ink,b=True)
    f.txt(45,238,'X',18,slate,b=True);f.txt(168,238,'Y',18,slate,b=True);f.txt(291,238,'Z',18,slate,b=True)
    for a,b in [(596,'A01   /   Modal pair'),(898,'MSC'),(1130,'Z → Y'),(1360,'Y → Z'),(1590,'Z → Y')]:
        f.txt(a,198,b,22,ink,'middle',True)
    for a,b in [(596,'Pair and frequency'),(898,'Discordance'),(1130,'Beta(1, 1)'),(1360,'Beta(1, 1)'),(1590,'Beta(1, 4)')]:
        f.txt(a,238,b,18,slate,'middle')
    def cell(x,y,w,content,fg=ink,bg='#EFF4F6',bold=False):
        f.box(x-w/2,y,w,51,bg)
        f.txt(x,y+33,content,19,fg,'middle',bold)
    order=['south','south2','southAlt','north','north2','white','white2','whiteAlt','buff']
    for i,what in enumerate(order):
        y=265+56*i+(24 if i>=5 else 0)
        if i==5:f.line(40,y-15,1710,y-15)
        ts=design[what][1].split()
        for j,t in enumerate(ts):f.txt(45+123*j,y+33,t,21,ink,b=True)
        for m,p in enumerate(['A','B']):
            tag=what+'_'+p
            z=[r for r in chains if r['panel']==tag]
            ok=panels[tag]['status']=='passes_screen'
            status=panels[tag]['status']
            if status in ('passes_screen','concentrated','invariant'):
                tree=ct.parse(z[0]['mode'])
                pair,=[c.leaves() for c in tree.children if c.children]
                pp=sum(float(r['mode_frequency']) for r in z)/4
                label=''.join(t for x,t in zip(ts,'XYZ') if x in pair)+'  %.2f'%pp
                if not ok:label+='*'
            else:label='—'
            cell(511+170*m,y,164,label,ink,'#EBF3FA' if ok else '#F0F1F2',True)
            r=fits[tag,'MSC'];x=r['median']
            cell(843+110*m,y,104,'—' if x=='NA' else '%.2f'%float(x))
            for j,k in enumerate(['forward','reverse','prior']):
                r=evidence[tag,k]
                if r['adequate']=='1':
                    v=float(r['BF_gt_vs_le'])
                    intensity=min(1,abs(math.log(v,2))/3)
                    c=teal if v>1 else gold
                    bg='#' + ''.join('%02X'%round((1-intensity)*247+intensity*int(c[h:h+2],16)) for h in (1,3,5))
                    cell(1075+230*j+110*m,y,104,f'{v:.2f}' if v<100 else f'{v:.2g}',ink if intensity<.67 else 'white',bg,True)
                else:cell(1075+230*j+110*m,y,104,'—' if r['scalars_pass']=='0' else '·',slate,'#F2F1F0',True)
    f.line(40,812,1710,812)
    f.txt(43,851,'A01 shows the most frequent sister pair and its mean frequency across four chains. MSC shows median predicted gene discordance.',19,slate)
    f.txt(43,889,'Pulse columns give the Bayes factor for φ > 0.05 versus φ ≤ 0.05 within the specified MSci history. Teal favors larger φ and rust favors smaller φ.',19,slate)
    f.txt(43,927,'An em dash marks a failed chain screen. A dot marks insufficient tail sampling. An asterisk indicates concentrated or invariant topology draws.',19,slate)
    f.txt(43,966,'Arrows specify the models we tested. The odds updates are conditional on each model and cannot be compared as a direction test.',19,slate)
    f.save(dst/'bpp.svg')
if __name__=='__main__':make(*map(Path,sys.argv[1:]))
