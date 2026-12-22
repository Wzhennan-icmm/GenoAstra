#!/usr/bin/env python3
"""Visualise between-chain variation without averaging the chains."""
from pathlib import Path
import sys,csv,xml.etree.ElementTree as ET
sys.path.insert(0,str(Path('scripts').resolve()))
import mumsyn as ga
report=Path(sys.argv[1])
def read(name):
    with (report/(name+'.tsv')).open() as f:return list(csv.DictReader(f,delimiter='\t'))
data=read('summary')
sequence=['joint72','joint144','joint216','joint151']+[g+str(i) for g in ('gibbon','papionini','platyrrhini') for i in range(1,4)]
assert [r['panel'] for r in data]==sequence
focal={(r['panel'],r['label']):r for r in read('focal')}
ink='#122D40';muted='#45606D';rule='#D3DFE4';teal='#006E67';light='#F1F6F8'
colors=['#165C96','#D96125','#008174','#88579B']
title='Do additional loci bring the BPP chains into agreement?'
w,h=1620,1230
svg=ga.SVG(w,h,title)
def txt(x,y,s,size=20,align='start',color=ink,bold=False):
    svg.text(x,y,str(s),size=size,anchor=align,color=color,weight='bold' if bold else 'normal')
def rect(x,y,w,h,c):
    svg.add(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{c}"/>')
def line(x,y,u,v,c=rule,width=1):
    svg.add(f'<path d="M{x},{y} L{u},{v}" stroke="{c}" stroke-width="{width}" fill="none"/>')
def dot(x,y,c,r=5.8):
    svg.add(f'<circle cx="{x:.3f}" cy="{y}" r="{r}" fill="{c}" stroke="#fff" stroke-width="0.9"/>')
rect(0,0,w,h,'#FFFFFF')
txt(36,42,'GenoAstra',24,color=teal,bold=True)
txt(36,91,title,41,bold=True)
txt(36,129,'Each sample adds loci to the preceding set, except the 151-locus subset screened against the 12-genome map.',23,color=muted)
line(36,155,w-36,155)
txt(36,198,'A    Largest difference in clade frequency between chains',28,bold=True)
txt(36,231,'A shorter bar indicates closer agreement. The two columns on the right compare entire trees.',21,color=muted)
def axes(x,y,dx,yend):
    for k in range(5):
        p=x+dx*k/4
        line(p,y+10,p,yend)
        txt(p,y,['0','0.25','0.50','0.75','1'][k],18,'middle',muted)
txt(36,271,'Sample',20,color=muted,bold=True)
txt(370,271,'Loci',20,'end',muted,True)
txt(1235,271,'Difference',20,'end',muted,True)
txt(1396,271,'Mode RF',20,'end',muted,True)
txt(1552,271,'Tree TV',20,'end',muted,True)
for i in (3,4,5,6,10,11,12):
    rect(36,282+30*i,w-72,30,'#FFF1DF' if i==3 else light)
axes(421,271,656,672)
for i,r in enumerate(data):
    y=298+30*i
    label={0:'All 55 species',3:'12-way subset¹',4:'Gibbons + human',7:'Papionini',10:'New World monkeys + human'}.get(i)
    if label:txt(42,y+6,label,19,bold=True)
    txt(370,y+6,r['loci'],20,'end')
    v=float(r['max_clade_range'])
    rect(421,y-6,v*656,12,'#BE541D' if i==3 else teal if i<3 else '#266A91')
    txt(1235,y+6,f'{v:.3f}',20,'end',bold=True)
    txt(1396,y+6,r['max_RF_modes'],20,'end')
    txt(1552,y+6,format(float(r['max_TV']),'.3f'),20,'end')
line(36,690,w-36,690)
txt(36,734,'B    Frequency of a focal clade in each chain',28,bold=True)
for i,c in enumerate(colors):
    x=959+i*157
    dot(x,725,c,7.6)
    txt(x+17,732,'Chain '+str(i+1),20)
groups=[
    ('Gibbons','gibbon','Nomascus_Symphalangus','Nomascus + Symphalangus'),
    ('Papionini','papionini','kindae_ursinus','Papio kindae + P. ursinus'),
    ('New World monkeys','platyrrhini','Aotus_cebines','Aotus + Cebus + Saimiri')]
for j,(name,g,k,clade) in enumerate(groups):
    x=36+526*j
    txt(x,781,name,24,bold=True)
    txt(x,814,clade,21,color=teal)
    txt(x,856,'Loci',18,color=muted)
    axes(x+72,856,398,1033)
    for level in range(1,4):
        r=focal[g+str(level),k]
        y=892+56*(level-1)
        txt(x,y+6,r['loci'],20,bold=True)
        line(x+72,y,x+470,y)
        values=[float(r['PP'+str(t)]) for t in range(1,5)]
        assert abs(max(values)-min(values)-float(r['range']))<1e-6
        line(x+72+398*min(values),y,x+72+398*max(values),y,'#93A8B1',3.5)
        for a,v in enumerate(values):
            dot(x+72+398*v,y+(a-1.5)*10.5,colors[a],5.6)
line(36,1054,w-36,1054)
txt(36,1092,'¹ All 55 species remain in this subset. Each locus has a consistent position and orientation in the 12 genomes used for the map.',20,color=muted)
txt(36,1127,'A uses rooted clades sampled in at least 5% of one chain. Mode RF is the largest unrooted Robinson–Foulds distance between modes.',20,color=muted)
txt(36,1162,'Tree TV is the largest total variation distance between sampled rooted topology distributions. Both maxima compare pairs of chains.',20,color=muted)
txt(36,1197,'Each 55-species panel has two chains of 5,000 draws. Each smaller panel has four chains of 20,000 draws. Chains were kept separate.',20,color=muted)
svg.save(str(report/'stability.svg'))
ET.parse(report/'stability.svg')
