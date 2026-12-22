#!/usr/bin/env python3
"""Render empirical plots through the GenoAstra SVG writer. Run from the repository root."""
from pathlib import Path
import collections,sys,itertools,math
from score import ct,sig,graph
from drawing import Figure,ink,slate,light,teal,gold,blue,purple
from design import outgroups,groups,panel
from map import inventory
labels={t:r['species'].replace('_',' ') for (g,t),r in inventory().items()}
labels.update({'DH79':'Hybrid DH79','COP':'Hybrid COP'})
def abbr(t):
    w=labels[t].split()
    return w[0][0]+'. '+w[1]
def n(x,d=3):return ('%+.*f'%(d,float(x))).replace('-','−')
color=[teal,gold]
dim='#F1F6F7';pale='#E3F1F1'
def compare(src,dst):
    f=Figure(1600,1085,'GENOASTRA    /    CASE 03                                      SITE PATTERNS     •     01',
             'Does the same sharing pattern persist across outgroups?',
             'Each row changes only the outgroup. Two assemblies of one ingroup species are compared at the same callable sites.')
    results=ct.read(src/'outgroups.tsv')
    for i,g in enumerate(groups):
        off=48+i*780
        f.txt(off,187,['A    Southern baboons','B    Crested gibbons'][i],27,ink,b=True)
        f.txt(off,224,['P. ursinus   /   P. kindae   /   P. cynocephalus','N. siki   /   N. gabriellae   /   N. concolor'][i],21,slate,i=True)
        for j,t in enumerate([['1002','PD_0213'],['KIZ-2021_17','PD_0099']][i]):
            f.dot(off+10+210*j,261,7,color[j])
            f.txt(off+26+210*j,268,t,19,color[j],b=True)
        f.txt(off+692,268,'Holm P < 0.05',17,slate,a='end')
        left=off+202;right=off+570
        x=lambda z:left+(right-left)*(float(z)+.30)/.4
        f.txt(off,320,'Outgroup',17,slate,b=True)
        f.txt(off+646,319,'All   /   Tv',17,slate,a='middle',b=True)
        for j,o in enumerate(outgroups[g]):
            y=360+j*40
            if j%2==0:f.box(off-6,y-19,734,39,dim)
        for z in (-.3,-.2,-.1,0,.1):
            f.line(x(z),331,x(z),901,slate if z==0 else light,1.7)
            f.txt(x(z),320,'0' if not z else n(z,1),17,slate,a='middle')
        for j,o in enumerate(outgroups[g]):
            y=360+j*40
            f.txt(off,y+6,abbr(o),17,ink,i=True)
            for k,assembly in enumerate(('primary','switch')):
                select={r['mask']:r for r in results if r['group']==g and r['panel']==assembly and r['O']==o}
                r=select['all'];h=y+(-6 if k==0 else 6)
                d=float(r['D']);s=1.96*float(r['SE_chr'])
                f.line(x(d-s),h,x(d+s),h,color[k],2.1)
                f.dot(x(d),h,5,color[k])
                for a,m in enumerate(['all','tv']):
                    ok=float(select[m]['holm'])<.05
                    f.dot(off+624+44*a,h,4,color[k] if ok else '#FFFFFF',color[k])
        for k,assembly in enumerate(('primary','switch')):
            vals=[r for r in results if r['group']==g and r['panel']==assembly and r['mask']=='all']
            m=sum(float(r['holm'])<.05 for r in vals)
            f.txt(off+8,944+29*k,['Primary','Alternate'][k],19,color[k],b=True)
            f.txt(off+142,944+29*k,'D   '+n(min(float(r['D']) for r in vals))+' to '+n(max(float(r['D']) for r in vals)),19,ink)
            f.txt(off+705,944+29*k,f'{m} / {len(vals)} pass',19,color[k],a='end',b=True)
    f.line(799,165,799,981)
    f.line(40,994,1560,994)
    f.txt(44,1030,'Points show D with ±1.96 chromosome jackknife SE. Negative D favors P1–P3 sharing over P2–P3 for the ordering above.',19,slate)
    f.txt(44,1061,'Filled circles at right pass the chromosome sign test after Holm correction across 50 tests per mask. Tv denotes transversions.',19,slate)
    f.save(dst/'sharing.svg')
