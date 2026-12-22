#!/usr/bin/env python3
"""Report mixing and split replication as distinct quantities."""
import sys
from pathlib import Path
from conflict_trees import read
from drawing import Figure,ink,slate,light,teal,gold,blue,purple
root=Path(sys.argv[1])
local=read(root/'local/comparison.tsv')
full=read(root/'global/comparison.tsv')
f=Figure(1570,1880,'GENOASTRA    /    BPP DIAGNOSTICS                                        03     •     MULTISPECIES COALESCENT',
         'Do four chains agree on the same loci?',
         'Each pair of bars shows the largest between-chain gap and the largest within-chain half shift in rooted clade frequency.')
names={'genera':'Gibbon genera','Hylobates':'Hylobates','Nomascus':'Nomascus (4)','Nomascus5':'Nomascus (5)','Papio':'Papio (5)','Papio6':'Papio (6)','Macaca':'Macaca (3)','Macaca5':'Macaca (5)','Aotus':'Aotus placement'}
codes={'passes_screen':('Pass',teal),'discordant':('Fail',gold),'concentrated':('Conc.',slate),'invariant':('Fixed',purple)}
f.txt(42,180,'A    Local panels',24,b=True)
for x,c,t in [(490,blue,'Chain gap'),(708,gold,'Half shift')]:
    f.box(x,165,35,12,c);f.txt(x+46,178,t,18,slate,b=True)
f.txt(1520,178,'Numbers in parentheses count ingroup species.',18,slate,'end')
def pair(x,y,r):
    for step,tag,c in [(-6,'max_gap',blue),(6,'max_half',gold)]:
        v=float(r[tag]);h=y+step
        f.box(x,h-4,151,8,'#E1E9EE')
        f.box(x,h-4,v*151,8,c)
        f.line(x+7.55,h-5,x+7.55,h+5,slate,1)
        f.txt(x+207,h+5,f'{v:.3f}',13,ink,'end')
    t,c=codes[r['status']];f.txt(x+257,y+6,t,17,c,'middle',True)
for x,t in [(453,'Sample θ  ·  40k'),(790,'Integrate θ  ·  first 40k'),(1127,'Integrate θ  ·  200k')]:
    f.txt(x,228,t,19,ink,'middle',True)
f.txt(47,228,'Group',18,slate,b=True)
f.txt(275,228,'Set',18,slate,'middle',True)
f.txt(1380,228,'R-hat',18,slate,'middle',True)
f.txt(1480,228,'ESS min',18,slate,'middle',True)
n=0
for group,name in names.items():
    for tag in ['A','B']:
        y=270+39*n
        if n%4==0:f.box(36,y-19,1490,78,'#F1F6F8')
        if tag=='A':f.txt(47,y+24,name,19,ink,b=True)
        f.txt(275,y+6,tag,17,slate,'middle',True)
        for x,m in [(317,'estimate'),(654,'short'),(991,'integrated')]:
            r,=[u for u in local if u['panel']==group+'_'+tag and u['run']==m]
            pair(x,y,r)
        for x,col,pattern in [(1380,'max_Rhat','.3f'),(1480,'min_bulk_ESS',',.0f')]:
            t=r[col];s='–' if t=='NA' else format(float(t),pattern)
            f.txt(x,y+6,s,16,slate,'middle')
        n+=1
f.txt(42,1001,'B    All 55 species on the same 216 loci',24,b=True)
for x,t in [(52,'Treatment'),(341,'Switches per chain'),(640,'Largest frequency differences'),(1058,'Rooted RF'),(1256,'Max. TV'),(1452,'R-hat')]:
    f.txt(x,1053,t,18,slate,'start' if x<=640 else 'middle',True)
if len(full)==3:
    f.txt(52,1150,'The 216-locus comparison here uses explicit population sizes. The local fits above also test analytic integration.',18,slate)
for i,label in enumerate(('estimate','integrated') if len(full)==6 else ('estimate',)):
    r,=[r for r in full if r['run']==label and r['panel']=='full216']
    y=1096+i*49
    if not i:f.box(36,y-24,1490,49,'#F1F6F8')
    f.txt(52,y+6,'Sample θ' if not i else 'Integrate θ',19,ink,b=True)
    f.txt(341,y+6,r['min_switches']+' to '+r['max_switches'],19)
    pair(640,y,r)
    for x,k in [(1058,'max_rooted_mode_RF'),(1256,'max_TV'),(1452,'max_Rhat')]:
        s=r[k];f.txt(x,y+6,s if x==1058 or s=='NA' else f'{float(s):.3f}',18,ink,'middle')
f.line(38,1190,1525,1190)
f.txt(42,1234,'How to read this diagnostic',23,ink,b=True)
for i,s in enumerate([
    'Local sets A and B each contain 88 non-overlapping loci per group. The two 40k columns use the same seeds, starting trees and alignments.',
    'All bars run from 0 to 1. The tick marks 0.05. The R-hat and bulk ESS columns in A refer to variable clades in the full 200k runs.',
    'Pass requires matching rooted modes, both gaps ≤0.05, split R-hat <1.01, bulk ESS ≥400 and a switch in each chain for every variable clade.',
    'Conc. indicates concentration without eligible variable clades. Fixed indicates one topology in all retained draws. Neither establishes mixing.',
    'Full panels retain 15,000 draws per chain. RF compares modal rooted trees. TV is the largest pairwise total variation distance over trees.',
    'Agreement between different sets of loci is reported separately. These screens cannot establish that a topology is biologically correct.']):
    f.txt(42,1276+i*40,s,18,slate)
f.line(38,1518,1524,1518)
f.txt(42,1565,'C    Independent 800k runs on the same 88-locus sets',24,b=True)
f.txt(42,1605,'Four new seeds per panel, 20,000 burn-in iterations and integrated θ. The bar scale and diagnostic rules are unchanged.',18,slate)
long=read(root/'local/extended/report/summary.tsv')
for i,taxon in enumerate(['genera','Hylobates','Nomascus5','Papio6']):
    x=42+i*370
    f.txt(x,1654,names[taxon],19,ink,b=True)
    for j,tag in enumerate('AB'):
        r,=[v for v in long if v['panel']==taxon+'_'+tag]
        y=1702+j*58
        f.txt(x,y+6,tag,18,slate,b=True)
        pair(x+32,y,r)
f.txt(42,1836,'Different seeds and a longer burn-in make the 800k fits a separate replication. The 40k and 200k integrated fits share their first 40k draws.',18,slate)
f.save(root/'figures/diagnostics.svg')
