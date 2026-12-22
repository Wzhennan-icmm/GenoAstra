#!/usr/bin/env python3
"""Audit quartet assumptions with all three 2:2 biallelic patterns. No direction is inferred."""
from pathlib import Path
import csv,sys,math,itertools,statistics,collections
sys.path.insert(0,'scripts')
import mumsyn as ga
base,out=map(Path,sys.argv[1:3])
out.mkdir(exist_ok=True,parents=True)
tests=[
 ('Nomascus_1','Nleu Ncon Ngab Hleu'),
 ('Nomascus_2','Nsik Ncon Ngab Hleu'),
 ('Papio_n1','Pham Pkin Panu Late'),
 ('Papio_n2','Pham Pcyn Panu Late'),
 ('Papio_n3','Pham Purs Panu Late'),
 ('Papio_s','Pcyn Purs Pkin Late'),
 ('Callitrichidae','Cjac Lros Soed Cimi'),
 ('Gibbon_genera1','Hpil Ssyn Nleu Hsap'),
 ('Gibbon_genera2','Hpil Hleu Nleu Hsap')]
def pairs(seq):
    x=y=z=0
    for a,b,c,d in zip(*seq):
        if '-' in (a,b,c,d):continue
        if a==d and b==c and a!=b:x+=1
        if a==c and b==d and a!=b:y+=1
        if a==b and c==d and a!=c:z+=1
    return x,y,z
def stat(dels):
    x,y=[sum(q) for q in zip(*dels)]
    if x+y==0 or len(dels)<3:return ['NA']*3
    d=(x-y)/(x+y)
    if any(x+y==a+b for a,b in dels):return [round(d,6),'NA','NA']
    vals=[(x-y-a+b)/(x+y-a-b) for a,b in dels]
    se=statistics.pstdev(vals)*math.sqrt(len(vals)-1)
    return [round(d,6),round(se,6),round(d/se,3) if se else 'NA']
def load(t):
    p=next(base.rglob(t+'.fa'))
    return dict(ga.read_fasta_str(p))
cache={}
with open(out/'quartets.tsv','w') as f,open(out/'by_chromosome.tsv','w') as chrout,open(out/'patterns.tsv','w') as raw:
    w=csv.writer(f,delimiter='\t',lineterminator='\n')
    w.writerow('test order P1 P2 P3 outgroup n_loci n_chr ABBA BABA BBAA D chr_SE chr_Z locus_SE locus_Z'.split())
    chrout.write('test\tchr\tABBA\tBABA\tBBAA\n')
    raw.write('test\tanchor\tABBA\tBABA\tBBAA\n')
    for label,ids in tests:
        t=ids.split()
        for a in t:
            if a not in cache:cache[a]=load(a)
        common=set.intersection(*(set(cache[a]) for a in t))
        selected={}
        by=collections.defaultdict(list)
        for k in sorted(common,key=lambda x:tuple(map(int,x[3:].split('_')))):
            chrom,p=k.split('_')
            if by[chrom] and int(p)-by[chrom][-1]<2800000:continue
            by[chrom].append(int(p))
            selected[k]=pairs([cache[a][k] for a in t])
            print(label,k,*selected[k],sep='\t',file=raw)
        chroms=[[sum(col) for col in zip(*(selected[ch+'_'+str(i)] for i in pos))] for ch,pos in by.items()]
        for ch,row in zip(by,chroms):print(label,ch,*row,sep='\t',file=chrout)
        for order,idx in enumerate([[0,1,2],[0,2,1],[1,2,0]]):
            # pattern i pairs sample i with the outgroup
            bychr=[(x[idx[0]],x[idx[1]]) for x in chroms]
            bylocus=[(x[idx[0]],x[idx[1]]) for x in selected.values()]
            w.writerow([label,'reference' if not order else 'alternative'+str(order),*[t[i] for i in idx],t[3],len(selected),len(by),
                        *[sum(x[i] for x in chroms) for i in idx],*stat(bychr),*stat(bylocus)[1:]])
print((out/'quartets.tsv').read_text())
