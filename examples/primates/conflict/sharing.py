#!/usr/bin/env python3
"""All guide tests are plotted, including the non-significant ones."""
import sys
from pathlib import Path
from conflict_trees import read,write
from drawing import Figure,ink,slate,light,teal,gold,blue,purple
root=Path(sys.argv[1])
folder=root/'flow'
dest=root/'tables';dest.mkdir(parents=True,exist_ok=True)
data=[]
for name in ['discovery','replication','expanded']:
    records=read(folder/name/'primary.tsv')
    sens=read(folder/name/'sensitivity.tsv')
    get=lambda r:{v['analysis']:v for v in sens if v['id']==r['id']}
    for r in records:
        s=get(r)
        tv=s['transversions']
        other=s.get('replace_representatives',s.get('replace_outgroup'))
        row=[name,*r.values(),tv['D'],tv['holm_flip'],other['analysis'],other['P1'],other['P2'],other['P3'],other['O'],other['D'],other['holm_flip']]
        data.append(row)
        if float(r['holm_flip'])<.05:
            print('SHARING',name,*[r[k] for k in ('id','P1','P2','P3','O','D','holm_flip','holm_any_guide','loo_min','loo_max')],*row[-9:])
    print('PASS',name,len(records),sum(float(r['holm_flip'])<.05 for r in records),
            sum(float(r['holm_any_guide'])<.05 for r in records),sum(float(get(r)['transversions']['holm_flip'])<.05 for r in records))
write(dest/'sharing.tsv',['set',*records[0].keys(),'tv_D','tv_Holm','sensitivity','alt_P1','alt_P2','alt_P3','alt_O','alt_D','alt_Holm'],data)
main=read(folder/'replication/primary.tsv')
tv={v['id']:v for v in read(folder/'replication/sensitivity.tsv') if v['analysis']=='transversions'}
def value(r,k):return float(r[k])
def pvalue(p):
    return '<0.001' if p<.001 else f'{p:.3f}'
def color(r):return teal if value(r,'holm_any_guide')<.05 else gold if value(r,'holm_flip')<.05 else slate
fig=Figure(1500,1448,'GENOASTRA    /    ALLELE SHARING                                        02     •     22 AUTOSOMES',
           'Which allele-sharing asymmetries depend on the guide tree?',
           'Disjoint test windows across 12 gibbons and relatives (10,404 loci) or 11 papionins and relatives (9,830 loci).')
for x,t in [(65,'Test'),(164,'P1'),(249,'P2'),(334,'P3'),(417,'Out'),(1094,'D'),(1200,'Holm'),(1310,'All guides'),(1425,'TV only')]:
    fig.txt(x,178,t,18,slate,'middle',True)
fig.txt(751,178,'P1–P3 excess                  P2–P3 excess',17,slate,'middle',True)
scale=max(abs(value(r,'D'))+1.96*value(r,'SE_chr') for r in main)
print('AXIS',scale)
limit=.25 if scale<=.25 else .3 if scale<=.3 else .4 if scale<=.4 else .6
assert limit>=scale
X=lambda a:751+269*a/limit
for a in (-limit, -limit/2,0,limit/2,limit):fig.txt(X(a),207,f'{a:g}',15,slate,'middle')
groups={'gibbon_genera':'Gibbon genera','Hylobates':'Hylobates','Nomascus':'Nomascus','Papio':'Papio'}
pos=217
for group,title in groups.items():
    fig.box(36,pos,1427,32,'#E9F1F4')
    fig.txt(50,pos+23,title,18,ink,b=True,i=group!='gibbon_genera')
    pos+=32
    rows=[r for r in main if r['group']==group]
    for a in (-limit, -limit/2,0,limit/2,limit):fig.line(X(a),pos,X(a),pos+33*len(rows),slate if not a else light,1.45 if not a else 1)
    for r in rows:
        y=pos+17;c=color(r);d=value(r,'D');se=value(r,'SE_chr')
        for x,k in [(65,'id'),(164,'P1'),(249,'P2'),(334,'P3'),(417,'O')]:
            fig.txt(x,y+6,r[k],17,c if k=='id' else ink,'middle',k=='id')
        fig.line(X(d-1.96*se),y,X(d+1.96*se),y,c,2.6)
        fig.dot(X(d),y,6.3,c,'white')
        fig.txt(1094,y+6,f'{d:+.3f}',18,c,'middle',c!=slate)
        for x,k,z in [(1200,'holm_flip',r),(1310,'holm_any_guide',r),(1425,'holm_flip',tv[r['id']])]:
            p=value(z,k)
            fig.txt(x,y+6,pvalue(p),17,c if p<.05 else slate,'middle',p<.05)
        pos+=33
assert pos==1269
fig.line(40,1280,1460,1280)
for x,c,t in [(50,teal,'All guides pass'),(366,gold,'Specified guide only'),(757,slate,'No rejection on specified guide')]:
    fig.dot(x,1310,6,c);fig.txt(x+16,1317,t,18,c,b=True)
fig.txt(40,1356,'Points show Patterson’s D with ±1.96 delete-one-chromosome jackknife SE. The signs refer to the displayed P1, P2 and P3 order.',18,slate)
fig.txt(40,1387,'Columns give Holm-adjusted chromosome sign-flip P values. All guides uses the largest P across three possible sister pairs per test.',18,slate)
fig.txt(40,1418,'TV only uses transversions under the specified guide. Asymmetry alone cannot determine the mechanism or direction of gene flow.',18,slate)
fig.save(root/'figures'/'sharing.svg')
