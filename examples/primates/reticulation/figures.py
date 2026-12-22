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

def network(count,model,fit,dst):
    f=Figure(1600,1250,'GENOASTRA    /    CASE 03                                      NETWORKS     •     02',
          'Which parts of the fitted network recur?',
          'SNaQ with at most one reticulation. Each spoke leads to one taxon or a set of taxa. The cycle has no assigned direction.')
    matrices=ct.read(model/'cv.tsv')
    bootstrap=ct.read(model/'cycle_bootstrap.tsv')
    for i,g in enumerate(groups):
        off=40+i*780
        f.txt(off,190,['A    Papio','B    Nomascus'][i],28,ink,b=True)
        for j,v in enumerate(['primary','switch']):
            y=211+465*j
            cx=off+370;cy=y+213
            f.box(off,y,740,51,dim)
            path=fit/g/v/'all'/'h1.edges.csv'
            tag=sig(path,g,v)
            sides,tips=graph(path)
            number=sum(int(r['n']) for r in bootstrap if r['group']==g and r['panel']==v and r['signature']==tag)
            draws=sum(int(r['n']) for r in bootstrap if r['group']==g and r['panel']==v)
            exemplar=[['P. cynocephalus   1002','P. cynocephalus   PD_0213'],['N. siki   KIZ-2021_17','N. siki   PD_0099']][i][j]
            f.txt(off+16,y+33,exemplar,20,color[j],b=True)
            f.txt(off+724,y+33,f'Same layout   {number} / {draws}',19,ink,'end',True)
            if sides:
                nside=len(sides)
                # Keep the root-side cluster at the top and collapse each pendant subtree.
                top=next(k for k,s in enumerate(sides) if panel(g,v)[-1] in s)
                sides=sides[top:]+sides[:top]
                keys=lambda x:sorted('Pcyn' if t=='YC2' else 'Nsik' if t=='NS2' else t for t in x)
                if keys(sides[1])>keys(sides[-1]):sides=sides[:1]+sides[1:][::-1]
                ang=[2*math.pi*t/nside for t in range(nside)]
                def point(t,r):return cx+1.28*r*math.sin(t),cy-r*math.cos(t)
                for t,u in zip(ang,ang[1:]+ang[:1]):
                    f.line(*point(t,78),*point(u,78),color[j],5)
                for s,t in zip(sides,ang):
                    px,py=point(t,78)
                    tx,ty=point(t,123)
                    f.line(px,py,tx,ty,slate,2.2)
                    f.dot(px,py,6,color[j],'white')
                    align='start' if tx>cx+20 else 'end' if tx<cx-20 else 'middle'
                    names=sorted(s,key=abbr)
                    if align=='middle':
                        tx=cx;ty+=-12 if ty<cy else 25
                        ss=['  ·  '.join(abbr(tip) for tip in names)]
                        if len(ss[0])>51:ss=['  ·  '.join(abbr(tip) for tip in names[a:a+3]) for a in range(0,len(names),3)]
                        if ty<cy:ty-=21*(len(ss)-1)
                    else:
                        tx+=10 if tx>cx else -10
                        ty+=6-11*(len(s)-1)
                        ss=[abbr(z) for z in names]
                    for k,tax in enumerate(ss):
                        f.txt(tx,ty+k*22,tax,18,ink,align,i=True)
            else:
                f.txt(cx,cy,'Best fit retained a tree',23,slate,a='middle')
            select={r['scope']:r for r in matrices if r['group']==g and r['panel']==v and r['test']=='all'}
            for t,(a,b) in enumerate([('All quartets','all'),('Focal trio','trio')]):
                left=off+14+365*t
                f.txt(left,y+417,a,19,slate)
                sc=float(select[b]['gain1'])
                f.txt(left+316,y+417,n(sc) if abs(sc)>=.0005 else '≈0',22,slate if abs(sc)<.0005 else (teal if sc>0 else gold),'end',True)
            f.line(off+14,y+387,off+726,y+387)
    f.line(800,164,800,1101)
    f.line(40,1125,1560,1125)
    f.txt(42,1161,'Values show the change from a tree in held-out log score per 1,000 resolved gene quartets. Positive values favor the network.',19,slate)
    f.txt(42,1194,'The focal subset includes the three species from panel A or B of Fig. 1 plus each available fourth taxon in the genus panel.',19,slate)
    f.txt(42,1226,'Layout recurrence counts chromosome bootstrap fits with identical groups and cyclic order, allowing rotation and reflection.',18,slate)
    f.save(dst/'networks.svg')

def profile(count,models,dst):
    f=Figure(1600,910,'GENOASTRA    /    CASE 03                                      VALIDATION     •     03',
            'Does a cycle predict unseen chromosomes?',
            'Train on odd chromosomes and test on even ones, then reverse the split. No parameter is re-estimated on the test set.')
    scores=ct.read(models/'cv.tsv')
    for i,g in enumerate(groups):
        x=42+i*780
        f.txt(x,188,['A    Papio','B    Nomascus'][i],27,ink,b=True)
        for k,v in enumerate(['all','trio']):
            f.txt(x+320+254*k,228,['All quartets','Focal trio + one'][k],20,slate,'middle',True)
            for j,t in enumerate(['Odd','Even','Both']):
                f.txt(x+240+254*k+j*80,261,t,16,slate,'middle')
        vs=['primary','switch','weak','switchsh','outgroup','families']+(['olive','COP','DH79'] if g=='bab' else [])
        for y,name in enumerate(vs):
            yy=274+y*51
            f.txt(x,yy+31,['Primary','Alternate','SH filter','Alt. + SH','Outgroup','Wider panel','Olive v1.0','COP','DH79'][y],19,ink,b=y<2)
            for k,scope in enumerate(['all','trio']):
                for j,t in enumerate(['odd','even','all']):
                    r,=[a for a in scores if a['group']==g and a['panel']==name and a['test']==t and a['scope']==scope]
                    z=float(r['gain1'])
                    xx=x+240+254*k+j*80
                    pos=teal if z>=0 else gold
                    w=min(1.,math.sqrt(abs(z)/1.5))
                    rgb=[round(248*(1-w)+int(pos[a:a+2],16)*w) for a in (1,3,5)]
                    fill='#%02X%02X%02X'%tuple(rgb)
                    f.box(xx-39,yy,78,48,fill)
                    f.txt(xx,yy+31,n(z,2) if abs(z)>=.005 else '≈0',17,'#FFFFFF' if w>=.68 else ink,'middle',j==2)
    f.line(800,164,800,729)
    f.line(40,752,1560,752)
    f.txt(42,795,'Change in log score per 1,000 resolved gene quartets. Columns refer to the test set. Both pools the two held-out predictions.',19,slate)
    f.txt(42,836,'Teal favors one allowed cycle. Rust favors the tree. Color saturates at ±1.5. SH collapses weak internal edges before counting.',19,slate)
    f.txt(42,876,'COP and DH79 replace the yellow baboon as hybrid-labelled controls. Compare each fitted network to its own matched tree.',19,slate)
    f.save(dst/'validation.svg')
if __name__=='__main__':
    src,count,model,fit,dst=map(Path,sys.argv[1:])
    compare(src,dst)
    network(count,model,fit,dst)
    profile(count,model,dst)
