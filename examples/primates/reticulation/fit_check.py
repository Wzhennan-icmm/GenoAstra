#!/usr/bin/env python3
"""Assess the optimization and fixed-parameter evaluator on the training data alone."""
from score import ct,ds,read,Path,sys,math
def main(src,dst):
    rows=[]
    for path in sorted(src.glob('*/*/*/models.tsv')):
        g,v,fold,_=path.relative_to(src).parts
        models=ct.read(path)
        best=float('inf')
        for i,m in enumerate(models):
            d=read(path.parent/('h%d.pred.csv'%i))
            kl=100*sum(float(a)*math.log(float(a)/max(1e-12,float(b))) for r in d for a,b in zip(r[4:7],r[7:10]) if float(a)>0)
            f=float(m['fscore'])
            worse=int(f>best+1e-5)
            row=dict(group=g,panel=v,train=fold,hmax=i,achieved=m['hybrids'],reported=f,reevaluated=kl,
                     difference=kl-f,worse_than_simpler=worse,root_ok=m['root_ok'])
            if (v=='families' and g=='ape') or (not fold.startswith('boot') and (worse or abs(kl-f)>.0001)):
                print('FITCHECK',*map(ds.fmt,row.values()))
            best=min(best,f)
            rows.append(row)
    print('TOTAL',len(rows),sum(r['worse_than_simpler'] for r in rows),sum(abs(r['difference'])>.0001 for r in rows))
    ds.save(dst,'training_checks',rows)
if __name__=='__main__':main(*map(Path,sys.argv[1:]))
