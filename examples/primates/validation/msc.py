#!/usr/bin/env python3
"""Fit two A01 chains. Write and validate each posterior separately."""
from pathlib import Path
import sys,argparse,shutil,csv,json,re
from concurrent.futures import ThreadPoolExecutor
base=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(base),str(Path('scripts').resolve())]
import mumsyn as ga, atlas, coalescent as co

def rooted(n):
    if not n['children']:return n['keys'][0]
    assert len(n['children'])==2
    return '('+','.join(rooted(c) for c in n['children'])+')'
def initial(p,panel):
    root,note=atlas.order_tree(p.read_text(),panel)
    return rooted(root)+';'

def run():
    a=argparse.ArgumentParser()
    a.add_argument("group")
    a.add_argument("directory",type=Path)
    a.add_argument("--bpp",default='bpp')
    a.add_argument("--pilot",action="store_true")
    a.add_argument("--rescore",action="store_true")
    args=a.parse_args()
    group=args.group
    args.out=args.directory
    args.timeout=4400
    args.prepare=False
    panel={x['code']:x for x in csv.DictReader(open(base/'panel.tsv'),delimiter='\t')}
    if group=='joint':
        co.tips=list(panel)
        co.theta,co.tau,co.burnin,co.seed=.004,.06,2000,35291
        args.samples=5000
        co.starts=[initial(p,panel) for p in (base/'reference.nwk',base/'results/current/all/tree.nwk')]
    else:
        names,_,co.theta,co.tau,co.burnin,co.seed=co.PARAMS[group]
        co.tips=names.split()
        order=co.tips if group=='backbone' else co.tips[1:]+co.tips[:1]
        co.starts=co.GIBBON[:2] if group=='gibbon' else [co.ladder(order),co.ladder(order[-2::-1]+order[-1:])]
        args.samples=20000
    args.burnin=co.burnin
    if args.pilot:args.samples=60;args.burnin=40
    co.ga,co.args=ga,args
    co.exe=str(Path(shutil.which(args.bpp)).resolve()) if not args.rescore else None
    rows=list(csv.DictReader(open(args.out/'loci.tsv'),delimiter='\t'))
    co.result=dict(group=group,requested_draws=args.samples,burnin=args.burnin,loci=len(rows),bp=sum(int(x['length']) for x in rows),chromosomes=len(set(r['anchor'].split('_')[0] for r in rows)))
    if not args.rescore:
        with ThreadPoolExecutor(max_workers=2) as pool:st=list(pool.map(co.run,[0,1]))
        if st!=['ok','ok']:raise RuntimeError(str(st))
    co.compare()
    # ESS is undefined when every draw has the same indicator.
    path=args.out/'clades.tsv'
    with open(path) as f:reader=csv.DictReader(f,delimiter='\t');fields=reader.fieldnames;rows=list(reader)
    for row in rows:
        for i in "12":
            if float(row["PP"+i]) in (0,1):row["ESS"+i]="NA"
    with open(path,'w') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(rows)
    co.summary(status='pilot' if args.pilot else 'complete')
    print("PASS",group,co.result["unrooted_RF"],co.result["max_PP_difference"],co.result["MAP1_freq"],co.result["MAP2_freq"])
if __name__=='__main__':run()
