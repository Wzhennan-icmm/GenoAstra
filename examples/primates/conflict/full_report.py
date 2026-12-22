#!/usr/bin/env python3
"""Paired comparison, across proposals and treatment of theta, on 55 identical rows."""
import csv,sys,gzip,shutil
from pathlib import Path
from monitor import main,write,ga
from conflict_trees import read
def audit(base):
    x=base/'estimate/fit/full216';y=base/'integrated/fit/full216'
    for f in ['loci.phy','imap.txt','taxa.tsv','loci.tsv']:
        assert (x/f).read_bytes()==(y/f).read_bytes()
    for k in range(1,5):
        f=f'C{k}/bpp.ctl'
        assert (x/f).read_text().replace('invgamma 3 0.004 e','invgamma 3 0.004 int')==(y/f).read_text()
    table=[];moves=[]
    for kind in ['estimate','integrated']:
        folder=base/kind
        sys.argv=['monitor.py',str(folder/'fit'),str(folder/'report')]
        main()
        s=read(folder/'report/summary.tsv')
        table.extend([[kind,*r.values()] for r in s])
        for r in read(folder/'report/chains.tsv'):
            if r['panel']=='full216':
                print('SWITCH',kind,r['chain'],r['switches'],r['unique'],r['mode_frequency'],r['ties'])
        for r in read(folder/'report/clades.tsv'):
            if r['panel']=='full216' and float(r['gap'])>.10:print('DISC',kind,r['clade'],r['gap'],r['half_shift'],r['split_Rhat'],r['bulk_ESS'])
    write(base/'comparison.tsv',['run',*s[0].keys()],table)
    for k in range(1,5):
        f=f'C{k}/trees.nwk.gz'
        with gzip.open(x/f,'rt') as a,gzip.open(y/f,'rt') as b:
            ta=a.read().splitlines();tb=b.read().splitlines()
        na=sum(u!=v for u,v in zip(ta,ta[1:]))
        nb=sum(u!=v for u,v in zip(tb,tb[1:]))
        moves.append([f'C{k}',len(ta),na,nb,len(set(ta)&set(tb))])
    write(base/'paired.tsv','chain draws switches_estimate switches_integrated common_topologies',moves)
if __name__=='__main__':audit(Path(sys.argv[1]))
