"""Blind, disjoint 17-way replication panel. Run from repository root with phy17, prepared genomes, and alignments."""
from collections import defaultdict, Counter
from pathlib import Path
from types import SimpleNamespace
import re, hashlib, json, shutil
import phy17 as p
import lineages as b

TARGET = 120
SPACE = 100000
SEED = 170623

def load_previous(saved,out):
    assert b.sha(saved/'17'/'concat.aln.fa') == '73d9e4b45f4936b9c612d7e1d5e930d3ee3ed08ad83fcae29198b954efe0453a'
    ids = re.findall(r'charset\s+(\w+)\s*=', (saved/'partitions.nex').read_text(), re.I)
    assert len(set(ids))==len(ids)==51 and set(ids)=={r['locus'] for r in p.read_table(saved/'membership.tsv') if r['decision']=='kept'}
    rows=[r for r in p.read_table(saved/'pool'/'loci.tsv') if r['locus'] in ids]
    assert {(r['locus'],r['species']) for r in rows}=={(k,s) for s in p.ALL for k in ids} and len(rows)==51*17
    p.table(out/'baseline51.tsv',rows)
    prior=p.read_table('rice17/prior.tsv')
    assert len(prior)==750
    p.table(out/'holdout.tsv',prior+[{k:r[k] for k in ('sequence','start','end')} for r in rows if r['species']==p.REF])
    by=defaultdict(list)
    for r in rows:by[r['species'],r['sequence']].append((int(r['start']),int(r['end'])))
    return by

def intervals(pos):
    for s in p.ALL:
        ch,a,b,*_=pos[s]
        yield (s,str(ch)),a,b

def distant(pos,occ):
    return all(all(max(a-y-1,x-b-1)>=SPACE for x,y in occ[key]) for key,a,b in intervals(pos))

def choose(out,kept,pos,base):
    by={str(i):[] for i in range(1,13)}
    reason={}
    for k in kept:
        if distant(pos[k],base): by[str(pos[k][p.REF][0])].append(k)
        else: reason[k]='near_baseline'
    selected=[]
    occ=defaultdict(list)
    # Balance chromosomes with deterministic redistribution of unused slots.
    while len(selected)<TARGET:
        before=len(selected)
        for klist in by.values():
            while klist and len(selected)<TARGET:
                k=klist.pop(0)
                if not distant(pos[k],occ):
                    reason[k]='near_selected'
                    continue
                reason[k]='selected'
                selected.append(k)
                for key,a,b in intervals(pos[k]):occ[key].append((a,b))
                break
        if len(selected)==before:break
    p.table(out/'thinning.tsv',[dict(locus=k,decision=reason.get(k,'surplus')) for k in kept])
    n=len(selected)
    chrs=Counter(str(pos[k][p.REF][0]) for k in selected)
    print("PANEL_COUNT",n,dict(chrs),Counter(reason.values()),flush=True)
    if n<90 or len(chrs)!=12:raise ValueError('Insufficient usable windows or missing chromosome')
    ids=set(selected)
    p.table(out/'coords.tsv',[r for r in p.read_table(out/'pool'/'loci.tsv') if r['locus'] in ids])
    metrics=[]
    for s in p.ALL:
        keys=[k for k in occ if k[0]==s]
        gap=min(c-b-1 for key in keys for (_,b),(c,_) in zip(sorted(occ[key]),sorted(occ[key])[1:]))
        old=min(max(a-y-1,x-b-1) for key in keys for a,b in occ[key] for x,y in base[key])
        assert min(gap,old)>=SPACE
        metrics.append(dict(id=s,loci=n,gap_bp=gap,gap_vs_51_bp=old))
    p.table(out/'spacing.tsv',metrics)
    return selected,dict(chrs)

def main():
    out=Path("panel17")
    out.mkdir()
    prev=load_previous(Path('original/phy17'),out)
    opts=SimpleNamespace(pool=1850,screen=900,seed=SEED,threads=4,holdout=out/'holdout.tsv')
    kept,pos,info=p.screen(opts,out)
    selected,distribution=choose(out,kept,pos,prev)
    msa=p.align(out,selected,opts.threads)
    joint={s:''.join(msa[k][s] for k in selected) for s in p.ALL}
    p.m.write_fasta(out/'concat.aln.fa', [(s,joint[s]) for s in p.ALL])
    lines=['#nexus','begin sets;']
    start=1
    for k in selected:
        end=start+len(msa[k][p.REF])-1
        lines.append(f'  charset {k} = {start}-{end};')
        start=end+1
    assert all(len(seq)==start-1 for seq in joint.values())
    (out/'partitions.nex').write_text('\n'.join(lines+['end;','']))
    checks={fn:b.sha(out/fn) for fn in ['concat.aln.fa','partitions.nex','coords.tsv','baseline51.tsv','holdout.tsv']}
    (out/'inputs.sha256').write_text(''.join(d+'  '+fn+'\n' for fn,d in checks.items()))
    result=dict(screen=info,spacing_min_bp=SPACE,counts=distribution,selected=len(selected),sites=start-1,checks=checks)
    p.dump(out/'design.json',result)
    print('PANEL_FINAL',json.dumps(result),flush=True)
    shutil.rmtree(out/'pool'/'loci')

if __name__=='__main__':main()
