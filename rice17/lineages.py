#!/usr/bin/env python3
"""Run BPP v4.8.8 A01 on the 17-assembly, 17-lineage Oryzeae panel. Python >=3.9.

Each named partition is a locus. One assembly per sampled accession is
treated as haploid, with alignment gaps retained as missing. The provided
rooted trees initialize MCMC only. With --root only the 16 Oryza tips are constrained to be a clade.

Typical invocation
  python3 lineages.py --fasta concat.aln.fa --partitions partitions.nex \
    --out bpp --chains 4 --jobs 4 --seed 37000 --burnin 5000 --nsample 10000 \
    --sampfreq 2 --bpp /path/to/bpp
Optional --ids kept.txt, one locus ID per line, or --prepare-only.
After independent runs in chainNN directories, --summarize --out bpp.
"""
import argparse
import concurrent.futures
import csv
import hashlib
import json
import math
import re
import shutil
import statistics
import subprocess
import time
from collections import Counter
from functools import lru_cache
from pathlib import Path

NAMES = 'Osat Oruf CW09 Oniv Obar NH281 Ogla NH271 Oglu W97 Olon Omer Opun Oaus Obra Omey Lper'.split()
GROUP = {k:k for k in NAMES}
PAIRS = dict(rufipogon=frozenset(('Oruf','CW09')),barthii=frozenset(('Obar','NH281')),
             glaberrima=frozenset(('Ogla','NH271')),glumipatula=frozenset(('Oglu','W97')))
SAMPLES=list(GROUP)
SIZES=Counter(GROUP.values())
AS, AF, AM = map(frozenset, (NAMES[:4], NAMES[4:8], NAMES[8:10]))
GROUPS = {'A': AF | AM, 'B': AS | AF, 'C': AS | AM}
CAT = ['A','B','C','other']
NUM = r'[-+]?(?:[0-9]+(?:[.][0-9]*)?|[.][0-9]+)(?:[eE][-+]?[0-9]+)?'
ATTRS = re.compile(r'[:#]\s*'+NUM)
BRANCH = re.compile(r':\s*('+NUM+r')')
THETA = re.compile(r'#\s*('+NUM+r')\s*;?\s*$')


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def table(p,header,rows):
    with p.open('w', encoding='utf8', newline='') as out:
        w=csv.writer(out, delimiter='\t', lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)


def start_tree(letter, idx):
    # The starting topologies are varied, including starts that break conspecific pairs.
    asia = ['((Osat,Oniv),(Oruf,CW09))','(((Osat,Oruf),Oniv),CW09)',
            '((Osat,CW09),(Oruf,Oniv))','(((CW09,Oniv),Osat),Oruf)'][idx%4]
    af = ['((Obar,NH281),(Ogla,NH271))','((Obar,Ogla),(NH281,NH271))',
          '(NH281,(Obar,(Ogla,NH271)))','((Obar,NH271),(Ogla,NH281))'][idx%4]
    am='(Oglu,W97)'
    focus={'A':f'({asia},({af},{am}))','B':f'({am},({asia},{af}))',
           'C':f'({af},({am},{asia}))','X':f'(({asia},W97),({af},Oglu))'}[letter]
    core=f'(Oaus,(Opun,(Omer,(Olon,{focus}))))'
    deeper=[f'((Obra,Omey),{core})',f'(Obra,(Omey,{core}))',f'(Omey,(Obra,{core}))'][idx%3]
    tree=f'(Lper,{deeper});'
    parse_tree(plain(tree))
    return tree


def read_data(a):
    seq={}
    name=None
    for line in a.fasta.read_text().splitlines():
        if not line.strip():
            continue
        if line.startswith('>'):
            name=line[1:].split()[0]
            if name in seq:
                raise ValueError('Repeated FASTA record '+name)
            seq[name]=[]
        elif name:
            seq[name].append(line.strip().upper())
        else:
            raise ValueError('No FASTA header')
    seq={k:''.join(v) for k,v in seq.items()}
    if set(seq)!=set(SAMPLES) or len({len(v) for v in seq.values()})!=1:
        raise ValueError('Expect a rectangular alignment with '+str(SAMPLES)+' found '+str(list(seq)))
    if any(re.search('[^ACGTNRYWSMKBDHV?-]',s) for s in seq.values()):
        raise ValueError('Invalid nucleotide in alignment')
    parts=[]
    end=0
    for line in a.partitions.read_text().splitlines():
        if not re.match(r'^\s*charset\b',line,re.I):
            continue
        m=re.fullmatch(r'\s*charset\s+([A-Za-z0-9_.-]+)\s*=\s*(\d+)\s*-\s*(\d+)\s*;\s*',line,re.I)
        if not m or int(m[2])!=end+1 or int(m[3])<=end:
            raise ValueError('Invalid or noncontiguous partition '+line)
        parts.append((m[1],end,int(m[3])))
        end=int(m[3])
    ids={item[0] for item in parts}
    if not parts or len(ids)!=len(parts) or end!=len(seq[SAMPLES[0]]):
        raise ValueError('Partition names or lengths do not match FASTA')
    if a.ids:
        wanted=[s.strip().split()[0] for s in a.ids.read_text().splitlines() if s.strip() and not s.strip().startswith('#')]
        if not wanted or len(wanted)!=len(set(wanted)) or not set(wanted)<=ids:
            raise ValueError('Missing, repeated or invalid IDs '+str(set(wanted)-ids))
        keep=set(wanted)
        parts=[p for p in parts if p[0] in keep]
    loci=[]
    seqout={k:[] for k in SAMPLES}
    for lid,lo,hi in parts:
        recs={k:seq[k][lo:hi] for k in SAMPLES}
        if any(not re.search('[ACGT]',v) for v in recs.values()):
            raise ValueError('Empty sequence at '+lid)
        for k,s in recs.items():
            seqout[k].append(s)
        loci.append((lid,lo,hi,recs))
    selected={k:''.join(v) for k,v in seqout.items()}
    return loci,selected


def config(a,tree,seed,n):
    return f"""* BPP 4.8.8 A01, species tree
seed = {seed}
seqfile = ../loci.txt
Imapfile = ../imap.txt
jobname = out
speciesdelimitation = 0
speciestree = 1{(' 0'+chr(10)+'constraintfile = ../root.txt') if a.root else ''}
speciesmodelprior = 1
species&tree = {len(NAMES)}  {' '.join(NAMES)}
               {' '.join(str(SIZES[k]) for k in NAMES)}
               {tree}
phase = {' '.join('0' for _ in NAMES)}
usedata = 1
nloci = {n}
cleandata = 0
thetaprior = invgamma 3 {a.theta:.12g} {'int' if a.integrate_theta else 'e'}
tauprior = invgamma 3 {a.tau:.12g}
model = {a.model}
finetune = 1
print = 1 0 0 0
burnin = {a.burnin}
sampfreq = {a.sampfreq}
nsample = {a.nsample}
threads = 1
"""


def prepare(a):
    loci,selected=read_data(a)
    out=a.out
    out.mkdir(parents=True,exist_ok=False)
    with (out/'loci.txt').open('w') as f:
        for lid,lo,hi,recs in loci:
            f.write(f'{len(SAMPLES)} {hi-lo}\n\n')
            for k in SAMPLES:
                f.write(f'{k}^{k}     {recs[k]}\n')
            f.write('\n')
    (out/'imap.txt').write_text(''.join(f'{k}\t{GROUP[k]}\n' for k in SAMPLES))
    (out/'selected.fa').write_text(''.join(f'>{k}\n{selected[k]}\n' for k in SAMPLES))
    offset=0
    coords=[]
    with (out/'selected.nex').open('w') as f:
        f.write('#nexus\nbegin sets;\n')
        for lid,lo,hi,recs in loci:
            coords.append([lid,lo+1,hi,offset+1,offset+hi-lo,hi-lo])
            f.write(f'  charset {lid} = {offset+1}-{offset+hi-lo};\n')
            offset+=hi-lo
        f.write('end;\n')
    table(out/'loci.tsv','locus source_start source_end start end sites', coords)
    if a.root:
        (out/'root.txt').write_text('outgroup = Lper;\n')
    plan=[]
    for idx in range(a.chains):
        d=out/f'chain{idx+1:02d}'
        d.mkdir()
        start=a.starts[idx%len(a.starts)]
        tree=start_tree(start,idx+a.offset)
        seed=a.seed+idx
        (d/'bpp.ctl').write_text(config(a,tree,seed,len(loci)))
        plan.append(dict(directory=d.name,seed=seed,initial=start,start_tree=tree,
                         ctl_sha256=sha(d/'bpp.ctl')))
    meta=dict(taxa=NAMES,assembly_species_map=GROUP,loci=len(loci),sites=offset,outgroup_constraint=a.root,analysis='A01',model=a.model,
              focal_tips=NAMES[:10],assignment='one independent lineage per assembly',
              definitions={k:','.join(sorted(v)) for k,v in GROUPS.items()},
              integrate_theta=a.integrate_theta,theta_prior=['invgamma',3,a.theta],tau_prior=['invgamma',3,a.tau],
              burnin=a.burnin,nsample=a.nsample,sampfreq=a.sampfreq,chains=a.chains,
              plan=plan,source_sha256=sha(a.fasta),partitions_sha256=sha(a.partitions),
              selected_sha256=sha(out/'selected.fa'),loci_sha256=sha(out/'loci.txt'),
              imap_sha256=sha(out/'imap.txt'))
    (out/'run.json').write_text(json.dumps(meta,indent=2)+'\n')
    print('BPP_INPUT',len(loci),offset,meta['selected_sha256'],flush=True)
    return plan


def run_one(exe,d):
    t0=time.monotonic()
    with (d/'bpp.log').open('w') as f:
        proc=subprocess.run([exe,'--cfile','bpp.ctl'],cwd=d,stdout=f,stderr=subprocess.STDOUT,
                            stdin=subprocess.DEVNULL)
    dt=round(time.monotonic()-t0,3)
    (d/'status.json').write_text(json.dumps(dict(returncode=proc.returncode,seconds=dt)))
    print('BPP_CHAIN',d.name,'elapsed',dt,'exit',proc.returncode,flush=True)
    if proc.returncode or not (d/'out.mcmc.txt').exists():
        raise RuntimeError(str(d)+' BPP failed\n'+(d/'bpp.log').read_text(errors='replace')[-2000:])


@lru_cache(maxsize=50000)
def parse_tree(text):
    # A01 rooted, binary BPP trees, stripped of thetas and lengths.
    tokens=re.findall(r'[A-Za-z0-9_]+|[(),]',text)
    if ''.join(tokens)!=text:
        raise ValueError('Unknown tree format '+text)
    stream=iter(tokens)
    sizes=[]
    def rec():
        first=next(stream)
        if first in NAMES:
            return first,frozenset([first])
        if first!='(':
            raise ValueError('Missing opening bracket '+text)
        a,left=rec()
        if next(stream)!=',':
            raise ValueError('Missing comma '+text)
        b,right=rec()
        if next(stream)!=')' or left & right:
            raise ValueError('Incorrect topology '+text)
        sizes.append(left|right)
        return '('+','.join(sorted((a,b)))+')',left|right
    tree,tips=rec()
    if next(stream,None) is not None or set(tips)!=set(NAMES):
        raise ValueError('Not the expected 17 lineages '+text)
    return tree+';',frozenset(sizes[:-1])


def plain(line):
    return ''.join(ATTRS.sub('',line).split()).rstrip(';')


def classify(clades):
    # Strict classification requires all three regional groups and all ten tips to be clades.
    if not {AS,AF,AM,AS|AF|AM}.issubset(clades):
        return 'other'
    return next((label for label,c in GROUPS.items() if c in clades),'other')


def read_chain(d,info,n,clade_cache):
    status=d/'status.json'
    if status.is_file() and json.loads(status.read_text())['returncode']:
        raise ValueError('Non-zero BPP exit '+str(d))
    if sha(d/'bpp.ctl')!=info['ctl_sha256']:
        raise ValueError('Settings changed '+str(d))
    trees=[]
    theta=[]
    height=[]
    with (d/'out.mcmc.txt').open() as f:
        for line in f:
            if not line.strip():
                continue
            try:
                key,clades=parse_tree(plain(line))
                lengths=BRANCH.findall(line)
                if len(lengths)!=2*(len(NAMES)-1):
                    raise ValueError('Wrong branch count')
                height.append(tree_height(line))
                match=THETA.search(line)
                theta.append(float(match[1]) if match else None)
            except (ValueError,StopIteration) as exc:
                raise ValueError(f'Invalid row {len(trees)+1} of {d}/out.mcmc.txt: {line[:190]}') from exc
            trees.append(key)
            clade_cache[key]=clades
    if len(trees)!=n+1 or trees[0]!=parse_tree(plain(info['start_tree']))[0]:
        raise ValueError(f'Expected initial topology plus {n} sampled trees in {d}, got {len(trees)} rows beginning {trees[:1]}')
    # BPP 4.8.8 writes the unsampled starting tree first and counts it in
    # out.txt. Verify that summary, then explicitly drop the starting row.
    counts=Counter()
    in_section=False
    with (d/'out.txt').open(errors='replace') as stream:
        for line in stream:
            if '(A) Best trees in the sample' in line:
                in_section=True
            elif in_section and re.match(r'\s*\(B\)',line):
                break
            elif in_section:
                m=re.match(r'\s*(\d+)\s+[0-9.eE+-]+\s+[0-9.eE+-]+\s+(\(.*;)',line)
                if m:
                    counts[parse_tree(plain(m[2]))[0]]+=int(m[1])
    if counts!=Counter(trees):
        raise ValueError(f'BPP summary/trace counts disagree in {d}, counted {sum(counts.values())} vs {len(trees)}')
    return trees[1:],theta[1:],height[1:]


def tree_height(line):
    # Trace is generated by a strict clock. Follow the first terminal
    # branch upward, counting each enclosing branch length once.
    h=0.0
    depth=0
    needed=None
    for item in path_tokens.finditer(line):
        if item[0]=='(':
            depth+=1
        elif item[0]==')':
            depth-=1
        elif needed is None or depth==needed:
            h+=float(item[1])
            needed=depth-1
    return h


path_tokens=re.compile(r'\(|\)|:\s*('+NUM+r')')


def diagnostics(chains):
    """Classical split Rhat + nonoverlapping batch-means ESS (heuristics)."""
    half=len(chains[0])//2
    parts=[p for x in chains for p in (x[:half],x[-half:])]
    means=[statistics.fmean(x) for x in chains]
    split_means=[statistics.fmean(x) for x in parts]
    W=statistics.fmean(statistics.variance(x) for x in parts)
    B=half*statistics.variance(split_means)
    rhat=math.sqrt((half-1)/half+B/(half*W)) if W>0 else None
    batch=max(2,math.isqrt(2*half))
    bm=[statistics.fmean(x[i:i+batch]) for x in chains for i in range(0,len(x)-batch+1,batch)]
    v=statistics.variance(y for x in chains for y in x)
    vmean=statistics.variance(bm)/len(bm)
    ess=min(len(chains)*len(chains[0]),v/vmean) if vmean>0 and v>0 else None
    return dict(mean=statistics.fmean(means),run_means=means,split_means=split_means,
                spread=max(means)-min(means),split_rhat=rhat,batch_ess=ess,
                batch_mcse=math.sqrt(vmean) if vmean>0 else None,
                constant=(v==0),batch_size=batch)


def decorate(key,pp):
    if not key.startswith('('):
        return key
    k=0
    for i,ch in enumerate(key):
        if ch=='(':
            k+=1
        elif ch==')':
            k-=1
        elif ch==',' and k==1:
            left=decorate(key[1:i],pp)
            right=decorate(key[i+1:-1],pp)
            cl=frozenset(re.findall('[A-Za-z0-9_]+',key))
            label=('%.6f'%pp[cl]) if cl in pp else ''
            return f'({left},{right}){label}'
    raise ValueError(key)


def summarize(out):
    meta=json.loads((out/'run.json').read_text())
    if meta['loci_sha256']!=sha(out/'loci.txt') or meta['imap_sha256']!=sha(out/'imap.txt'):
        raise ValueError('Changed BPP input')
    cache={}
    runs=[read_chain(out/item['directory'],item,meta['nsample'],cache) for item in meta['plan']]
    traces=[x[0] for x in runs]
    n=len(traces[0])
    m=len(traces)
    topology=[Counter(a) for a in traces]
    alltop=sum(topology,Counter())
    ranked=sorted(alltop,key=lambda k:(-alltop[k],k))
    best=ranked[0]
    nall=n*m
    clades=sorted(set.union(*(set(v) for v in cache.values()))|set(GROUPS.values())|set(PAIRS.values()),
                  key=lambda c:(len(c),sorted(c)))
    probs={cl:[sum(c[t] for t in c if cl in cache[t])/n for c in topology] for cl in clades}
    pp={k:statistics.fmean(v) for k,v in probs.items()}
    lookup={k:i+1 for i,k in enumerate(ranked)}
    for j, run in enumerate(runs):
        table(out/meta['plan'][j]['directory']/'trace.tsv','sample tree_rank root_age',
              [(i+1,lookup[k],run[2][i]) for i,k in enumerate(run[0])])
    labels={k:classify(v) for k,v in cache.items()}
    groups=[[labels[t] for t in series] for series in traces]
    cats=[Counter(v) for v in groups]
    lp=frozenset(NAMES)-{'Lper'}
    def indicator(pred):
        return [[int(pred(cache[k])) for k in x] for x in traces]
    indicators={key:[[int(x==key) for x in y] for y in groups] for key in CAT}
    for k,cl in {**GROUPS,**PAIRS,'ten':AS|AF|AM,'american':AM,'asian':AS,'african':AF,'lper_outgroup':lp}.items():
        indicators[k+'_clade']=indicator(lambda x:cl in x)
    indicators['map']=[[int(t==best) for t in series] for series in traces]
    diag={key:diagnostics(data) for key,data in indicators.items()}
    diag['root_tau'] = diagnostics([r[2] for r in runs])
    if all(y is not None for r in runs for y in r[1]):
        diag['root_theta']=diagnostics([r[1] for r in runs])
    names=' '.join('chain%d'%(j+1) for j in range(m))
    table(out/'diagnostics.tsv','parameter mean spread split_rhat batch_ess batch_mcse constant '+names,
          [[key,z['mean'],z['spread'],z['split_rhat'],z['batch_ess'],z['batch_mcse'],int(z['constant']),*z['run_means']]
           for key,z in diag.items()])
    table(out/'trees.tsv','rank count pp '+names+' tree',
          [(j+1,alltop[t],alltop[t]/nall,*[c[t]/n for c in topology],t) for j,t in enumerate(ranked)])
    table(out/'clades.tsv','clade pp spread '+names,
          [(','.join(sorted(cl)),pp[cl],max(probs[cl])-min(probs[cl]),*probs[cl]) for cl in clades])
    annotated=decorate(best.rstrip(';'),pp)+';'
    (out/'map.nwk').write_text(annotated+'\n')
    (out/'map_topology.nwk').write_text(best+'\n')
    chain_rows=[]
    for i,p in enumerate(meta['plan']):
        top=min(topology[i],key=lambda k:(-topology[i][k],k))
        switches=sum(a!=b for a,b in zip(groups[i],groups[i][1:]))
        chain_rows.append(dict(chain=i+1,seed=p['seed'],initial=p['initial'],nsample=n,
            A=cats[i]['A']/n,B=cats[i]['B']/n,C=cats[i]['C']/n,other=cats[i]['other']/n,
            lper_outgroup_pp=diag['lper_outgroup_clade']['run_means'][i],
            focal_switches=switches,topology_count=len(topology[i]),map_pp=topology[i][top]/n,map_tree=top))
    table(out/'chains.tsv',' '.join(chain_rows[0]),[r.values() for r in chain_rows])
    max_diff=max(max(v)-min(v) for v in probs.values())
    warnings=[]
    if m<2:
        warnings.append('Only one chain')
    if len(set(r['map_tree'] for r in chain_rows))>1:
        warnings.append('Chain MAP trees differ')
    if max_diff>.05:
        warnings.append('At least one clade has chain frequency range > 0.05')
    for key in CAT+[s+'_clade' for s in PAIRS]+['root_tau','root_theta','map','lper_outgroup_clade']:
        if key not in diag:
            continue
        z=diag[key]
        if z['constant']:
            continue
        if z['split_rhat'] is None or z['split_rhat']>1.01:
            warnings.append(key+' split Rhat undefined or > 1.01')
        if z['batch_ess'] is None or z['batch_ess']<200:
            warnings.append(key+' batch ESS undefined or < 200')
    if all(r['focal_switches']==0 for r in chain_rows):
        warnings.append('No within-chain focal transitions. Indicator mixing cannot be verified')
    if diag['lper_outgroup_clade']['mean']<.95:
        warnings.append('Lper not consistently recovered as first split')
    summary=dict(loci=meta['loci'],sites=meta['sites'],chains=m,nsample=n,pooled_samples=nall,
        first_row_excluded_per_chain=True,native_summary_checked=True,model=meta['model'],
        map_tree=best,map_pp=alltop[best]/nall,annotated_tree=annotated,tree_count=len(ranked),
        map_ties=[t for t in ranked if alltop[t]==alltop[best]],
        focal_pp={k:diag[k]['mean'] for k in CAT},focal_clade_pp={k:pp[v] for k,v in GROUPS.items()},
        lper_outgroup_pp=diag['lper_outgroup_clade']['mean'],max_clade_pp_diff=max_diff,
        chain_results=chain_rows,diagnostics=diag,warnings=warnings)
    (out/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    for key in ['map_tree','map_pp','focal_pp','focal_clade_pp','lper_outgroup_pp','max_clade_pp_diff','warnings']:
        print('BPP_RESULT',key,summary[key],flush=True)
    print((out/'chains.tsv').read_text(),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--fasta',type=Path)
    p.add_argument('--partitions',type=Path)
    p.add_argument('--ids',type=Path)
    p.add_argument('--chains',type=int,default=4)
    p.add_argument('--jobs',type=int,default=4)
    p.add_argument('--burnin',type=int,default=5000)
    p.add_argument('--nsample',type=int,default=10000)
    p.add_argument('--sampfreq',type=int,default=2)
    p.add_argument('--seed',type=int,default=37000)
    p.add_argument('--theta',type=float,default=.002,help='Inverse gamma scale beta, alpha fixed at 3')
    p.add_argument('--tau',type=float,default=.16,help='Inverse gamma scale beta, alpha fixed at 3')
    p.add_argument('--integrate-theta',action='store_true')
    p.add_argument('--model',choices=['JC69','HKY','GTR'],default='JC69')
    p.add_argument('--offset',type=int,default=0)
    p.add_argument('--starts',default='ABCX',help='Initial groupings, cycled. No constraints.')
    p.add_argument('--bpp',default='bpp')
    p.add_argument('--prepare-only',action='store_true')
    p.add_argument('--summarize',action='store_true')
    p.add_argument('--root',action='store_true',help='Only constrain the Oryza ingroup. Lper is the sole outgroup.')
    a=p.parse_args()
    if a.summarize:
        summarize(a.out)
        return
    if not a.fasta or not a.partitions:
        p.error('Need --fasta and --partitions')
    if (min(a.jobs,a.chains,a.sampfreq,a.seed)<1 or a.burnin<0 or a.nsample<10
        or not re.fullmatch('[ABCX]+',a.starts) or not (0<a.theta<math.inf and 0<a.tau<math.inf)):
        p.error('Invalid sampling parameters')
    exe=shutil.which(a.bpp)
    if not a.prepare_only and not exe:
        p.error('BPP 4.8.8 not found')
    plan=prepare(a)
    if a.prepare_only:
        return
    exe=str(Path(exe).resolve())
    (a.out/'binary.sha256').write_text(sha(exe)+'  bpp\n')
    with concurrent.futures.ThreadPoolExecutor(max_workers=min(a.jobs,a.chains)) as pool:
        futures=[pool.submit(run_one,exe,a.out/item['directory']) for item in plan]
        for f in concurrent.futures.as_completed(futures):
            f.result()
    summarize(a.out)


if __name__=='__main__':
    main()
