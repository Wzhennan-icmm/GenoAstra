#!/usr/bin/env python3
"""Resample an independent panel on an existing 11-species GenoAstra run.

Place under bench/ in the source tree or run at the repository root.
The 650-window pool is predeclared. IDs always refer to this pool, never
to the previous 100-window analysis. The 'strict' control deliberately
includes unscreened windows, and 'synteny' is the primary analysis.
"""
import argparse
import bisect
import concurrent.futures
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path
import shutil
import subprocess
import sys
from types import SimpleNamespace
from unittest.mock import patch

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str((BASE if (BASE/'scripts/mumsyn.py').exists() else Path.cwd())/'scripts'))
import mumsyn as m

REF = 'Osat'
NAMES = set('Osat Oruf Oniv Obar Ogla Oglu Olon Omer Opun Obra Lper'.split())
GAP = 10000


def rows(p):
    with Path(p).open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write(p, data):
    with Path(p).open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(data[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(data)


def read_prior(path, state):
    lengths = {g['name']: dict(g['seqs']) for g in state['genomes']}
    if set(lengths) != NAMES:
        raise ValueError("Require the same 11 assemblies")
    seen = defaultdict(set)
    old = defaultdict(list)
    for r in rows(path):
        name, chrom, lid = r['species'], r['sequence'], r['locus']
        a, b = int(r['start']), int(r['end'])
        if not 1 <= a <= b <= lengths[name][chrom] or name in seen[lid]:
            raise ValueError((name, chrom, lid, a, b))
        seen[lid].add(name)
        old[name,chrom].append((a,b))
    if len(seen) != 100 or any(v != NAMES for v in seen.values()):
        raise ValueError("--old must contain the 100 original windows in all 11 assemblies")
    for v in old.values():
        v.sort()
        if any(c-b-1<GAP for (_,b),(c,_) in zip(v,v[1:])):
            raise ValueError('Unexpected spacing within original windows')
    return old


def distance(regions, start, end):
    """Minimum number of intervening bases; negative means overlap."""
    if not regions:
        return None
    i = bisect.bisect_left(regions, (start,))
    return min(([start-regions[i-1][1]-1] if i else []) +
               ([regions[i][0]-end-1] if i<len(regions) else []))


def sample(state, args, dest, old):
    # GenoAstra builds one CoverIndex per query, in state order.
    # Enforce the holdout before the sampler can reserve any interval.
    order = iter(g['name'] for g in state['genomes'] if g['name'] != REF)
    class HoldoutIndex(m.CoverIndex):
        def __init__(self, *a):
            super().__init__(*a)
            self.sp = next(order)

        def map(self, seq, ws, we, strict=False):
            d = distance(old.get((REF,seq)), ws, we)
            if d is not None and d < GAP:
                return None
            x = super().map(seq,ws,we,strict)
            if x is None:
                return None
            d = distance(old.get((self.sp,x[0])), x[1], x[2])
            return x if d is None or d >= GAP else None
    with patch.object(m, 'CoverIndex', HoldoutIndex):
        ids, names, ref = m.sample_loci(state, args, str(dest))
    assert next(order,None) is None and ref == REF and len(ids) >= args.count
    # Audit all coordinates independently of the exclusion test.
    coords = rows(dest/'loci.tsv')
    regions = {k:{} for k in ids}
    hits = defaultdict(list)
    olddist = defaultdict(list)
    for r in coords:
        name, chrom, lid = r['species'], r['sequence'], r['locus']
        a,b = int(r['start']), int(r['end'])
        assert name not in regions[lid]
        regions[lid][name] = (chrom,a,b,r['strand'],float(r['alignment_identity']))
        hits[name,chrom].append((a,b))
        olddist[name].extend(max(a-y,x-b)-1 for x,y in old.get((name,chrom),[]))
    newdist = defaultdict(list)
    for (name,chrom), arr in hits.items():
        arr.sort()
        newdist[name].extend(c-b-1 for (_,b),(c,_) in zip(arr,arr[1:]))
    spacing = []
    for n in names:
        if any(v < GAP for v in olddist[n]+newdist[n]):
            raise ValueError("Spacing violation for "+n)
        spacing.append(dict(species=n, min_old_new_bp=min(olddist[n],default='NA'),
                            min_new_new_bp=min(newdist[n],default='NA')))
    write(dest/'spacing.tsv',spacing)
    assert all(set(v)==NAMES for v in regions.values())
    return ids,names,coords,[(regions[lid],m.read_fasta_str(dest/'loci'/(lid+'.fa'))) for lid in ids]


def groups(decisions, count):
    ids = [r['locus'] for r in decisions]
    syn = [r['locus'] for r in decisions if r['sequence_screen']=='supported' and r['block']=='1']
    flanked = {r['locus'] for r in decisions if r['kept']=='1'}
    assert flanked == {r['locus'] for r in decisions if r['locus'] in syn and r['flanks']=='1'}
    sets = {'strict':ids[:count], 'synteny':syn[:count],
            'flanked':[x for x in syn[:count] if x in flanked],
            'strict_synteny':[x for x in ids[:count] if x in syn],
            'strict_flanked':[x for x in ids[:count] if x in flanked]}
    if len(syn)<count:
        print('WARNING fewer synteny positives than requested, retaining all',len(syn))
    return sets


def align(dest, names, ids, threads):
    exe = shutil.which('mafft')
    def one(k):
        src = dest/'loci'/(k+'.fa')
        dst = dest/'loci'/(k+'.aln.fa')
        m.run_mafft(exe,'--auto --quiet',str(src),str(dst),1)
        data = dict(m.checked_alignment(src,dst))
        assert set(data)==set(names)
        return k,data
    with concurrent.futures.ThreadPoolExecutor(max_workers=threads) as ex:
        return dict(ex.map(one,ids))


def export(path, names, lids, coords, msa):
    path.mkdir()
    (path/'kept.txt').write_text(''.join(k+'\n' for k in lids))
    if not lids:
        return {'loci':0}
    keys = set(lids)
    tbl = [r for r in coords if r['locus'] in keys]
    assert len(tbl)==len(names)*len(lids)
    write(path/'loci.tsv',tbl)
    data = [(n,''.join(msa[k][n] for k in lids)) for n in names]
    m.write_fasta(path/'concat.aln.fa',data)
    pos = 1
    with (path/'partitions.nex').open('w') as f:
        f.write('#nexus\nbegin sets;\n')
        for k in lids:
            end = pos+len(msa[k][REF])-1
            f.write('  charset %s = %d-%d;\n' % (k,pos,end))
            pos = end+1
        f.write('end;\n')
    assert all(len(seq)==pos-1 for n,seq in data)
    stats = dict(loci=len(lids), chromosomes=dict(Counter(r['sequence'] for r in tbl if r['species']==REF)),
                 **m.alignment_stats(data))
    (path/'stats.json').write_text(json.dumps(stats, indent=2)+'\n')
    print('MATRIX',path.name,json.dumps(stats),flush=True)
    return stats


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--old',type=Path,required=True)
    ap.add_argument('--count',type=int,default=180)
    ap.add_argument('--pool',type=int,default=650)
    ap.add_argument('--seed',type=int,default=42037)
    ap.add_argument('--out',default='run')
    ap.add_argument('--extra',action='append',default=[])
    ap.add_argument('--threads',type=int,default=4)
    opts = ap.parse_args()
    if not 1 <= opts.count <= opts.pool or opts.threads<1:
        ap.error("Require 1 <= count <= pool and positive thread count")
    state = m.load_state(opts.out)
    metrics = m._tree_inputs(opts.out,state,REF,building=True)
    old = read_prior(opts.old, state)
    args = SimpleNamespace(tree_ref=REF,locus_len=1000,locus_min_gap=GAP,strict_loci=True,
                           max_n_frac=0,orthology='off',loci=opts.pool,seed=opts.seed,out=opts.out,
                           count=opts.count,threads=opts.threads,orthology_fasta=opts.extra,
                           block_gap=250000,min_block=100000,min_block_alns=1,
                           orthology_min_loci=1,orthology_coverage=80,copy_identity=80,
                           flank_bp=1000,flank_radius=50000)
    dest = Path(opts.out)/'resample'
    dest.mkdir()
    ids,names,coords,loci = sample(state,args,dest,old)
    print('POOL',len(ids),'SEED',opts.seed,flush=True)
    args.orthology = 'flanked'
    extras = m._orthology_settings(args,names)
    if set(extras) != {'Ogla','Osat','Olon','Obra'}:
        raise ValueError('Supply full assemblies of Osat, Ogla, Olon and Obra via --extra')
    extra_hashes = {n:m.sha256_file(p) for n,p in extras.items()}
    retained = m._orthology_select(state,args,str(dest),REF,loci)
    tab = dest/'orthology'
    decisions = rows(tab/'decisions.tsv')
    assert rows(tab/'candidates.tsv') == coords
    assert ids == [r['locus'] for r in decisions]
    assert retained == [i for i,r in enumerate(decisions) if r['kept']=='1']
    sets = groups(decisions,opts.count)
    matrix = [{**d,**{key:int(d['locus'] in val) for key,val in sets.items()}} for d in decisions]
    write(dest/'membership.tsv',matrix)
    print('PANELS', {k:len(v) for k,v in sets.items()},flush=True)
    union = set().union(*sets.values())
    msa = align(dest,names,[k for k in ids if k in union],opts.threads)
    write(dest/'per_locus.tsv',[dict(locus=k,**m.alignment_stats(list(v.items()))) for k,v in msa.items()])
    sums = {k:export(dest/k,names,v,coords,msa) for k,v in sets.items()}
    assert metrics==m._tree_inputs(opts.out,state,REF)
    assert all(m.sha256_file(p)==extra_hashes[n] for n,p in extras.items())
    summary = dict(arguments=vars(args),pool_obtained=len(ids),alignment_inputs=metrics,
                   old_sha256=m.sha256_file(opts.old),full_sha256=extra_hashes,matrices=sums,
                   rules='First count strict candidates and, separately, first count synteny positives in draw order. Flanked is nested within synteny.',
                   mafft_opts='--auto --quiet --thread 1',python=sys.version,
                   mafft=subprocess.run(['mafft','--version'],stdout=subprocess.PIPE,
                                        stderr=subprocess.STDOUT,text=True).stdout.strip())
    (dest/'resample.json').write_text(json.dumps(summary,indent=2)+'\n')


if __name__=='__main__':
    main()
