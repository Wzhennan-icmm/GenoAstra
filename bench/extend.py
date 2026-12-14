#!/usr/bin/env python3
"""Matched-window sensitivity to three additional individuals and a replacement assembly.

Run in the GenoAstra source root with minimap2, BLAST+, MAFFT, IQ-TREE 2.
Keep the starts, taxa and ancestral relationship under study separate from selection.
The additional records represent individuals or assembly versions of existing species.
"""
import argparse
import collections
import concurrent.futures
import csv
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0,str(Path("scripts").resolve()))
import genoastra_orthology as ortho
import mumsyn as m

BASE = 'Osat Oruf Oniv Obar Ogla Oglu Olon Omer Opun Obra Lper'.split()
ADD = ['NH281','NH271','CW09']
REV = 'OgluRS3'
EXTRA = ADD+[REV]


def table(p, rows):
    with p.open('w',newline='',encoding='utf8') as f:
        w = csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def readfa(p):
    seqs = m.read_fasta_str(p)
    if len(seqs)!=len(dict(seqs)):
        raise ValueError('Duplicate FASTA ID in '+str(p))
    return {k:v.upper() for k,v in seqs}


def input_rows(label, path, coords, ids):
    if not re.fullmatch(r'[A-Za-z][A-Za-z0-9_]*', label):
        raise ValueError('Bad analysis label')
    fasta=path/'concat.aln.fa'
    matrix=readfa(fasta if fasta.is_file() else path/'concat.fa')
    assert set(matrix)==set(BASE)
    parts=re.findall(r'charset\s+(\w+)\s*=\s*(\d+)\s*-\s*(\d+)\s*;', (path/'partitions.nex').read_text(),re.I)
    assert parts and len(parts)==len({n for n,_,_ in parts})
    chosen=set(ids.read_text().split()) if ids else {k for k,a,b in parts}
    assert chosen and chosen<={k for k,a,b in parts}
    with (coords or path/'loci.tsv').open() as f:
        ref=[r for r in csv.DictReader(f,delimiter='\t') if r['species']=='Osat' and r['locus'] in chosen]
    by_id={r['locus']:r for r in ref}
    assert len(by_id)==len(ref) and set(by_id)==chosen
    end=0
    output={}
    for name,a,b in parts:
        assert end+1==int(a) and int(b)>=int(a)
        end=int(b)
        if name not in chosen:
            continue
        r=by_id[name]
        lo,hi=int(r['start']),int(r['end'])
        assert r['strand']=='+' and 1<=lo<=hi
        seqs={sp:matrix[sp][int(a)-1:end] for sp in BASE}
        pos=ortho.Region(r['sequence'],lo,hi,'+')
        assert len(seqs['Osat'].replace('-',''))==hi-lo+1
        output[label+'__'+name]=dict(label=label,locus=name,ref=pos,seqs=seqs)
    assert all(len(x)==end for x in matrix.values())
    return output


def queries(data,ref,out,radius):
    wanted=collections.defaultdict(list)
    for key,d in data.items():
        wanted[d['ref'].chrom].append(key)
    fragments={}
    for name,s in ortho.fasta(ref):
        for key in wanted.get(name,[]):
            pos=data[key]['ref']
            assert key not in fragments
            assert s[pos.lo-1:pos.hi].decode()==data[key]['seqs']['Osat'].replace('-','')
            start=max(0,pos.lo-1-radius)
            fragments[key]=s[start:pos.hi+radius].decode()
            data[key]['query']=(pos.lo-1-start,pos.hi-start,len(fragments[key]))
    assert set(fragments)==set(data)
    m.write_fasta(out,[(key,fragments[key]) for key in data])


def project(qinfo,p):
    """minimap2 cg is in target order. Inputs PAF and qinfo are 0-based half-open."""
    a,b,n=qinfo
    qs,qe=int(p[2]),int(p[3])
    if not qs<=a<b<=qe:
        return None
    assert int(p[1])==n and p[4] in ('+','-')
    reverse=p[4]=='-'
    if reverse:
        qs,qe=n-qe,n-qs
        a,b=n-b,n-a
    q,t=qs,int(p[7])
    start=end=None
    left=right=paired=0
    cg,=[v[5:] for v in p[12:] if v.startswith('cg:Z:')]
    for num,op in re.findall(r'(\d+)([MIDN=X])',cg):
        k=int(num)
        if op in 'M=X':
            if q<=a<q+k:
                start=t+a-q
            if q<=b-1<q+k:
                end=t+b-q
            left+=max(0,min(q+k,a)-q)
            right+=max(0,q+k-max(q,b))
            paired+=max(0,min(q+k,b)-max(q,a))
        if op in 'MI=X':
            q+=k
        if op in 'MDN=X':
            t+=k
    assert q==qe and t==int(p[8]),(cg,p[:12],q,t)
    if start is None or end is None:
        return None
    assert 0<=start<end<=int(p[6])
    if reverse:
        left,right=right,left
    return ortho.Region(p[5],start+1,end,p[4]),left,right,paired


def project_assembly(sp,path,data,queryfile,out,args):
    hits=collections.defaultdict(dict)
    paf=out/(sp+'.paf')
    with paf.open('w') as f:
        subprocess.run(['minimap2','-cx','asm20','-N','50','-p','0.5','--secondary=yes',
                        '-t',str(args.threads),str(path),str(queryfile)],stdout=f,check=True)
    with paf.open() as f:
        for line in f:
            p=line.rstrip().split('\t')
            key=p[0]
            r=project(data[key]['query'],p)
            if not r:
                continue
            pos,l,rgt,num=r
            if num*100<80*(data[key]['ref'].hi-data[key]['ref'].lo+1):
                continue
            q=int(p[11])
            if pos not in hits[key] or q>hits[key][pos][0]:
                hits[key][pos]=(q,l,rgt,num)
    primary={"South2":["GWHESRB00000009","GWHESRB00000006","GWHESRB00000005","GWHESRB00000008","GWHESRB00000003","GWHESRB00000001","GWHESRB00000010","GWHESRB00000012","GWHESRB00000002","GWHESRB00000004","GWHESRB00000007","GWHESRB00000011"],"NH271":["CM124318.1","CM124320.1","CM124319.1","CM124321.1","CM124323.1","CM124328.1","CM124322.1","CM124324.1","CM124325.1","CM124329.1","CM124327.1","CM124326.1"],"NH281":["CM124282.1","CM124284.1","CM124283.1","CM124285.1","CM124287.1","CM124292.1","CM124288.1","CM124286.1","CM124289.1","CM124293.1","CM124291.1","CM124290.1"],"CW09":["CM124378.1","CM124380.1","CM124379.1","CM124381.1","CM124388.1","CM124383.1","CM124384.1","CM124385.1","CM124382.1","CM124387.1","CM124389.1","CM124386.1"],"OgluRS3":["CM002512.2","CM002517.2","CM002516.2","CM002518.2","CM002520.2","CM002514.2","CM002519.2","CM002521.2","CM002522.2","CM002515.2","CM002513.2","CM002523.2"]}[sp]
    pending=collections.defaultdict(list)
    rows={}
    for key in data:
        row=dict(key=key,sample=sp,projections=len(hits[key]),sequence='.',start='.',end='.',
                 strand='.',mapq='.',left_bp='.',right_bp='.',aligned_core_bp='.',status='no_projection')
        rows[key]=row
        if len(hits[key])>1:
            row['status']='multiple_projections'
        elif len(hits[key])==1:
            (pos,(q,l,rgt,num)),=hits[key].items()
            row.update(sequence=pos.chrom,start=pos.lo,end=pos.hi,strand=pos.strand,mapq=q,
                       left_bp=l,right_bp=rgt,aligned_core_bp=num)
            size=data[key]['ref'].hi-data[key]['ref'].lo+1
            if pos.chrom not in primary:
                row['status']='outside_primary'
            elif q<20 or q==255:
                row['status']='low_mapping_quality'
            elif min(l,rgt)<args.min_flank:
                row['status']='short_flank'
            elif not 0.8*size<=pos.hi-pos.lo+1<=1.25*size:
                row['status']='size'
            else:
                pending[pos.chrom].append((pos.lo,pos.hi,key,pos))
                row['status']='pending'
    for chrom,seq in ortho.fasta(path):
        intervals=sorted(pending.pop(chrom,[]))
        for i,(a,b,key,pos) in enumerate(intervals):
            if any(c<=b and d>=a for c,d,k,_ in intervals if k!=key):
                rows[key]['status']='overlap'
                continue
            part=seq[a-1:b]
            if pos.strand=='-':
                part=part.translate(ortho.RC)[::-1]
            assert len(part)==b-a+1
            if set(part)-set(b'ACGT'):
                rows[key]['status']='ambiguous_bases'
                continue
            rows[key]['status']='mapped'
            data[key][sp]=(pos,part.decode())
    assert not pending
    print('PROJECTION',sp,dict(collections.Counter(r['status'] for r in rows.values())),flush=True)
    return rows


def screen(data,paths,ref,out,args):
    ok=[key for key,d in data.items() if all(k in d for k in paths)]
    if not ok:
        raise ValueError('No common projections')
    loci=[]
    for key in ok:
        d=data[key]
        coords={'Osat':d['ref']}
        seqs=[('Osat',d['seqs']['Osat'].replace('-',''))]
        for sp in paths:
            pos,seq=d[sp]
            coords[sp]=pos
            seqs.append((sp,seq))
        loci.append((coords,seqs))
    print('SCREEN',len(ok),'jointly projected intervals',flush=True)
    table(out/'screen_ids.tsv',[dict(screen_id='locus_%04d'%i,key=k) for i,k in enumerate(ok,1)])
    calls=ortho.screen(loci,{'Osat':ref,**paths},'Osat',out/'orthology',threads=args.threads)
    assert len(calls)==len(ok)
    return dict(zip(ok,calls))


def add_sequences(key,d,out):
    with tempfile.TemporaryDirectory() as td:
        work=Path(td)
        m.write_fasta(work/'original.fa',list(d['seqs'].items()))
        m.write_fasta(work/'add.fa',[(sp,d[sp][1]) for sp in EXTRA])
        with (work/'all.fa').open('w') as f:
            subprocess.run(['mafft','--quiet','--nuc','--thread','1','--add','add.fa',
                            '--keeplength','original.fa'],cwd=td,stdout=f,check=True)
        seqs=readfa(work/'all.fa')
    assert set(seqs)==set(BASE+EXTRA) and len(set(map(len,seqs.values())))==1
    assert all(seqs[k]==v for k,v in d['seqs'].items())
    d['joint']=seqs
    rows=[]
    for sp in EXTRA:
        n=len(d[sp][1])
        retained=len(seqs[sp].replace('-',''))
        assert retained<=n
        rows.append(dict(key=key,sample=sp,bases=n,retained=retained,
                         insertion_bases_clipped=n-retained))
    return rows


def branch(nw,taxa):
    tips=frozenset(taxa)
    clades={}
    def visit(node):
        if not node.children:
            return frozenset([node.name])
        group=frozenset().union(*(visit(x) for x in node.children))
        if node.parent is not None:
            side=tips-group if 'Lper' in group else group
            clades[side]=node.support or '.'
        return group
    assert visit(m.parse_newick(nw))==tips
    asia=frozenset(['Osat','Oruf','Oniv','CW09'])&tips
    africa=frozenset(['Obar','Ogla','NH281','NH271'])&tips
    america=frozenset([REV,'Oglu','South2'])&tips
    assert len(america&{REV,'Oglu'})==1
    focal=asia|africa|america
    result=dict(asian_clade=clades.get(asia,'.'),african_clade=clades.get(africa,'.'),
                american_clade=clades.get(america,'.') if len(america)>1 else 'single',
                focal_group=clades.get(focal,'.'),topology='other',ufboot='.')
    if all(g in clades for g in [asia,africa,focal]) and (len(america)==1 or america in clades):
        for code,group in [('A',africa|america),('B',asia|africa),('C',asia|america)]:
            if group in clades:
                result.update(topology=code,ufboot=clades[group])
    return result


def infer(label,group,keys,data,out,args,iqtree):
    dest=out/label/group
    dest.mkdir(parents=True)
    taxa=[REV if sp=='Oglu' and group in ('replaced','combined') else sp for sp in BASE]
    if group in ('added','combined'):
        taxa+=ADD
    recs=[(sp,''.join(data[k]['joint'][sp] for k in keys)) for sp in taxa]
    m.write_fasta(dest/'concat.aln.fa',recs)
    cursor=0
    with (dest/'partitions.nex').open('w') as f:
        print('#nexus\nbegin sets;',file=f)
        for k in keys:
            start=cursor+1
            cursor+=len(data[k]['joint']['Osat'])
            print('  charset %s = %d-%d;'%(data[k]['locus'],start,cursor),file=f)
        print('end;',file=f)
    cmd=[iqtree,'-s','concat.aln.fa','--prefix','ml','-T','1','-m','GTR+G','-o','Lper',
         '--seed',str(args.seed),'-B','1000']
    with (dest/'console.log').open('w') as f:
        p=subprocess.run(cmd,cwd=dest,stdout=f,stderr=subprocess.STDOUT)
    if p.returncode:
        raise RuntimeError((dest/'console.log').read_text()[-1500:])
    nw=(dest/'ml.treefile').read_text().strip()
    result=dict(panel=label,design=group,loci=len(keys),tips=len(taxa),**m.alignment_stats(recs),
                **branch(nw,taxa),newick=nw)
    print('EXTENDED_TREE',json.dumps(result),flush=True)
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for suffix,default in [('', 'old'),('second-', 'new')]:
        p.add_argument('--'+suffix+'align',type=Path,required=not suffix)
        p.add_argument('--'+suffix+'label',default=default)
        p.add_argument('--'+suffix+'coords',type=Path)
        p.add_argument('--'+suffix+'ids',type=Path)
    p.add_argument('--ref',type=Path,required=True)
    p.add_argument('--extra',action='append',required=True,metavar='ID=FILE')
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--threads',type=int,default=4)
    p.add_argument('--radius',type=int,default=10000)
    p.add_argument('--min-flank',type=int,default=1000)
    p.add_argument('--seed',type=int,default=37)
    args=p.parse_args()
    out=args.out
    paths={k:Path(v) for k,v in (s.split('=',1) for s in args.extra)}
    if 'South2' in paths:
        ADD.append('South2')
        EXTRA.append('South2')
    assert set(paths)==set(EXTRA) and len(args.extra)==len(EXTRA)
    assert len(set(f.resolve() for f in paths.values()))==len(EXTRA)
    assert 1<=args.min_flank<=args.radius and args.threads>=1
    if args.second_align:
        assert args.label!=args.second_label
    iqtree=shutil.which('iqtree2') or shutil.which('iqtree')
    if not iqtree:
        raise ValueError('Missing IQ-TREE')
    data=input_rows(args.label,args.align,args.coords,args.ids)
    if args.second_align:
        data.update(input_rows(args.second_label,args.second_align,args.second_coords,args.second_ids))
    out.mkdir(parents=True,exist_ok=False)
    files={}
    for sp,path in {'Osat':args.ref,**paths}.items():
        with path.open('rb') as f:
            files[sp]=dict(path=str(path),sha256=hashlib.file_digest(f,'sha256').hexdigest())
    versions={}
    for exe,opt in [('minimap2','--version'),('blastn','-version'),('mafft','--version'),(iqtree,'--version')]:
        versions[exe]=subprocess.check_output([exe,opt],stderr=subprocess.STDOUT,text=True).strip().splitlines()[0]
    (out/'parameters.json').write_text(json.dumps(dict(command=sys.argv,files=files,versions=versions,
         method='minimap2 asm20 -c -N50 -p0.5, core 80%, paired endpoints, unique projection, MAPQ >=20, '
                'length 80-125%, no N or overlap, GenoAstra reciprocal 80/80 on Osat and added profiles, '
                'MAFFT --add --keeplength, IQ-TREE GTR+G -B 1000, Lper, single-thread fits',
         radius=args.radius,min_flank=args.min_flank,seed=args.seed),indent=2)+'\n')
    qfile=out/'ref_fragments.fa'
    queries(data,args.ref,qfile,args.radius)
    maps={sp:project_assembly(sp,path,data,qfile,out,args) for sp,path in paths.items()}
    table(out/'projections.tsv',[v for records in maps.values() for v in records.values()])
    calls=screen(data,paths,args.ref,out,args)
    with concurrent.futures.ThreadPoolExecutor(args.threads) as pool:
        results=list(pool.map(lambda k:add_sequences(k,data[k],out),[k for k,s in calls.items() if s=='supported']))
    keep=[v for rows in results for v in rows]
    if not keep:
        raise ValueError('No retained intervals after reciprocal screening')
    table(out/'addition.tsv',keep)
    too_many={r['key'] for r in keep if r['retained']<0.8*r['bases']}
    decisions=[]
    tasks=[]
    for label in dict.fromkeys(d['label'] for d in data.values()):
        selected=[]
        for key,d in data.items():
            if d['label']!=label:
                continue
            reason='clipped_over_20pct' if key in too_many else calls.get(key,'projection_failed')
            if reason=='supported':
                selected.append(key)
            decisions.append(dict(panel=label,locus=d['locus'],refseq=d['ref'].chrom,start=d['ref'].lo,
                           end=d['ref'].hi,**{sp:rows[key]['status'] for sp,rows in maps.items()},status=reason))
        print('COUNT',label,len(selected),flush=True)
        if selected:
            for group in ('control','replaced','added','combined'):
                tasks.append((label,group,selected))
    table(out/'decisions.tsv',decisions)
    with concurrent.futures.ThreadPoolExecutor(args.threads) as pool:
        rows=list(pool.map(lambda task:infer(*task,data,out,args,iqtree),tasks))
    if rows:
        table(out/'summary.tsv',rows)


if __name__=='__main__':
    main()
