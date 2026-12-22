#!/usr/bin/env python3
"""IQ-TREE single-window estimates, ASTRAL-III and concordance factors.
Run get_astral.sh first. Arguments: panel directory and new results directory.
A locus with no parsimony-informative column is excluded from tree inference.
"""
import re, csv, sys, os, subprocess, shutil, hashlib, tempfile
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
from dataclasses import dataclass
assert __debug__
IQ=shutil.which('iqtree2') or shutil.which('iqtree')
JAR=Path(os.getenv('ASTRAL_JAR','Astral/astral.5.7.8.jar')).resolve()
def read(path):
    with path.open() as f:return list(csv.DictReader((r for r in f if not r.startswith('#')),delimiter='\t'))
def write(path,header,rows):
    with path.open('w') as out:
        w=csv.writer(out,delimiter='\t',lineterminator='\n')
        w.writerow(header.split() if isinstance(header,str) else header)
        w.writerows(rows)
def fasta(path):
    seq={}
    for l in path.read_text().splitlines():
        if l.startswith('>'):
            t=l[1:].strip()
            assert t not in seq
            seq[t]=''
        else:seq[t]+=l.strip().upper()
    return seq
def execute(args,cwd,log):
    with (cwd/log).open('w') as f:
        print(*args,file=f,flush=True)
        p=subprocess.run(args,cwd=cwd,stdout=f,stderr=subprocess.STDOUT,env=dict(os.environ,OMP_NUM_THREADS='1'))
    if p.returncode:
        raise RuntimeError(' '.join(map(str,args))+'\n'+(cwd/log).read_text(errors='replace')[-1700:])
@dataclass
class Node:
    children:list
    label:str=''
    length:str=''
    def render(self,labels=True):
        if not self.children:return self.label
        return '('+','.join(c.render(labels) for c in self.children)+')'+(self.label if labels else '')
    def leaves(self):
        if not self.children:return frozenset([self.label])
        return frozenset().union(*(c.leaves() for c in self.children))
    def shrink(self):
        new=[]
        for c in self.children:
            c.shrink()
            if c.children and (not c.label or float(c.label)<50 or (c.length and float(c.length)<=1e-6)):
                new.extend(c.children)
            else:new.append(c)
        self.children=new
def parse(s):
    # ASTRAL -t 2 labels are single-quoted bracket lists with embedded ';'.
    s=s.strip()
    assert s.endswith(';')
    i=0
    def token():
        nonlocal i
        start=i
        if s[i] in "'[":
            end="'" if s[i]=="'" else ']'
            i=s.index(end,i+1)+1
        else:
            while i<len(s) and s[i] not in '(),:;':i+=1
        return s[start:i].strip().strip("'")
    def node():
        nonlocal i
        children=[]
        if s[i]=='(':
            i+=1
            children.append(node())
            while s[i]==',':
                i+=1
                children.append(node())
            assert s[i]==')',s[i:i+80]
            i+=1
        label=token()
        z=''
        if s[i]==':':
            i+=1
            z=token()
        return Node(children,label,z)
    root=node()
    assert i==len(s)-1,(i,s[i:i+90])
    return root
def key(side,tips):
    return ','.join(min(sorted(side),sorted(tips-side),key=lambda a:(len(a),a)))
def splits(tree):
    tips=tree.leaves()
    out={}
    def rec(node):
        for child in node.children:
            if not child.children:continue
            side=child.leaves()
            if 1<len(side)<len(tips)-1:
                k=key(side,tips)
                if k not in out or child.label:out[k]=child
            rec(child)
    rec(tree)
    return out
def make_alignment(seq):
    return ''.join('>'+t+'\n'+s+'\n' for t,s in seq.items())
def infer(item):
    index,r=item
    tag=r['anchor']
    start=int(r['concat_start1'])-1
    stop=int(r['concat_end1'])
    assert stop-start==int(r['length'])
    seq={t:s[start:stop] for t,s in alignment.items() if s[start:stop].strip('-?N')}
    assert len(seq)==int(r['callable_taxa'])
    pi=sum(sum(n>=2 for c,n in Counter(col).items() if c in 'ACGT')>=2 for col in zip(*seq.values()))
    seed=int(hashlib.sha256(('trees/'+tag).encode()).hexdigest()[:7],16)+1
    info=[index,tag,r['chr'],len(seq),stop-start,pi,seed]
    if not pi:return info+['no_PI',0,0,'-'],'','',''
    with tempfile.TemporaryDirectory() as d:
        wd=Path(d)
        (wd/'gene.fa').write_text(make_alignment(seq))
        args=[IQ,'-s','gene.fa','-m','HKY','-nt','1','-alrt','1000','-keep-ident','-seed',str(seed),'-pre','gene','-redo']
        execute(args,wd,'run.log')
        raw=(wd/'gene.treefile').read_text().strip()
        t=parse(raw)
        assert t.leaves()==set(seq)
        n=len(splits(t))
        full=t.render(False)+';'
        t.shrink()
        m=len(splits(t))
        weak=t.render(False)+';' if m>0 else ''
        return info+['included',n,m,hashlib.sha256(raw.encode()).hexdigest()],raw,full,weak
def run_astral(loci,name):
    f=out/(name+'.annotated.nwk')
    execute(['java','-Xmx5G','-jar',JAR,'-i',loci,'-t','2','-o',f.name],out,name+'.log')
    t=parse(f.read_text())
    assert t.leaves()==tips
    p=splits(t)
    assert len(p)==len(tips)-3,(name,len(p),len(tips)-3)
    meta={}
    for k,n in p.items():
        x=dict(re.findall(r'(\w+)=([^;\]]+)',n.label))
        assert all(a in x for a in ('q1','q2','q3','pp1')),(k,n.label)
        meta[k]=x
        n.label=x['pp1']
    t.label=''
    # ASTRAL emits an artificial root on a pendant edge. Suppress it so
    # IQ-TREE does not treat the complementary singleton as a CF row.
    if len(t.children)==2:
        leaf,inner=sorted(t.children,key=lambda n:len(n.leaves()))
        assert len(leaf.leaves())==1 and len(inner.children)==2
        t.children=[leaf]+inner.children
    assert len(t.children)==3 and set(splits(t))==set(meta)
    (out/(name+'.nwk')).write_text(t.render()+';\n')
    return meta
def concordance(name):
    execute([IQ,'-t',name+'.nwk','--gcf','genes.nwk','-s','sites.fa','--scf','200','--cf-quartet','-nt','1','-seed','41399','-pre',name+'_cf','-redo'],out,name+'_cf.log.txt')
    tr=parse((out/(name+'_cf.cf.branch')).read_text())
    assert tr.leaves()==tips
    db={r['ID']:r for r in read(out/(name+'_cf.cf.stat'))}
    table={k:db[node.label] for k,node in splits(tr).items()}
    assert len(table)==len(db)==len(tips)-3
    assert len({r['ID'] for r in table.values()})==len(table)
    for r in table.values():
        for field in ['gCF','sCF','gDF1','gDF2','sDF1','sDF2']:assert field in r
    return table
def cached_or_new(panel):
    cache=os.getenv('TREE_CACHE')
    if cache:
        source=Path(cache)
        assert (source/'sites.fa').read_bytes()==(out/'sites.fa').read_bytes()
        cached=read(source/'locus_stats.tsv')
        assert [r['anchor'] for r in cached]==[r['anchor'] for r in loci]
        for f in ('genes.nwk','genes_sh50.nwk','genes_raw.nwk','locus_stats.tsv'):
            if (source/f).resolve()!=(out/f).resolve():shutil.copyfile(source/f,out/f)
        return
    rows=[]
    with ThreadPoolExecutor(max_workers=4) as pool:
        for v in pool.map(infer,enumerate(loci,1)):
            rows.append(v)
            if len(rows)%40==0:print('PROGRESS',panel,len(rows),flush=True)
    write(out/'locus_stats.tsv','index anchor chr taxa sites parsimony_informative seed status edges retained_edges raw_tree_sha256',[v[0] for v in rows])
    for i,f in enumerate(['genes_raw.nwk','genes.nwk','genes_sh50.nwk'],1):
        (out/f).write_text(''.join(v[i]+'\n' for v in rows if v[i]))
def run():
    global alignment,loci,tips,out
    src,out=map(Path,sys.argv[1:3])
    panel=src.name
    assert IQ and JAR.is_file(),(IQ,JAR)
    out.mkdir(parents=True,exist_ok=True)
    db={r['species']:r['code'] for r in read(src/'taxa.tsv')}
    db.update({v:v for v in db.values()})
    alignment={db[t]:s for t,s in fasta(src/'alignment.fa').items()}
    tips=set(alignment)
    assert tips==set(db.values())
    loci=read(src/'loci.tsv')
    assert {len(s) for s in alignment.values()}=={int(loci[-1]['concat_end1'])}
    assert int(loci[0]['concat_start1'])==1
    assert all(int(a['concat_end1'])+1==int(b['concat_start1']) for a,b in zip(loci,loci[1:]))
    (out/'sites.fa').write_text(make_alignment(alignment))
    concat=parse(re.sub(r'(?<=[(,])([A-Za-z_]+)(?=[:,)])',lambda m:db[m[1]],(src/'tree.nwk').read_text().strip()))
    assert concat.leaves()==tips
    (out/'concat.nwk').write_text(concat.render()+';\n')
    ml={k:n.label for k,n in splits(concat).items()}
    assert len(ml)==len(tips)-3
    cached_or_new(panel)
    raw=read(out/'locus_stats.tsv')
    n=sum(r['status']=='included' for r in raw)
    m=sum(int(r['retained_edges'])>0 for r in raw)
    assert n==len((out/'genes.nwk').read_text().splitlines())
    assert m==len((out/'genes_sh50.nwk').read_text().splitlines())
    print('VERIFY',panel,len(loci),n,m,flush=True)
    primary=run_astral('genes.nwk','astral')
    sensitivity=run_astral('genes_sh50.nwk','astral_sh50')
    rf=len(set(primary)^set(ml))
    stable=len(set(primary)^set(sensitivity))
    print('PASS ASTRAL',panel,rf,stable,flush=True)
    tables={'astral':concordance('astral'),'concat':concordance('concat')}
    assert tables['astral'].keys()==primary.keys() and tables['concat'].keys()==ml.keys()
    fields='ID gCF gDF1 gDF2 gDFP gN gCF_N gDF1_N gDF2_N gDFP_N sCF sDF1 sDF2 sN sCF_N sDF1_N sDF2_N'.split()
    astral_fields='pp1 q1 q2 q3 f1 f2 f3 EN'.split()
    rows=[]
    for ref,table in tables.items():
        for k,v in sorted(table.items()):
            assert sum(int(float(v[t])) for t in ['gCF_N','gDF1_N','gDF2_N','gDFP_N'])==int(float(v['gN']))
            row=[panel,ref,k,ml.get(k,'-'),int(k in primary),int(k in sensitivity),sensitivity.get(k,{}).get('pp1','-')]
            row+=[primary.get(k,{}).get(t,'-') for t in astral_fields]+[v.get(t,'NA') for t in fields]
            rows.append(row)
    write(out/'concordance.tsv','panel reference side concat_UFBoot in_ASTRAL in_SH50 SH50_pp'.split()+astral_fields+fields,rows)
    write(out/'rf.tsv','panel tips loci trees_used SH50_trees total_gene_edges SH50_gene_edges RF_AS_ML RF_AS_SH50 RF_ML_SH50',
          [[panel,len(tips),len(loci),n,m,sum(int(r['edges']) for r in raw),sum(int(r['retained_edges']) for r in raw),rf,stable,len(set(ml)^set(sensitivity))]])
    print('SUMMARY',*(out/'rf.tsv').read_text().splitlines()[1].split(),flush=True)
    for x in rows:
        if x[3]=='-' or not x[4] or not x[5] or float(x[3])<95:
            print('SPLIT',x[1],x[2],x[3],x[7],x[16],x[25],flush=True)
if __name__=='__main__':run()
