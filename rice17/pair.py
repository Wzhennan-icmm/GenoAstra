"""Run one pair of GenoAstra alignments and export complete chromosome-block statistics."""
from pathlib import Path
import sys,json,subprocess,os,hashlib,shlex,time,resource
sys.path.insert(0,str(Path('scripts').resolve()))
import mumsyn as m
from prepare import meta,sha
a,b=sys.argv[1:3]
assert a in meta and b in meta and a!=b
tag=a+'__'+b
root=Path('runs',tag)
if root.exists(): raise FileExistsError(root)
pa,pb=[Path("nuclear",s+".fa") for s in (a,b)]
cmd=['genoastra','run','-o',str(root),'--aligner','minimap2','--preset','asm20',
     '--engine-opts=-k 15 -w 15 -f 40 -g 1000 -r 300,2000 -m 50 -s 120 -A 2 -B 4 -O 8,24 -E 2,1',
     '--pairs','ref','--filter','1','--min-block','100000','--block-gap','250000',
     '-t','4','-j','1','--formats','svg','--dot-html','none',a+'='+str(pa),b+'='+str(pb)]
print('COMMAND',shlex.join(cmd),flush=True)
ts=time.monotonic()
subprocess.run(cmd,check=True)
dt=round(time.monotonic()-ts,2)
mem=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
pr=root/'pairs'/tag
def ext(s):return Path(str(pr)+s)
blocks=ext('.blocks.tsv').read_text().splitlines()[1:]
alns=m.parse_delta(ext('.filter.delta'))
if not alns or not blocks:raise RuntimeError("Empty result "+tag)
def cov(ref):
    return m.coverage(alns,lambda x:x.r if ref else x.q,lambda x:x.rs if ref else x.qs,lambda x:x.re if ref else x.qe)
st=json.loads((root/'mumsyn.json').read_text())
assert not st.get('failed_pairs')
lengths=[sum(r[1] for r in genome["seqs"]) for genome in st["genomes"]]
assert all(g["file"]["sha256"]==sha(p) for g,p in zip(st["genomes"],(pa,pb)))
stats=dict(assembly_a=a,assembly_b=b,len_a=lengths[0],len_b=lengths[1],n_alns=len(alns),aligned_a=cov(True),aligned_b=cov(False),
           identity_pct=round(sum(x.idy*x.rlen for x in alns)/sum(x.rlen for x in alns),4),blocks=len(blocks),
           reverse_blocks=sum(l.split('\t')[6]=='-' for l in blocks),
           same_number=sum(l.split('\t')[0]==l.split('\t')[3] for l in blocks),
           seconds=dt,child_maxrss_kb=mem,delta_sha256=sha(ext('.filter.delta')))
print('PAIR',json.dumps(stats))
(root/'stats.json').write_text(json.dumps(stats,indent=2)+'\n')
print("COMPLETE",tag,flush=True)
