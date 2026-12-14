"""Compare three a priori splits on the same background, and resample whole windows."""
import csv,re,json,random,subprocess,shutil,math,sys,os
from pathlib import Path
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,str(Path('scripts').resolve()))
import mumsyn as m
base='((Osat,Oruf),Oniv)'
af='(Obar,Ogla)'
tests=[f'({base},({af},Oglu))',f'(Oglu,({base},{af}))',f'({af},({base},Oglu))']
choices=[f'(Lper,Obra,(Opun,(Omer,(Olon,{t}))));' for t in tests]
def fit(job):
    name,src,subset=job
    folder=Path("evidence",name)
    folder.mkdir(parents=True)
    parts=[(l,int(a)-1,int(b)) for l,a,b in re.findall(r'charset\s+(\w+)\s*=\s*(\d+)-(\d+);',(src/'partitions.nex').read_text()) if subset is None or l in subset]
    seqs=m.read_fasta_str(src/'concat.aln.fa')
    matrix=[(k,''.join(v[a:b] for l,a,b in parts)) for k,v in seqs]
    n=len(matrix[0][1])
    m.write_fasta(folder/'test.fa',matrix)
    (folder/'alternatives.nwk').write_text('\n'.join(choices)+'\n')
    cmd=[shutil.which('iqtree2') or shutil.which('iqtree'),'-s','test.fa','--prefix','au','-m','GTR+G','-T','1','--seed','37','-n','0','-z','alternatives.nwk','-zb','10000','-au','-wsl']
    with (folder/'stdout.txt').open('w') as stdout:
        p=subprocess.run(cmd,cwd=folder,stdout=stdout,stderr=subprocess.STDOUT)
    if p.returncode:raise ValueError((folder/'stdout.txt').read_text()[-1000:])
    text=(folder/'au.iqtree').read_text()
    pos=text.find('USER TREES')
    print('TEST',name,len(parts),n,text[pos:pos+830],flush=True)
    likelihoods=[]
    for line in (folder/'au.sitelh').read_text().splitlines()[1:]:
        row=line.strip().split()
        if not row:continue
        if len(row)==n+1:likelihoods.append([float(x) for x in row[1:]])
    if len(likelihoods)!=3:
        print('SITELH',name,(folder/'au.sitelh').read_text()[:66],flush=True)
        return
    totals=[sum(x) for x in likelihoods]
    all_loci=[]
    with (folder/'per_window.tsv').open('w') as f:
        print("locus\tlnL_A\tlnL_B\tlnL_C\tB_minus_A",file=f)
        j=0
        for l,a,b in parts:
            scores=[sum(x[j:j+b-a]) for x in likelihoods]
            print(l,*scores,scores[1]-scores[0],sep='\t',file=f)
            all_loci.append(scores)
            j+=b-a
    assert j==n
    seed=random.Random(42037)
    reps=10000
    votes=Counter()
    for rep in range(reps):
        draw=seed.choices(all_loci,k=len(parts))
        a,b,c=map(sum,zip(*draw))
        win=max(a,b,c)
        votes['tie' if [a,b,c].count(win)>1 else 'ABC'[[a,b,c].index(win)]]+=1
    result={'panel':name,'loci':len(parts),'sites':n,'logL':totals,'votes':dict(votes),'reps':reps,'seed':42037}
    (folder/'scores.json').write_text(json.dumps(result,indent=2))
    print('VOTES',result,flush=True)
d=Path('data')
old=Path('prior/run/phylo')
raw=list(csv.DictReader(open('old/orthology/decisions.tsv'),delimiter='\t'))
keep={r['locus'] for r in raw if r['kept']=='1'}
jobs=[('orig31',old,keep),('orig32',old,keep|{'locus_0057'}),('orig34',old,keep|{'locus_0057','locus_0008','locus_0037'})]
if (d/'synteny').exists():
    jobs += [(name,d/name,None) for name in ('synteny','flanked','strict','strict_synteny','strict_flanked')]
with ThreadPoolExecutor(4) as pool:list(pool.map(fit,jobs))
