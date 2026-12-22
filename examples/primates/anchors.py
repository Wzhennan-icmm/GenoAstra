#!/usr/bin/env python3
"""Recompute sparse primate anchors from the repository root. Output: 1-based closed."""
import csv,gzip,hashlib,os,re,subprocess,sys,shutil
from pathlib import Path
sys.path.insert(0,str(Path("scripts").resolve()))
import mumsyn as ga

W=3000
MID=1050
def get(url,out):
    assert url.startswith('https://ftp.ncbi.nlm.nih.gov/genomes/all/')
    subprocess.run(['curl','--retry','4','--retry-all-errors','-LfSs','--connect-timeout','30','--max-time','480','-o',str(out),url],check=True)
def download(row):
    url=row['url']
    dst=Path(url.rsplit('/',1)[1])
    if dst.exists() or dst.is_symlink(): raise FileExistsError(dst)
    print('Downloading',dst,flush=True)
    assert dst.name.startswith(row['accession']+'_') and dst.name.endswith('_genomic.fna.gz')
    root=os.getenv('ASSEMBLIES')
    if root:shutil.copyfile(Path(root)/row['level']/row['accession']/dst.name,dst)
    else:get(url,dst)
    digest=hashlib.md5()
    with open(dst,'rb') as f:
        for part in iter(lambda:f.read(4<<20),b''):digest.update(part)
    if not os.getenv('OFFLINE'):
        get(url.rsplit('/',1)[0]+'/md5checksums.txt','md5checksums.txt')
        md5={a.split()[-1].removeprefix('./'):a.split()[0] for a in open('md5checksums.txt') if a.strip()}
        if md5[dst.name]!=digest.hexdigest():raise ValueError("NCBI checksum mismatch "+dst.name)
    elif not root:raise ValueError('OFFLINE requires ASSEMBLIES')
    else:
        # Fail closed for local inputs. Accept only a known digest and accession.
        table=Path(__file__).with_name("assemblies.tsv")
        known={x['selected_accession']:x['NCBI_md5'] for x in csv.DictReader(open(table),delimiter='\t')}
        if known.get(row['accession'])!=digest.hexdigest():
            raise ValueError('Unverified offline assembly: '+row['accession'])
    return dst,digest.hexdigest()
def records(f):
    name=None
    seq=[]
    for line in f:
        if line.startswith(b'>'):
            if name is not None:yield name,b''.join(seq)
            name=line[1:].split()[0].decode()
            seq=[]
        else:seq.append(line.strip())
    if name is not None:yield name,b''.join(seq)
def tile(path):
    n=0
    names={}
    with gzip.open(path,'rb') as f,open('candidates.fa','w') as out:
        for chrom,seq in records(f):
            m=re.fullmatch(r'NC_0000(\d\d)\.\d+',chrom)
            if not m or not 1<=int(m[1])<=22:continue
            label='chr'+str(int(m[1]))
            names[label]=chrom
            for t in range(100000,len(seq)-40000,140000):
                best,win=-1,None
                for k in range(t,t+36000,3000):
                    b=seq[k:k+W]
                    if re.search(b'[^ACGTacgt]',b):continue
                    q=sum(b.count(x) for x in b'ACGT')+sum(b[MID:W-MID].count(x) for x in b'ACGT')
                    if q>best:best,win=q,k
                if best<2250:continue
                out.write('>'+label+'_'+str(win+1)+'\n'+seq[win:win+W].upper().decode()+'\n')
                n+=1
    print("GRCh38",n,names,flush=True)
    assert len(names)==22 and n>11000
    return names
def project(p):
    st,en=int(p[2]),int(p[3])
    if p[4]=='-':st,en=W-en,W-st
    cs=next(z[5:] for z in p[12:] if z.startswith('cs:Z:'))
    part=[]
    for op,seq in re.findall(r'([=+*-])([a-zA-Z]+)',cs):
        if op=='=':part.append(seq)
        elif op=='*':part.append(seq[0])
        elif op=='+':part.append('-'*len(seq))
    a=''.join(part).upper()
    if len(a)!=en-st:raise ValueError('cs and PAF disagree')
    a=('-'*st+a+'-'*(W-en))[MID:W-MID]
    a=re.sub('[^ACGT]','-',a)
    return a if p[4]=='+' else a.translate(str.maketrans("ACGT","TGCA"))[::-1]
def select(out,code,md5,dst,source,names):
    unique={}
    n=0
    with open('aln.paf') as fh:
        for line in fh:
            p=line.strip().split('\t')
            if int(p[3])-int(p[2])<W*.60 or int(p[9])/int(p[10])<.70:continue
            tag=p[0]
            unique[tag]=None if tag in unique else p
    anchors=[];ret={}
    with open(out/(code+'.fa'),'w') as fa,open(out/(code+'.anchors.tsv'),'w') as fh,open('queries.fa.tmp','w') as seed:
        fh.write('key\tr\trs\tre\tq\tqs\tqe\tstrand\tidentity_pct\tmapq\tqlength\n')
        for tag,p in unique.items():
            if not p:continue
            n+=1
            if not 40<=int(p[11])<255 or int(p[2])>300 or int(p[3])<2700 or int(p[9])/int(p[10])<.75:continue
            r,start=tag.split('_')
            if names and (p[5]!=names[r] or int(p[7])!=int(start)-1 or p[4]!='+'):continue
            seq=project(p)
            if seq.count('-')>90:continue
            if names:
                if seq!=source[tag][MID:W-MID]:raise ValueError("self mismatch")
                seed.write('>'+tag+'\n'+source[tag]+'\n')
            fa.write('>'+tag+'\n'+seq+'\n')
            rs=int(start)+int(p[2])
            a=ga.Aln(r,p[5],rs,int(start)+int(p[3])-1,int(p[7])+1,int(p[8]),p[4],100*int(p[9])/int(p[10]))
            anchors.append(a);ret[id(a)]=tag
            fh.write('\t'.join(map(str,[tag,r,rs,a.re,a.q,a.qs,a.qe,a.strand,round(a.idy,4),p[11],p[6]]))+'\n')
    if names and not os.getenv('ARCHIVE'):shutil.move('queries.fa.tmp','queries.fa')
    if len(anchors)<150:raise ValueError("too few anchors for "+code)
    blocks=ga.build_blocks(anchors,600000,200000,3)
    fields='r rs re q qs qe strand n aligned idy'.split()
    with open(out/(code+'.blocks.tsv'),'w') as fh:
        fh.write('\t'.join(fields+['keys'])+'\n')
        for b in blocks:
            fh.write('\t'.join([str(b[k]) for k in fields]+[','.join(sorted(ret[id(a)] for a in b['_alns']))])+'\n')
    report=[code,dst.stat().st_size,md5,len(unique),n,len(anchors),len(blocks),sum(b['n'] for b in blocks),sum(b['strand']=='-' for b in blocks)]
    print("RESULT",*report,flush=True)
    (out/(code+'.qc')).write_text('\t'.join(map(str,report))+'\n')
def run(code):
    panel={a['code']:a for a in csv.DictReader(open(Path(__file__).with_name('archive.tsv' if os.getenv('ARCHIVE') else 'panel.tsv')),delimiter='\t')}
    out=Path('collected');out.mkdir(exist_ok=True)
    dst,md5=download(panel[code])
    names=tile(dst) if code=='Hsap' and not os.getenv('ARCHIVE') else {}
    query='candidates.fa' if names else 'queries.fa'
    source={n:b.decode() for n,b in records(open(query,'rb'))} if names else {}
    with open('aln.paf','w') as fh:
        subprocess.run(['minimap2','-x','asm20','-k15','-w16','-I8G','-t3','-N20','-p0.55','-c','--cs=long',str(dst),query],stdout=fh,check=True)
    if code=='Hsap' and os.getenv('ARCHIVE'):
        names={'chr'+str(i):'CM%06d.2'%(662+i) for i in range(1,23)}
        source={n:b.decode() for n,b in records(open(query,'rb'))}
    select(out,code,md5,dst,source,names)
    dst.unlink()
    Path('aln.paf').unlink()
if __name__=='__main__':
    for code in sys.argv[1:]:run(code)
