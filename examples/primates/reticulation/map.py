#!/usr/bin/env python3
"""Build new reference-specific queries and chain projected loci with GenoAstra."""
from pathlib import Path
import sys,os,gzip,csv,re,subprocess,hashlib
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import anchors as ga
refs={'bab':'Panu','ape':'Nleu'}
def inventory():
    with open(Path(__file__).with_name('assemblies.tsv')) as f:
        return {(r['panel'],r['code']):r for r in csv.DictReader(f,delimiter='\t')}
def candidates(fasta,out):
    labels={};count=0
    with gzip.open(fasta,'rb') as f:
        for line in f:
            if not line.startswith(b'>'):continue
            header=line.decode().strip()
            m=re.search(r'\bchromosome[: ]+(\d+)\b',header,re.I)
            if m and not re.search(r'unloc|unplaced|scaffold|alternate',header,re.I):
                name='chr'+str(int(m[1]))
                arm=re.search(r'chromosome 20 20([AB])\b',header)
                if arm:name+=arm[1]
                if name in labels:raise ValueError(header)
                labels[name]=header[1:].split()[0]
                print('CHR',header[:150])
    print('AUTOSOMES',labels,flush=True)
    chrom={int(re.search(r'\d+',k)[0]) for k in labels}
    assert len(chrom)>=18 and chrom==set(range(1,1+len(chrom)))
    if 'chr20A' in labels:assert 'chr20B' in labels and 'chr20' not in labels
    ids={v:k for k,v in labels.items()}
    with open(out/'chromosomes.tsv','w') as lengths, gzip.open(fasta,'rb') as f,open('candidates.fa','wb') as fa:
        print('chr\taccession\tlength\tqueries',file=lengths)
        for seqid,seq in ga.records(f):
            if seqid not in ids:continue
            name=ids[seqid];n=0
            for offset in range(80000,len(seq)-100000,160000):
                score=-1;best=None
                for pos in range(offset,offset+30000,3000):
                    x=seq[pos:pos+3000]
                    if re.search(b'[^ACGTacgt]',x):continue
                    q=sum(x.count(b) + x[1050:1950].count(b) for b in b'ACGT')
                    if q>score:score=q;best=pos
                if score<2250:continue
                fa.write(('>'+name+'_'+str(best+1)+'\n').encode()+seq[best:best+3000].upper()+b'\n')
                count+=1;n+=1
            print(name,seqid,len(seq),n,sep='\t',file=lengths)
    assert count>9000
    return labels
def run(panel,code,root):
    rec=inventory()[panel,code]
    reference=refs[panel]==code
    target=root/panel
    target.mkdir(parents=True,exist_ok=True)
    if rec['bytes']=='-':
        base=rec['url'];acc=rec['accession']
        ga.get(base,'listing.html')
        dirs=set(re.findall('href="('+re.escape(acc)+r'_[^"/]+)/"',Path('listing.html').read_text()))
        folder,=dirs
        rec['url']=base+folder+'/'+folder+'_genomic.fna.gz'
    dst,md5=ga.download(rec)
    with dst.open('rb') as inp:digest=hashlib.file_digest(inp,'sha256').hexdigest()
    n=str(dst.stat().st_size)
    if rec['bytes']!='-':
        alt=Path(__file__).with_name('mirrors.tsv')
        with alt.open() as f: opts={v['code']:v for v in csv.DictReader(f,delimiter='\t')}
        assert any((n,md5,digest)==(r['bytes'],r['md5'],r['sha256']) for r in (rec,opts.get(code,rec))),(code,n,md5,digest)
    (target/(code+'.verified')).write_text('\t'.join([panel,code,rec['accession'],n,md5,digest,rec['url']])+'\n')
    print('VERIFIED',code,rec['accession'],n,md5,flush=True)
    labels=candidates(dst,target) if reference else {}
    query='candidates.fa' if reference else 'queries.fa'
    source={n:b.decode() for n,b in ga.records(open(query,'rb'))} if reference else {}
    with open('aln.paf','w') as f:
        subprocess.run(['minimap2','-x','asm20','-k15','-w16','-I8G','-t3','-N20','-p0.55','-c','--cs=long',str(dst),query],stdout=f,check=True)
    ga.select(target,code,md5,dst,source,labels)
    for suffix in ('.fa','.anchors.tsv','.blocks.tsv'):
        a=target/(code+suffix)
        Path(str(a)+'.gz').write_bytes(gzip.compress(a.read_bytes(),compresslevel=3,mtime=0))
        a.unlink()
    if reference:Path('queries.fa').replace(target/'queries.fa')
if __name__=='__main__':run(*sys.argv[1:3],Path(sys.argv[3]))
