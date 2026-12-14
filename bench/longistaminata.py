from pathlib import Path
import gzip, json, hashlib, subprocess
root='https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/009/805/545/GCA_009805545.1_ASM980554v1/'
stem=root.rstrip('/').split('/')[-1]
Path('ref').mkdir(exist_ok=True)
def curl(filename, dest):
    print('GET',root+filename)
    subprocess.run(['curl','-fsSL','--retry','2','--connect-timeout','20','--max-time','360',root+filename,'-o',str(dest)],check=True)
curl(stem+'_assembly_report.txt','ref/Olon.txt')
aliases={}
for row in open('ref/Olon.txt'):
    if row.startswith('#'):continue
    k=row.split('\t')
    if k[1]=='assembled-molecule':
        aliases[k[4]]=str(int(k[2].replace('Chr','').replace('chr','')))
        print('SEQ',k[:8])
assert set(aliases.values())==set(str(i) for i in range(1,13))
curl('md5checksums.txt','md5checksums.txt')
file=stem+'_genomic.fna.gz'
curl(file,'ref/Olon.fa.gz')
b=Path('ref/Olon.fa.gz').read_bytes()
assert any(l.strip().endswith('/'+file) and l.split()[0]==hashlib.md5(b).hexdigest() for l in open('md5checksums.txt'))
meta=dict(assembly='Olon',species='oryza_longistaminata',url=root+file,sha256=hashlib.sha256(b).hexdigest(),nseq=sum(l.startswith(b'>') for l in gzip.open('ref/Olon.fa.gz','rb')),size=len(b),aliases=aliases)
Path('ref/Olon.json').write_text(json.dumps(meta,indent=2)+'\n')
print('META',json.dumps(meta))
