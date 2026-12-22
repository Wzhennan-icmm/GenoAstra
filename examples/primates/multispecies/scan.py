#!/usr/bin/env python3
"""Build identical marker sketches of all 12 chromosome sets, then join by canonical sequence."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import csv,sys,subprocess,hashlib,shutil,os
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base))
import anchors
def read(file):
    with open(file) as f:return list(csv.DictReader(f,delimiter='\t'))
panel={t['code']:t for t in read(base/'panel.tsv')}
md5={t['code']:t['NCBI_md5'] for t in read(base/'assemblies.tsv')}
def scan(t):
    url=panel[t]['url']
    path=Path(url.split('/')[-1])
    if path.exists():raise FileExistsError(path)
    if os.getenv('ASSEMBLIES'):
        shutil.copyfile(Path(os.environ['ASSEMBLIES'])/panel[t]['level']/panel[t]['accession']/path.name,path)
    else:anchors.get(url,path)
    h=hashlib.md5()
    with open(path,'rb') as f:
        for chunk in iter(lambda:f.read(4<<20),b''):h.update(chunk)
    assert h.hexdigest()==md5[t]
    subprocess.run(['./markers21','scan',t,str(path)],check=True)
    path.unlink()
if __name__=='__main__':
    for d in ('multi','markers'):Path(d).mkdir(exist_ok=True)
    for name in ('panel.tsv','chromosomes.tsv'):
        shutil.copyfile(base/'validation/results/wga'/name,Path('multi')/name)
    taxa=read('multi/panel.tsv')
    assert len(taxa)==12 and all(panel[r['code']]['accession']==r['accession'] for r in taxa)
    codes=[r['code'] for r in taxa]
    subprocess.run(['g++','-std=c++17','-O3','-fopenmp',str(Path(__file__).with_name('markers.cpp')),'-lz','-o','markers21'],check=True)
    with ThreadPoolExecutor(max_workers=3) as workers:list(workers.map(scan,codes))
    subprocess.run(['./markers21',*codes],check=True,env=dict(os.environ,OMP_NUM_THREADS='3'))
    assert len(list(Path('markers').glob('*.runs.gz')))==66
    print('PASS 12 genomes 66 direct comparisons')
