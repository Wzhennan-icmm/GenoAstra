#!/usr/bin/env python3
"""Reference-coordinate whole-chromosome comparison with GenoAstra.
One query tile for every consecutive 100 kb of a GRCh38 nuclear chromosome.
Use approximate PAF chains, without base-level realignment or identity inference.
"""
from pathlib import Path
import sys,gzip,csv,subprocess,re,collections,os
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base))
import anchors
ga=anchors.ga
order="Hsap Ptro Pabe Nleu Mmul Panu Rrox Sbol Cjac Pcup Lcat Mmur".split()
panel={a['code']:a for a in csv.DictReader(open(base/'panel.tsv'),delimiter='\t')}
def write(path,header,rows):
    with open(path,'w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)
def table(path):
    with open(path) as f:return list(csv.DictReader(f,delimiter='\t'))
def prep(t,folder):
    row=panel[t];url=row['url'].rsplit('/',1)[0]
    report=folder/(t+'.report')
    anchors.get(url+'/'+url.split('/')[-1]+'_assembly_report.txt',report)
    assert row['accession'] in report.read_text()
    chrom={}
    for line in report.read_text().splitlines():
        if not line or line.startswith('#'):continue
        a=line.split('\t')
        if a[1]!='assembled-molecule' or a[3] not in ('Chromosome','Linkage Group'):continue
        seq=a[6 if row['accession'].startswith('GCF') else 4]
        assert seq!='na' and seq not in chrom
        chrom[seq]=(a[2],int(a[8]))
    print('CHROM',t,chrom,flush=True)
    if t=='Hsap':assert set(a for a,b in chrom.values())==set([str(i) for i in range(1,23)]+['X','Y'])
    assert len(chrom)>=12
    write(folder/(t+'.chr.tsv'),'code sequence chromosome length',[(t,name,*v) for name,v in chrom.items()])
    path,md5=anchors.download(row)
    counted=set()
    with gzip.open(path,'rb') as fh, open(t+'.fna','wb') as out:
        for name,seq in anchors.records(fh):
            if name not in chrom:continue
            counted.add(name)
            assert len(seq)==chrom[name][1]
            if t=='Hsap':
                for start in range(0,len(seq),100000):
                    out.write(('>'+name+'@'+str(start)+'\n').encode()+seq[start:start+100000]+b'\n')
            else:out.write(('>'+name+'\n').encode()+seq+b'\n')
    assert counted==set(chrom)
    path.unlink()
    return chrom,md5
def run(code,folder):
    ref,m1=prep('Hsap',folder)
    query,m2=prep(code,folder)
    cmd=['minimap2','-x','asm20','-k15','-w19','-I8G','-K80M','-t3','-N5','-p0.65',code+'.fna','Hsap.fna']
    best={};hits=collections.defaultdict(list)
    with open('chr.paf','w') as f:subprocess.run(cmd,stdout=f,check=True)
    for l in open('chr.paf'):
        a=l.split()
        n=int(a[3])-int(a[2])
        if n<5000:continue
        hits[a[0]].append((int(a[2]),int(a[3]),int(a[9])))
        if not 30<=int(a[11])<=254 or 'tp:A:P' not in a or int(a[8])-int(a[7])<5000:continue
        if a[0] not in best or int(best[a[0]][9])<int(a[9]):best[a[0]]=a
    retained=[]
    for k,a in best.items():
        x,y,v=int(a[2]),int(a[3]),int(a[9])
        if sum(min(y,b)-max(x,s)>.5*(y-x) and score>=.8*v for s,b,score in hits[k])!=1:continue
        name,start=k.split('@')
        aln=ga.Aln(name,a[5],int(start)+x+1,int(start)+y,int(a[7])+1,int(a[8]),a[4],100*int(a[9])/int(a[10]))
        assert 1<=aln.rs<=aln.re<=ref[name][1] and 1<=aln.qs<=aln.qe<=query[aln.q][1]
        retained.append(aln)
    blocks=ga.build_blocks(retained,500000,100000,2)
    fields='r rs re q qs qe strand n aligned idy'.split()
    write(folder/(code+'.blocks.tsv'),'code '+' '.join(fields),[[code]+[b[k] for k in fields] for b in blocks])
    write(folder/(code+'.anchors.tsv'),'code r rs re q qs qe strand approx_match_pct',[[code,a.r,a.rs,a.re,a.q,a.qs,a.qe,a.strand,round(a.idy,4)] for a in retained])
    row=[code,m1,m2,len(query),sum(v for k,v in query.values()),len(hits),len(retained),len(blocks),sum(b['n'] for b in blocks),sum(b['aligned'] for b in blocks),len(set(b['r'] for b in blocks)),len(set(b['q'] for b in blocks))]
    assert len(blocks)>0
    print('WGA',*row,flush=True)
    write(folder/(code+'.qc.tsv'),'code human_md5 target_md5 chromosomes assembly_bp tiles_with_hits anchors blocks chained anchored_ref_bp ref_chromosomes_hit target_chromosomes_hit',[row])
def merge(folder):
    dest=Path('wga');dest.mkdir(exist_ok=True)
    write(dest/'panel.tsv','code species accession',[[t,panel[t]['species'],panel[t]['accession']] for t in order])
    for name,ext,codes in [('chromosomes','chr',order),('blocks','blocks',order[1:]),('mapping','qc',order[1:])]:
        with open(dest/(name+'.tsv'),'w') as out:
            for i,t in enumerate(codes):
                files=list(folder.rglob(t+'.'+ext+'.tsv'))
                assert files and len(set(p.read_bytes() for p in files))==1
                lines=files[0].read_text().splitlines()
                assert len(lines)>1
                for l in lines[0 if i==0 else 1:]:print(l,file=out)
    print((dest/'mapping.tsv').read_text(),flush=True)
if __name__=='__main__':
    t=sys.argv[1];folder=Path('maps')
    if t=='merge':merge(folder)
    else:
        assert t in order[1:]
        d=folder/t;d.mkdir(exist_ok=False,parents=True)
        run(t,d)
