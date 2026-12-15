"""Compare each conspecific pair within complete ACGT calls at the selected windows."""
from pathlib import Path
from itertools import combinations
from collections import Counter
from verify_legacy import load, save, js, key
import re, hashlib, csv
def matrices(folder):
    fa=Path(folder)/'17'/'concat.aln.fa'
    seq={name.split()[0]:''.join(bases).upper() for name,*bases in [s.splitlines() for s in fa.read_text().split('>') if s.strip()]}
    parts=[(n,int(a)-1,int(b)) for n,a,b in re.findall(r'charset\s+([\w.-]+)\s*=\s*(\d+)\s*-\s*(\d+)',(Path(folder)/'partitions.nex').read_text(),re.I)]
    assert len(seq)==17 and {len(v) for v in seq.values()}=={parts[-1][2]}
    assert sum(b-a for n,a,b in parts)==parts[-1][2]
    for n in [11,13,15,17]:
        loc=Path(folder)/str(n)
        if not (loc/'stats.json').exists(): continue
        rows={s:v for s,v in seq.items() if not (n in (11,13) and s in ('CW09','NH281','NH271','W97')) and not(n in (11,15) and s in ('Omey','Oaus'))}
        st=js(loc/'stats.json')
        assert len(rows)==n and len(parts)==int(st['loci']) and int(st['length'])==len(seq['Osat'])
        assert all(s+':' in st['newick'] for s in rows)
        assert (loc/'iq.treefile').read_text().strip()==st['newick']
        if n!=17:
            raw=''.join('>'+s+'\n'+'\n'.join(v[i:i+80] for i in range(0,len(v),80))+'\n' for s,v in rows.items())
            if 'fasta_sha256' in st:assert hashlib.sha256(raw.encode('ascii')).hexdigest()==st['fasta_sha256']
            target=loc/'concat.aln.fa'
            if target.exists():assert target.read_bytes()==raw.encode('ascii')
            target.write_bytes(raw.encode('ascii'))
    return seq,parts
def main():
    src=js(Path(__file__).with_name('sources.json'))
    whole={frozenset((r['assembly_a'],r['assembly_b'])):r for r in load('results/pairs.tsv')}
    lst,windows=[],[]
    for folder in ['matched','phy17']:
        seq,parts=matrices(folder)
        for a,b in combinations(seq,2):
            if src[a]['species']!=src[b]['species']:continue
            r=whole[frozenset([a,b])]
            allcounts=Counter()
            for name,i,j in parts:
                counts=Counter('gap' if '-' in x+y else 'other' if x not in 'ACGT' or y not in 'ACGT' else 'match' if x==y else 'mismatch' for x,y in zip(seq[a][i:j],seq[b][i:j]))
                allcounts.update(counts)
                windows.append(dict(panel=folder,pair=key(r),locus=name,length=j-i,**{k:counts[k] for k in ('gap','other','match','mismatch')}))
            c=allcounts; both=c['match']+c['mismatch']
            assert sum(c.values())==len(seq[a])
            lst.append(dict(panel=folder,pair=key(r),species=src[a]['species'],windows=len(parts),columns=len(seq[a]),callable=both,
                         differences=c['mismatch'],gap_columns=c['gap'],other=c['other'],identity_acgt_pct=round(100*c['match']/both,6),
                         wga_span_weighted_pct=r['identity_pct'],wga_mean_coverage_pct=r['mean_coverage_pct']))
    assert len(lst)==8
    save('results/within_species.tsv',lst)
    save('results/within_windows.tsv',windows)
    for r in lst:print(*[r[k] for k in ('panel','pair','callable','differences','identity_acgt_pct','wga_span_weighted_pct','wga_mean_coverage_pct')])
if __name__=='__main__':main()
