"""Verify direction and provenance for all unordered comparisons, then export a manifest."""
from pathlib import Path
from itertools import combinations
from collections import Counter
import csv,hashlib,json
def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def tsv(p):
    with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
def check(ok,key):
    if not ok: raise ValueError(str(key))
def main():
    root=Path('runs')
    ref=json.loads(Path(__file__).with_name('sources.json').read_text())
    aliases=tsv('aliases.tsv')
    sizes={s:{} for s in ref}
    digests={}
    for row in aliases:
        s=row['id']
        check(row['accession']==ref[s]['accession'],s)
        check(digests.setdefault(s,row['nuclear_sha256'])==row['nuclear_sha256'],s)
        sizes[s][row['chromosome']]=int(row['length'])
    check(len(aliases)==204 and len(ref)==len(digests)==17,'assembly count')
    expected={frozenset(pair) for pair in combinations(ref,2)}
    rows=[]
    for folder in sorted(root.iterdir()):
        if not folder.is_dir():continue
        key=folder.name
        a,b=key.split('__')
        expected.remove(frozenset([a,b]))
        state=json.loads((folder/'mumsyn.json').read_text())
        stats=json.loads((folder/'stats.json').read_text())
        check(state['pairs']==[[a,b]] and state['method']=='minimap2' and not state.get('failed_pairs') and not state.get('alignment_pending'),key)
        check({g['name'] for g in state['genomes']}=={a,b},key)
        for g in state['genomes']:
            s=g['name']
            check(g['file']['sha256']==digests[s] and dict(g['seqs'])==sizes[s],(key,s))
        pr=folder/'pairs'/key
        d=sha(pr.with_suffix('.filter.delta'))
        check(stats['delta_sha256']==d,key)
        rows.append(dict(pair=key,sha256_ref=digests[a],sha256_query=digests[b],
                         sha256_delta=d,sha256_blocks=sha(pr.with_suffix('.blocks.tsv')),
                         sha256_stats=sha(folder/'stats.json')))
    check(not expected and len(rows)==136,expected)
    out=Path('results')
    out.mkdir(exist_ok=True)
    with (out/'audit.tsv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(rows)
    print('AUDIT_OK',len(ref),len(aliases),len(rows),len(set(r['sha256_delta'] for r in rows)))
if __name__=='__main__': main()
