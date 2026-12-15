"""Validate by direct comparison with the original Rice-data.zip."""
import csv, json, statistics, hashlib, io, zipfile,sys
from collections import Counter, defaultdict
from pathlib import Path
def load(p):
    with Path(p).open(encoding='utf-8-sig') as t:return list(csv.DictReader(t,delimiter='\t'))
def js(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def save(p,rs):
    with Path(p).open('w',encoding='utf-8',newline='') as t:
        w=csv.DictWriter(t,fieldnames=list(rs[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rs)
def key(d):return d['assembly_a']+'__'+d['assembly_b']
def block(d):
    return (key(d),*(int(d[k]) for k in ('seq_a','start_a','end_a','seq_b','start_b','end_b','alignments','aligned_bp')),d['strand'],float(d['identity_pct']))
def main():
    meta=js('results/summary.json')
    pairs=load('results/pairs.tsv')
    blocks=load('results/blocks.tsv')
    oldzip=Path(sys.argv[1])
    digest=hashlib.sha256(oldzip.read_bytes()).hexdigest()
    assert digest=='e5fafc115cbccf57f38f011d5cb8b17d50f448e8a32f01103880b554739c6445',digest
    with zipfile.ZipFile(oldzip) as z:
        def old(name):return list(csv.DictReader(io.StringIO(z.read('synteny/'+name+'.tsv').decode('utf-8-sig')),delimiter='\t'))
        op={key(r):r for r in old('pairs')}
        ob=old('blocks')
    p={key(r):r for r in pairs}
    assert len(p)==len(pairs)==136 and len(op)==19
    assert set(p)==set(sum(js(Path(__file__).with_name('all_pairs.json')).values(),[]))
    assert len({frozenset(k.split('__')) for k in p})==136 and set(op)<=set(p)
    for tag,row in op.items():
        for k in ('len_a','len_b','aligned_a','aligned_b','blocks','reverse_blocks','same_number','n_alns','delta_sha256'):
            assert p[tag][k]==row[k],(tag,k)
        assert float(p[tag]['identity_pct'])==float(row['identity_pct'])
    assert Counter(map(block,ob))==Counter(block(r) for r in blocks if key(r) in op)
    assert len(blocks)==meta['blocks'] and len(ob)==4971
    audit={r['pair']:r for r in load('results/audit.tsv')}
    assert sorted(audit)==sorted(p)
    assert all(r['delta_sha256']==audit[key(r)]['sha256_delta'] for r in pairs)
    shown=load('results/displayed_blocks.tsv')
    assert Counter(map(block,shown))==Counter(block(r) for r in blocks if int(r['aligned_bp'])>=250000 and int(p[key(r)]['adjacent']))
    agg=defaultdict(Counter)
    for b in blocks:
        nb=int(b['aligned_bp'])
        tag=key(b)
        agg[tag]['total']+=nb
        if b['seq_a']==b['seq_b']:agg[tag]['same']+=nb
        if b['strand']=='-':agg[tag]['rev']+=nb
    bypair=[]
    for tag,r in p.items():
        assert round(50*(int(r['aligned_a'])/int(r['len_a'])+int(r['aligned_b'])/int(r['len_b'])),6)==float(r['mean_coverage_pct'])
        d=agg[tag]
        bypair.append(dict(pair=tag,origin='prior' if tag in op else 'new',block_summed_bp=d['total'],
                      same_chr_share_pct=round(100*d['same']/d['total'],4),reverse_share_pct=round(100*d['rev']/d['total'],4)))
    save('results/block_shares.tsv',bypair)
    groups=[]
    for g,v in meta['group_medians'].items():
        sub=[r for r in pairs if r['comparison_group']==g]
        assert len(sub)==v['n']
        line=dict(group=g,n=len(sub))
        for k in ('mean_coverage_pct','identity_pct'):
            vals=[float(r[k]) for r in sub]
            assert round(statistics.median(vals),5)==v[k]
            for fun,name in ((min,'min'),(statistics.median,'median'),(max,'max')):line[k+'_'+name]=round(fun(vals),5)
        groups.append(line)
    save('results/groups.tsv',groups)
    detail=dict(legacy_archive_sha256=digest,verified_prior_pairs=len(op),verified_prior_blocks=len(ob),verified_pair_digests=len(audit),unique_pairs=len(p),retained_alignments=sum(int(r['n_alns']) for r in pairs),verified_block_rows=len(blocks),verified_drawn_rows=len(shown),source_order='reference, query')
    Path('results/validation.json').write_text(json.dumps(detail,indent=2)+'\n')
    print(detail,meta)
    for r in pairs:
        if r['comparison_group']=='Within species':print(key(r),r['mean_coverage_pct'],r['identity_pct'],r['blocks'])
if __name__=='__main__':main()
