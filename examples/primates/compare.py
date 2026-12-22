#!/usr/bin/env python3
"""Cross-check 55 taxa, panels, trace counts, chromosome tables and tree splits."""
import csv, gzip, json, sys, collections, hashlib
from pathlib import Path
from xml.etree import ElementTree as ET
sys.path.insert(0,str(Path('scripts').resolve()))
import mumsyn as ga
import fit
fit.ga=ga
csv.field_size_limit(8*1024*1024)
root=Path(sys.argv[1])
base=Path(__file__).parent
def read(p):
    with open(p) as f:
        return list(csv.DictReader(f,delimiter='\t'))
def table(name,cols,rows):
    fit.write(root/(name+'.tsv'),cols.split(),rows)
    print((root/(name+'.tsv')).read_text(),flush=True)
def indexed(a):return {r['code']:r for r in a}
panel=indexed(read(base/'assemblies.tsv'))
codes={r['species']:t for t,r in panel.items()}
ref=(base/'reference.nwk').read_text().strip()
orig,tips=ga.tree_splits(ref)
assert len(tips)==len(panel)==55 and tips==set(codes) and len(orig)==52
assert sum(a['matched_accession']=='0' for a in panel.values())==23
methods=[];sets={};post=[];counts=[];matches=[];support={};ref_sides=set()
for name in ('current','archive'):
    folder=root/name
    qm=indexed(read(folder/'mapping.tsv'))
    summary=indexed(read(folder/'atlas/summary.tsv'))
    assert set(qm)==set(panel)==set(summary)
    assert len(read(folder/'atlas/autosomes.tsv'))==55*22
    for code,r in qm.items():
        field='selected_accession' if name=='current' else 'original_accession'
        assert panel[code][field]==r['accession']==summary[code]['accession']
        assert r['eligible']==summary[code]['eligible'] and r['chained']==summary[code]['chained']
        assert r['blocks']==summary[code]['blocks'] and r['reverse']==summary[code]['reverse_blocks']
        if name=='current' or panel[code]['matched_accession']=='1':
            assert panel[code]['NCBI_md5']==r['md5']
    for path in ['atlas.svg','chr1.svg']:
        ET.parse(folder/'atlas'/path)
    q=read(folder/'quartets/quartets.tsv')
    assert len(q)==27
    for idx in range(0,len(q),3):
        xyz=lambda row: sorted(int(row[k]) for k in ('ABBA','BABA','BBAA'))
        assert xyz(q[idx])==xyz(q[idx+1])==xyz(q[idx+2])
    exact={r['group']:r for r in read(folder/'same_loci/summary.tsv')}
    for group in ('backbone','gibbon','papionini','platyrrhini','strepsirrhini'):
        p=folder/'msc'/group
        row=json.loads((p/'summary.json').read_text())
        assert row['status']=='completed'
        for i in '12':
            assert row['trees'+i]==row['requested_draws']==20000
            assert row['initial_records_removed_'+i]==1
            assert sum(1 for l in open(p/('A01_'+i)/'draws.nwk'))==20000
        assert len(read(p/'loci.tsv'))==row['loci']
        match=exact[group]
        assert match['loci_phy_sha256']==hashlib.sha256((p/'loci.phy').read_bytes()).hexdigest()
        assert int(match['bp'])==row['bp'] and int(match['loci'])==row['loci']
        ml,mltips=ga.tree_splits((folder/'same_loci'/group/'tree.nwk').read_text().strip())
        def delta(nwk):
            s,t=ga.tree_splits(nwk)
            assert t==mltips
            return len(ml^s)
        methods.append([name,group,row['loci'],row['bp'],match['RF_historical'],delta(row['MAP1']),delta(row['MAP2'])])
        post.append([name,group,row['loci'],row['bp'],row['chromosomes'],row['trees1'],
            row['rooted_RF'],round(row['max_PP_difference'],5),round(row['MAP1_freq'],5),
            round(row['MAP2_freq'],5),row['MAP1'],row['MAP2']])
    rows=read(folder/'summary.tsv')
    assert len(rows)==5 and all(r['status']=='complete' for r in rows)
    for row in rows:
        p=folder/row['panel']
        assert len(read(p/'loci.tsv'))==int(row['loci'])
        seqs=ga.read_fasta_str(p/'alignment.fa')
        assert len(seqs)==int(row['tips']) and all(len(seq)==int(row['sites']) for t,seq in seqs)
        assert len(ga.tree_splits((p/'tree.nwk').read_text().strip())[0])==int(row['inferred_splits'])
    print('TREES',name,(folder/'summary.tsv').read_text())
    print('QUARTETS',name,(folder/'quartets/quartets.tsv').read_text())
nets=read(root/'current/networks/summary.tsv')
assert len(nets)==8 and all(r['status']=='ok' and r['short_chain']=='0' for r in nets)
print('NETWORKS',(root/'current/networks/summary.tsv').read_text())
assert len(read(root/'chr1/tiles_1Mb.tsv'))==55*249
ET.parse(root/'chr1/ribbons.svg')
for name in ('current','archive','chr1'):
    folder=root/name
    data=indexed(read(folder/('summary.tsv' if name=='chr1' else 'atlas/summary.tsv')))
    assert set(data)==set(panel)
    nums=collections.Counter();ns=collections.Counter();minus=collections.Counter()
    with gzip.open(folder/'blocks.tsv.gz','rt') as f:
        for b in csv.DictReader(f,delimiter='\t'):
            code=b['code'];n=int(b['n'])
            assert n>=3 and n==len(b['keys'].split(','))
            assert 1<=int(b['rs'])<=int(b['re']) and 1<=int(b['qs'])<=int(b['qe'])
            nums[code]+=1;ns[code]+=n;minus[code]+=int(b['strand']=='-')
    for code,v in data.items():
        assert int(v['blocks'])==nums[code] and int(v['chained'])==ns[code] and int(v['reverse_blocks'])==minus[code]
    queries=[t for t in panel if t!='Hsap']
    counts.append([name,len(queries),data['Hsap']['eligible'],sum(nums[t]>0 for t in queries),
        *[sum(int(data[t][k]) for t in queries) for k in ['eligible','chained','blocks','reverse_blocks']],
        ','.join(t for t in queries if nums[t]==0) or 'none'])
table('synteny','panel queries human_pass with_blocks eligible chained blocks reverse_blocks zero_block_codes',counts)
table('methods','panel group loci bp ML_vs_reference ML_vs_A01_chain1 ML_vs_A01_chain2',methods)
table('coalescent','panel group loci bp chr draws_each rooted_RF max_PP_difference MAP_frequency1 MAP_frequency2 MAP1 MAP2',post)
for name,folder in [('current',root/'current'),('archive',root/'archive'),
                    ('matched_current',root/'matched/current'),('matched_archive',root/'matched/archive')]:
    trees=folder/'all'
    tree=(trees/'tree.nwk').read_text().strip()
    split,leaves,supp=fit.split_info(tree)
    assert leaves==tips and len(split)==52
    sets[name]=split;support[name]=supp
    print('SUPPORT',name,len(supp),sum(float(v)>=95 for v in supp.values()))
    print('NEWICK',name,tree)
    for k in ('tree.nwk','nj.nwk'):
        assert ga.tree_splits((trees/k).read_text().strip())[1]==tips
    for other,v in [('historical',orig)]+list(sets.items())[:-1]:
        matches.append([name,other,len(split&v),len(split^v),round(len(split^v)/104,6)])
table('RF','panel comparator shared_splits RF normalized_RF',matches)
def small(s):
    return min([sorted(codes[t] for t in s),sorted(codes[t] for t in tips-s)],key=lambda x:(len(x),x))
rows=[]
for s in sorted(orig.union(*sets.values()),key=lambda s:(len(small(s)),small(s))):
    rows.append([','.join(small(s)),int(s in orig)]+[support[name].get(s,'NA' if s in sets[name] else '-') for name in sets])
fit.write(root/'split_support.tsv',['smaller_side','historical']+list(sets),rows)
print('SPLITS',(root/'split_support.tsv').read_text())
print('MATCHED',(root/'matched/summary.tsv').read_text())
print('PASS')
