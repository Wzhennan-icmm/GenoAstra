"""Drop each sampled O. sativa chromosome in turn, keeping all other MAFFT alignments fixed."""
import collections,csv,sys,json,concurrent.futures
from pathlib import Path
sys.path.insert(0,str(Path('scripts').resolve()))
import mumsyn as m
import argparse
from prepare import meta
root=Path("run/phylo")
names=list(meta)
groups={r['locus']:r['sequence'] for r in csv.DictReader((root/'loci.tsv').open(),delimiter='\t') if r['species']=='Osat'}
blocks=dict(zip(groups,m.alignment_files(str(root/'loci'),groups)))
orig=(root/'species_tree.treefile').read_text().strip()
splits,tips=m.tree_splits(orig)
assert set(names)==tips
parser=argparse.ArgumentParser()
m.add_tree_args(parser)
args=parser.parse_args(['--seed','37','--tree-methods','concat','--outgroup','Lper','--iqtree-model','GTR+G','--bootstrap','0'])
tools=m.tree_tools(args,names,['concat'])
def compute(chrom):
    ids=[k for k in groups if groups[k]!=chrom]
    target=Path('leave_out',chrom)
    target.mkdir(parents=True,exist_ok=False)
    block=[(sp,''.join(blocks[l][sp] for l in ids)) for sp in names]
    aln=target/'concat.fa'
    m.write_fasta(str(aln),block)
    newick=m.run_concat_iqtree(args,tools['iqtree'],str(aln),None,names,str(target),1)['newick'].strip()
    sp,ts=m.tree_splits(newick)
    assert ts==tips
    print("LEFT_OUT",chrom,len(ids),len(sp^splits),newick,flush=True)
    return dict(omitted_chr=chrom,removed_loci=len(groups)-len(ids),kept_loci=len(ids),aligned_sites=len(block[0][1]),rf=len(sp^splits),newick=newick)
with concurrent.futures.ThreadPoolExecutor(4) as pool:
    records=list(pool.map(compute, sorted(set(groups.values()),key=int)))
with open("leave_out/trees.tsv","w") as out:
    w=csv.DictWriter(out,fieldnames=list(records[0]),delimiter='\t',lineterminator='\n')
    w.writeheader()
    w.writerows(records)
