#!/usr/bin/env python3
"""Real alignment, screen, MAFFT, IQ-TREE and safe-rerun test on an installed CLI."""
import csv
import gzip
import hashlib
import json
from pathlib import Path
import random
import subprocess
import sys
import tempfile


def main(exe):
    rng = random.Random(137)
    seq = ''.join(rng.choices('ACGT', k=220000))
    with tempfile.TemporaryDirectory(prefix="ortho-test-") as td:
        root = Path(td)
        data = {}
        for i, sp in enumerate('ABCD'):
            rec = list(seq)
            for k in rng.sample(range(len(seq)), i*2300):
                rec[k] = rng.choice('ACGT'.replace(rec[k],''))
            data[sp] = ''.join(rec)
            (root / (sp+'.fa')).write_text('>chr'+sp+'\n'+data[sp]+'\n')
        out = root/'run'
        phy = out/'phylo'
        def run(sub, opts, fail=False):
            cmd = [exe, sub, '-o',out.name,'--tree-ref','A','--loci','24','--locus-len','1000',
                   '--seed','73','--locus-min-gap','500','--tree-methods','concat','--outgroup','D',
                   '--iqtree-model','GTR+G','--bootstrap','0','--formats','svg','-t','2',
                   '--block-gap','20000','--min-block','5000',*opts]
            proc = subprocess.run(cmd, cwd=td, text=True, stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
            if (proc.returncode != 0) != fail:
                print(proc.stdout[-3000:])
                raise AssertionError(str(cmd))
            return proc.stdout
        def rows(path):
            with (phy/path).open() as f:
                return list(csv.DictReader(f, delimiter='\t'))
        def signature():
            return {p.relative_to(phy):hashlib.sha256(p.read_bytes()).hexdigest()
                    for p in phy.rglob('*') if p.is_file()}

        inputs = ['--aligner','minimap2','--preset','asm10','--pairs','ref','--filter','1']
        inputs += [sp+'='+sp+'.fa' for sp in data]
        run('run',['--strict-loci',*inputs])
        initial = [r for r in rows('loci.tsv') if r['species']=='B']
        assert len(initial)==24 and not (phy/'orthology').exists()
        # Plant exact copies of six chosen windows on non-alignment contigs.
        full = root/'full assembly.fa.gz'
        def write_extra(records, main):
            with gzip.open(full,'wt') as f:
                f.write('>chrB\n'+main.lower()+'\n')
                for rec in records:
                    s = data['B'][int(rec['start'])-1:int(rec['end'])]
                    f.write('>aux_'+rec['locus']+'\n'+s+'\n')
        write_extra(initial[:6],data['B'])
        spec=['--orthology-fasta','B='+str(full)]
        run('tree',['--orthology','synteny','--tree-msa','concat',*spec])
        meta=json.loads((phy/'tree.json').read_text())
        assert meta['strict_loci'] and meta['loci']==18 and meta['msa']=='concat'
        checked=rows('orthology/decisions.tsv')
        assert len(checked)==24 and [r['reason'] for r in checked]==['competing']*6+['kept']*18
        assert {r['locus'] for r in rows('loci.tsv')}=={r['locus'] for r in initial[6:]}
        assert len(list((phy/'loci').glob('*.fa')))==18
        assert len((phy/'concat.fa').read_text().split('>')[1].splitlines()[0])==1
        assert len(''.join((phy/'concat.fa').read_text().split('>')[1].splitlines()[1:]))==18000
        old=signature()
        msg=run('tree',['--orthology','reciprocal','--orthology-min-loci','19',*spec],True)
        assert 'below minimum' in msg and signature()==old
        write_extra(initial,data['B'])
        msg=run('tree',['--orthology','flanked',*spec],True)
        assert 'retained 0/24' in msg and signature()==old
        write_extra([],data['B'][:-1]+'N')
        msg=run('tree',['--orthology','reciprocal',*spec],True)
        assert 'disagrees with aligned record' in msg and signature()==old
        write_extra(initial[:6],data['B'])
        fresh=['--orthology','flanked','--flank-bp','500',*spec]
        # Also exercise the run command before it writes any plot tables.
        out=root/'second'
        phy=out/'phylo'
        run('run',fresh+inputs)
        info=json.loads((phy/'tree.json').read_text())
        retained=info['loci']
        assert 0<retained<=18 and info['orthology']['decisions']['competing']==6
        assert len(list((phy/'loci').glob('*.aln.fa')))==retained
        print('INSTALLED_CLI',json.dumps(dict(original=24,competing=6,synteny=18,flanked=retained,
                                              protected_failures=3)))


if __name__=='__main__':
    main(sys.argv[1] if len(sys.argv)>1 else 'genoastra')
