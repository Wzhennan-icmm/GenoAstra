#!/usr/bin/env python3
"""Retest the same four constrained hypotheses at twice and three times the number of loci."""
import sys
from pathlib import Path
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'validation'))
import topotest as au
from fit import write
if __name__=='__main__':
    src,dest=map(Path,sys.argv[1:3])
    factor=sys.argv[3]
    assert factor in ['2','3']
    rows=[]
    for test,(group,*units) in au.tests.items():
        if test=='lemurs':continue
        au.tests[test]=(group+factor,*units)
        rows.extend(au.run(test,src,dest))
    write(dest/'tests.tsv','test panel tree pair1 pair2 alternative outside ML_topology logL deltaL p_AU'.split(),rows)
    print((dest/'tests.tsv').read_text(),flush=True)
