#!/usr/bin/env python3
"""Prespecified taxon sets. Controls never enter the primary network."""
groups={'bab':'Purs Pkin Pcyn Panu Ppap Pham'.split(),
        'ape':'Nsik Ngab Ncon Nleu Nann'.split()}
outgroups={'bab':'Tgel Late Mleu Msph Caty Cchr Clun Ctor Mmul Msyl Hsap'.split(),
           'ape':'Hleu Ssyn Hmol Hagi Hpil Hklo Hmue Ppyg Pabe Gber Ggor Ptro Ppan Hsap'.split()}
swaps={'bab':('Pcyn','YC2'),'ape':('Nsik','NS2')}
def panel(g,name):
    x=groups[g]+[outgroups[g][int(name=='outgroup')]]
    if name in ['switch','switchsh']:
        a,b=swaps[g];x[x.index(a)]=b
    if name=='olive':x[x.index('Panu')]='Pan0'
    if name=='families':
        x=(['Purs','Pkin','Pcyn','Panu','Tgel','Late','Caty','Mmul'] if g=='bab' else
            ['Nsik','Ngab','Ncon','Nleu','Nann','Ssyn','Hleu','Hmol'])
    if name in ('COP','DH79'):x[x.index('Pcyn')]=name
    return x
def variants(g):
    return ['primary','outgroup','switch','weak','switchsh','families']+(['olive','COP','DH79'] if g=='bab' else [])
def seed_tree(g,ts):
    if g=='bab':
        if len(ts)==8:return '((((Purs,Pkin),Pcyn),Panu),(Tgel,Late),(Caty,Mmul));'
        a,b,c,d,e,f,o=ts
        return f'((({a},{b}),{c}),(({d},{e}),{f}),{o});'
    if len(ts)==8:return '(((Nleu,Nsik),Ncon),(Ngab,Nann),((Hleu,Ssyn),Hmol));'
    a,b,c,d,e,o=ts
    return f'((({d},{a}),{c}),({b},{e}),{o});'
