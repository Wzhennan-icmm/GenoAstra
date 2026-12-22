#!/usr/bin/env python3
"""Small plotting primitives for the primate study using GenoAstra's SVG writer."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path('scripts').resolve()))
import mumsyn as ga
ink='#102E43'
slate='#466378'
light='#E6EDF1'
teal='#007A74'
gold='#B74725'
blue='#3569AC'
purple='#7053A0'
class Figure:
    def __init__(self,w,h,kicker,title,caption):
        self.v=ga.SVG(w,h,title)
        self.width=w
        self.box(0,0,w,h,'#FFFFFF')
        self.box(0,0,12,132,teal)
        self.txt(40,34,kicker,17,teal,b=True)
        self.txt(40,79,title,36,ink,b=True)
        self.txt(40,116,caption,20,slate)
        self.line(40,139,w-38,139,light)
    def txt(self,x,y,t,s=18,c=ink,a='start',b=False,i=False):
        self.v.text(x,y,str(t),size=s,anchor=a,color=c,weight='bold' if b else 'normal',extra=' font-style="italic"' if i else '')
    def line(self,x,y,u,v,c=light,w=1.6):
        self.v.add(f'<path d="M{x},{y} L{u},{v}" stroke="{c}" stroke-width="{w}" fill="none"/>')
    def dot(self,x,y,r,c,stroke='none'):
        self.v.add(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{c}" stroke="{stroke}" stroke-width="1.8"/>')
    def box(self,x,y,w,h,c):
        self.v.add(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{c}"/>')
    def save(self,path):
        path.parent.mkdir(exist_ok=True,parents=True)
        self.v.save(str(path))
