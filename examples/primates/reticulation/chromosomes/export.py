#!/usr/bin/env python3
"""Export the same vector paths to a print PDF and a 4500 pixel PNG."""
from pathlib import Path
import cairosvg
d=Path('results')
s=(d/'multi.svg').read_bytes()
cairosvg.svg2pdf(bytestring=s,write_to=str(d/'multi.pdf'))
cairosvg.svg2png(bytestring=s,output_width=4500,write_to=str(d/'multi.png'))
print('CairoSVG',cairosvg.__version__)
