#!/usr/bin/env python3
"""Export a vector PDF and a high-resolution PNG from the GenoAstra SVG."""
from pathlib import Path
import cairosvg
d=Path(__file__).resolve().parent/'results'
svg=(d/'synteny.svg').read_bytes()
cairosvg.svg2pdf(bytestring=svg,write_to=str(d/'synteny.pdf'))
cairosvg.svg2png(bytestring=svg,output_width=3600,write_to=str(d/'synteny.png'))
print('CairoSVG',cairosvg.__version__)
