"""Measure printed numeral ink for Latin digits in the five vector figures.
Use the Matplotlib subset fonts embedded in the manuscript at their printed size.
Use the glyph height (PyMuPDF's glyph bbox may be typographic, so measure via fonts).
"""
import fitz,glob,io
from fontTools.ttLib import TTFont
print(fitz.VersionBind)
d=fitz.open(glob.glob('pkg/*v017.pdf')[0])
for i,p in enumerate(d):
    fonts={}
    for x,*_ in p.get_fonts():
        name,ext,typ,buf=d.extract_font(x)
        if ext!='ttf':continue
        f=TTFont(io.BytesIO(buf))
        if 'glyf' not in f or 'zero' not in f['glyf']:continue
        z=f['glyf']['zero']
        fonts[name.split('+')[-1]]=(z.yMax-z.yMin)/f['head'].unitsPerEm
    R=[]
    for b in p.get_text('dict')['blocks']:
        for l in b.get('lines',[]):
            for s in l['spans']:
                a=s['font'].split('+')[-1]
                if a in fonts and '0' in s['text']:
                    R.append((round(s['size']*fonts[a]*25.4/72,3),s['text'][:16],a))
    if R: print(i+1, min(R),max(R))
print('source lines >80 bytes',sum(len(l)>80 for l in open(glob.glob('pkg/*v017.tex')[0],'rb').read().splitlines()))
