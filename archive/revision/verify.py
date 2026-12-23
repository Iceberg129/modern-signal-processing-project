"""Check the supplied edition's DOCX structure, final PDF and figure exports."""
from pathlib import Path
import re
import zipfile
import fitz
import docx
from docx.oxml.ns import qn
from PIL import Image
from lxml import etree as ET
from summarize import root

def verify():
    report=root/'report'
    d=docx.Document(next(report.glob('*.docx')))
    assert len(d.tables)==5 and len(d.inline_shapes)>=6
    eq=[p for p in d.paragraphs if p.style.name=='Equation']
    assert len(eq)==14
    for i,p in enumerate(eq,1):
        assert p.text.strip()=='(%d)'%i and len(list(p._p.iter(qn('m:oMath'))))==1
    assert not zipfile.ZipFile(next(report.glob('*.docx'))).testzip()
    s=(root/'manuscript.txt').read_text()
    assert len(re.findall(r'^\[\d+\] ',s,flags=re.M))==12
    for i in range(1,7):
        f=next((root/'figures').glob(f'Fig{i}_*.pdf'))
        with fitz.open(f) as g:
            assert len(g)==1 and abs(g[0].rect.width*25.4/72-146)<.02
            spans=[span for b in g[0].get_text('dict')['blocks'] if 'lines' in b for line in b['lines'] for span in line['spans']]
            assert min(sp['size'] for sp in spans)>=6.99
            assert all(k[2]!='Type3' for k in g[0].get_fonts())
        with Image.open(f.with_suffix('.png')) as im:
            assert abs(im.info['dpi'][0]-600)<1 and abs(im.width/600*25.4-146)<.1
        assert ET.parse(str(f.with_suffix('.svg'))).findall('.//{http://www.w3.org/2000/svg}text')
    with fitz.open(next(report.glob('*.pdf'))) as p:
        assert len(p)==13
        for j,pg in enumerate(p):
            assert [m[4] for m in pg.get_text('words') if m[1]>761]==([str(j)] if j else [])
            text=pg.get_text()
            assert not any(t in text for t in ['待填','XXXX','\ufffd','□'])
            assert len(text)>150
        assert '97.5%' in p[1].get_text() and '93.7%' in p[8].get_text()
        assert '10.94' in p[8].get_text() and '14/59' in p[11].get_text()
        # LibreOffice shares a resource dictionary across pages. Count actual draw commands.
        uses=[re.findall(rb'/fzFrm[0-9]+\s+Do',pg.read_contents()) for pg in p]
        assert [len(v) for v in uses]==[0,0,0,0,0,0,2,1,1,1,1,0,0]
        assert len(set(sum(uses,[])))==6
    print('Verified 13 pages, 14 numbered Word equations, 5 tables, 6 vector panels and 18 figure files.')
if __name__=='__main__':verify()
