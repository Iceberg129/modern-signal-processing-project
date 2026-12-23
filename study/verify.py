"""Check the supplied edition's DOCX structure, final PDF and figure exports."""
from pathlib import Path
import re
import zipfile
import fitz
import docx
from docx.oxml.ns import qn
from PIL import Image
from lxml import etree as ET
from stats import root,read
import numpy as np

def verify():
    report=root/'report'
    d=docx.Document(next(report.glob('*.docx')))
    assert len(d.tables)==7 and len(d.inline_shapes)>=6
    eq=[p for p in d.paragraphs if p.style.name=='Equation']
    assert len(eq)==12
    for i,p in enumerate(eq,1):
        assert p.text.strip()=='(%d)'%i and len(list(p._p.iter(qn('m:oMath'))))==1
    assert not zipfile.ZipFile(next(report.glob('*.docx'))).testzip()
    s=(root/'manuscript.txt').read_text()
    assert len(re.findall(r'^\[\d+\] ',s,flags=re.M))==10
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
        assert len(p)==14
        for j,pg in enumerate(p):
            assert [m[4] for m in pg.get_text('words') if m[1]>761]==([str(j)] if j else [])
            text=pg.get_text()
            assert not any(t in text for t in ['待填','XXXX','\ufffd','□'])
            assert len(text)>150
        assert '96.2%' in p[1].get_text() and '35.66' in p[6].get_text()
        assert '99.9%' in p[11].get_text() and '94.7%' in p[12].get_text()
        # LibreOffice shares a resource dictionary across pages. Count actual draw commands.
        uses=[re.findall(rb'/fzFrm[0-9]+\s+Do',pg.read_contents()) for pg in p]
        assert [len(v) for v in uses]==[0,0,0,0,0,0,1,1,1,1,1,1,0,0]
        assert len(set(sum(uses,[])))==6
    numerics()
    print('Verified 14 pages, 12 numbered Word equations, 7 tables, 6 vector figures and 18 figure files.')


def numerics():
    from radar import AU,FU,FS,phasor,refine,pursuit,errors
    import itertools
    # An off-grid noise-free test is independent of any reported Monte Carlo trials.
    f=np.array([-88.04,57.37,171.72,184.53]);q=phasor(f,np.arange(128)/FS)@np.array([1,.6j,.75,-.41j])
    f2,_=refine(q,pursuit(q,4))
    assert max(errors(f2,f)[0])<1e-3
    c=read('classification');r=read('resolution')
    # Check classification counts without the calibration procedure or stats.py summary.
    b=c['scores'][:,:,:,:,3]>c['cut'][:,3]
    counts=np.count_nonzero(b==np.arange(2)[None,:,None,None],axis=(1,2))
    np.testing.assert_equal(counts,[[704,779],[887,966],[960,999]])
    m=read('shared')['scores'][:,:,:,1]>c['cut'][1,3]
    np.testing.assert_equal(np.count_nonzero(m==np.arange(2)[None,:,None],axis=(1,2)),[790,967,997])
    # Check the stored assignment for every 64-sample fitted estimate by full enumeration.
    f=r['freq'][:,:,0,-1];err=r['errors'][:,:,0,-1]
    minimum=np.full(f.shape[:2],np.inf)
    for perm in itertools.permutations(range(4)):
        sse=(((f[:,:,perm]-FU+500)%1000-500)**2).sum(-1)
        minimum=np.minimum(minimum,sse)
    np.testing.assert_allclose(minimum,(err**2).sum(-1),atol=1e-8)
    np.testing.assert_equal((err[:,:,1:3].max(-1)<5.5).sum(1),[151,291,385,448,475,481,483])
    # Validate the direct DFT peak baseline and repeated trial summary.
    z=r['signals'][5,:,1,:64]
    p=abs(np.fft.fft(z,4096))
    local=(p>np.roll(p,1,axis=1))&(p>np.roll(p,-1,axis=1))
    g=np.fft.fftfreq(4096,1/FS)[np.argsort(-np.where(local,p,0))[:,:4]]
    assert sum(max(errors(v,FU)[0][1:3])<5.5 for v in g)==139
    checks=read('ddc')
    np.testing.assert_allclose(checks['ideal'],FU,atol=.001,rtol=0)
    np.testing.assert_allclose(checks['offset']-checks['ideal'],-12.,atol=.001,rtol=0)
    assert round(100*float(checks['rel']),4)==.0653
    conf=read('confirm')['errors'][:,:,:,1:3].max(-1)<5.5
    np.testing.assert_equal(conf.sum(axis=1),[[334,738],[725,947]])
    np.testing.assert_equal((conf[:,:,1]&~conf[:,:,0]).sum(1),[419,228])
    np.testing.assert_equal((conf[:,:,0]&~conf[:,:,1]).sum(1),[15,6])
    print('Independent data checks passed.')
if __name__=='__main__':verify()
