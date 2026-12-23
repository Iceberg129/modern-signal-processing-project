"""Rebuild the editable Chinese report from the supplied course template.
Use with the archived results. The assertions guard key numerical claims.
"""
import os,re,subprocess,shutil,zipfile,io,tempfile
from pathlib import Path
from copy import deepcopy
import docx,fitz
from docx.shared import Pt,Mm,RGBColor
from docx.enum.style import WD_STYLE_TYPE
from docx.enum.text import WD_ALIGN_PARAGRAPH as Al, WD_TAB_ALIGNMENT as Ta
from docx.enum.table import WD_TABLE_ALIGNMENT as TAl,WD_CELL_VERTICAL_ALIGNMENT as VA
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from lxml import etree as ET
from summarize import root,old,loadmat,data
import numpy as np

def check_archive():
    q=loadmat(data/'chain.mat')['Q']
    assert q.shape==(300,7,2,25)
    np.testing.assert_equal(q[:,:,0,6].sum(0),[300,15,278,0,39,214,13])
    np.testing.assert_equal(q[:,:,0,8].sum(0),[300,0,298,5,191,261,0])
    np.testing.assert_equal(q[:,0][:,:,[9,10,11]].sum(axis=0),[[173,126,186],[114,114,288]])
    np.testing.assert_equal(q[:,1,0][:,[9,10]].sum(axis=0),[57,0])
    np.testing.assert_allclose(q[:,:2,:,12:14].mean(0),[[[9.23,23.26],[4.21,7.28]],[[32.59,88.26],[10.71,70.28]]],atol=.005)
    f=loadmat(data/'chain.mat')['params'][:,5,:4]
    small=f[:,1]-f[:,0]<=80
    assert small.sum()==59 and (q[small,5,0,8]==0).sum()==14 and (q[~small,5,0,8]==0).sum()==25
    e=loadmat(data/'tail.mat')['err'][:,1:3]
    t=(e**2).mean(1)
    assert len(e)==6000 and sum((e<5.5).all(axis=1))==5433
    assert np.sqrt(t.mean()).round(2)==10.94 and (100*np.sort(t)[-60:].sum()/t.sum()).round(1)==93.7
    assert abs(old(4)['snr_sweep']['rootmusic']['rmse_pair_all'][7]-16.16)<.005
    assert (loadmat(data/'holdout.mat')['score'].mean(axis=0)[-1].round(2)==[10.16,10.20,7.50,10.35]).all()
check_archive()
out=root/'report';out.mkdir(exist_ok=True)
name='现代信号处理课程设计报告_修订版'
src=(root/'manuscript.txt').read_text().strip()
title=src.splitlines()[0][2:]
maths=list(dict.fromkeys([s[2:] for s in src.splitlines() if s.startswith('= ')]+re.findall(r'\$([^$\n]+)\$',src)))
xml_in='\n\n'.join('$$'+s+'$$' for s in maths)
b=subprocess.run(['pandoc','-f','markdown','-t','docx'],input=xml_in.encode(),stdout=subprocess.PIPE,check=True)
z=ET.fromstring(zipfile.ZipFile(io.BytesIO(b.stdout)).read('word/document.xml'))
eqs=list(z.iter(qn('m:oMath')))
assert len(eqs)==len(maths),(len(eqs),len(maths))
eq=dict(zip(maths,eqs))
doc=docx.Document(root.parents[1]/'materials'/'现代信号处理课程报告模板.docx')
body=doc._element.body
for x in list(body)[19:-1]:body.remove(x)
sect=doc.sections[0]
def tag(name,**a):
    e=OxmlElement(name)
    for k,v in a.items():e.set(qn('w:'+k),str(v))
    return e
def run(r,size=12,b=False,cn='宋体',col='131619',west='Times New Roman'):
    r.font.name=west; r.font.size=Pt(size);r.font.bold=b;r.font.color.rgb=RGBColor.from_string(col)
    r._element.get_or_add_rPr().rFonts.set(qn('w:eastAsia'),cn)
    return r
def fmt(p,lh=20,al=Al.JUSTIFY,first=0,pre=0,post=0,keep=False):
    pf=p.paragraph_format
    pf.line_spacing=Pt(lh);pf.alignment=al;pf.first_line_indent=Pt(first)
    pf.space_before=Pt(pre);pf.space_after=Pt(post);pf.widow_control=False;pf.keep_with_next=keep
    p._p.get_or_add_pPr().append(tag('w:snapToGrid',val='0'))
    return p
def txt(p,s,size=12,b=False,cn='宋体',col='131619',cite=True):
    for part in re.split(r'(\$[^$]+\$|\[\d+(?:[-,]\d+)?\])',s):
        if not part:continue
        if part.startswith('$'):
            om=deepcopy(eq[part[1:-1]])
            for r in om.iter(qn('m:r')):
                prop=tag('w:rPr');prop.append(tag('w:sz',val=22));r.insert(0,prop)
            p._p.append(om)
        elif part.startswith('[') and cite:
            r=run(p.add_run(part),10,False,cn,col);r.font.superscript=True
        else:run(p.add_run(part),size,b,cn,col)
    return p
def style(name,size,bold=False,cn='宋体'):
    s=doc.styles[name] if name in doc.styles else doc.styles.add_style(name,WD_STYLE_TYPE.PARAGRAPH)
    s.font.name='Times New Roman';s.font.size=Pt(size);s.font.bold=bold
    s._element.get_or_add_rPr().rFonts.set(qn('w:eastAsia'),cn)
    s.font.color.rgb=RGBColor.from_string('12161A')
    if name=='Normal':s.paragraph_format.line_spacing=Pt(20)
    if name=='Heading 2':s._element.get_or_add_pPr().append(tag('w:outlineLvl',val='1'))
for args in [('Normal',12),('Title',17,True,'黑体'),('Heading 1',15,True,'黑体'),('Heading 2',14,True,'黑体'),('Caption',10.5),('Equation',12),('References',10.5),('Table Note',9.5),('Table Data',10)]:style(*args)
grid=sect._sectPr.find(qn('w:docGrid'))
if grid is not None:sect._sectPr.remove(grid)
sect.different_first_page_header_footer=True
# Retain the template's grade box, crest and course-information block.
pp=doc.paragraphs
for i in [1,2,4,5,7,8,15,16]:
    pp[i].clear();fmt(pp[i],[0,24,20,0,12,14,0,16,16,0,0,0,0,0,0,35,27][i])
for r in pp[0].runs:
    if r.text:run(r,18,True,'黑体')
fmt(pp[0],32,Al.CENTER,pre=21)
pp[3].clear();pp[3].style='Title'
txt(fmt(pp[3],35,Al.CENTER),title.replace('的短时','的\n短时'),22,True,'黑体')
pp[6].paragraph_format.line_spacing=1.0
pp[6].alignment=Al.CENTER
for j,k in enumerate(['课程名称','课 程 号','学    生','学    号','任课教师','专业班级']):
    p=pp[9+j];p.clear();p._p.remove(p._p.pPr)
    fmt(p,30,Al.LEFT);p.paragraph_format.left_indent=Mm(34)
    p.paragraph_format.tab_stops.add_tab_stop(Mm(66))
    run(p.add_run(k+'：\t'),15,False,'黑体')
    if j==0:run(p.add_run('现代信号处理'),15,False,'黑体')
    else:run(p.add_run('\u2002'*14),15).underline=True
for i,s in [(17,'重庆大学微电子与通信工程学院'),(18,'2026 年 12 月')]:
    pp[i].clear();txt(fmt(pp[i],30,Al.CENTER),s,17 if i==17 else 15,True,'黑体')
# The supplied template uses a structured PAGE field in addition to a paragraph.
sect._sectPr.find(qn('w:pgNumType')).set(qn('w:start'),'0')
for area in [sect.first_page_footer,sect.first_page_header,sect.footer,sect.header]:
    area.is_linked_to_previous=False
    for node in list(area._element):area._element.remove(node)
    area.add_paragraph(style='Normal')
for area in [sect.first_page_header,sect.first_page_footer]:
    run(area.paragraphs[0].add_run('\u00a0'),9)
for node in list(sect._sectPr.findall(qn('w:headerReference'))):
    sect._sectPr.remove(node);sect._sectPr.insert(0,node)
p=sect.footer.paragraphs[0];fmt(p,14,Al.CENTER)
p._p.append(tag('w:fldSimple',instr='PAGE'))
head=sect.header.paragraphs[0];head.clear();fmt(head,14,Al.LEFT)
head.paragraph_format.tab_stops.add_tab_stop(Mm(146),Ta.RIGHT)
txt(head,'现代信号处理课程设计\t重庆大学微电子与通信工程学院',9,False,'宋体','535D63')
for st in ['Header','Footer','Heading 1']:
    for a in doc.styles[st]._element.xpath('.//w:pBdr|.//w:pageBreakBefore|.//w:numPr'):a.getparent().remove(a)
def table(n,rows):
    widths={1:[23,46,51,26],2:[33,48,40,25],3:[22,21,21,21,39,22],4:[41,26,26,27,26],5:[31,27,44,44]}[n]
    t=doc.add_table(rows=len(rows),cols=len(widths));t.autofit=False;t.alignment=TAl.CENTER
    for c,w in zip(t.columns,widths):c.width=Mm(w)
    mar=tag('w:tblCellMar')
    for s in ['top','bottom','left','right']:mar.append(tag('w:'+s,w='25' if s in ['top','bottom'] else '47',type='dxa'))
    t._tbl.tblPr.append(mar)
    for i,rr in enumerate(rows):
        assert len(rr)==len(widths)
        r=t.rows[i];r._tr.get_or_add_trPr().append(tag('w:cantSplit'))
        if i==0:r._tr.get_or_add_trPr().append(tag('w:tblHeader'))
        for j,(s,w) in enumerate(zip(rr,widths)):
            c=r.cells[j];c.width=Mm(w);c.vertical_alignment=VA.CENTER
            pr=c._tc.get_or_add_tcPr()
            borders=tag('w:tcBorders')
            if i==0:borders.append(tag('w:top',val='single',sz=9,color='24343C'))
            if i in [0,len(rows)-1]:borders.append(tag('w:bottom',val='single',sz=5 if not i else 8,color='35434C'))
            pr.append(borders)
            p=c.paragraphs[0];p.style='Table Data'
            txt(fmt(p,17,Al.LEFT if j==0 else Al.CENTER),s,9.5 if n in [2,3,4] else 10,i==0,'黑体' if not i else '宋体')
def display(line,n):
    p=doc.add_paragraph(style='Equation');fmt(p,20,Al.LEFT,pre=4,post=5)
    pf=p.paragraph_format;pf.line_spacing=1.05
    pf.tab_stops.add_tab_stop(Mm(73),Ta.CENTER);pf.tab_stops.add_tab_stop(Mm(145.5),Ta.RIGHT)
    run(p.add_run('\t'),11)
    p._p.append(deepcopy(eq[line]))
    run(p.add_run(f'\t({n})'),11)
def figure(n,cap):
    p=fmt(doc.add_paragraph(),16,Al.CENTER,pre=3,post=1,keep=True)
    p.paragraph_format.line_spacing=1.
    fig=p.add_run().add_picture(str(next((root/'figures').glob('Fig'+str(n)+'_*.png'))),width=Mm(146))
    fig._inline.docPr.set('descr',cap)
    p=fmt(doc.add_paragraph(style='Caption'),15,Al.JUSTIFY,post=5)
    title,body=cap.split('。',1)
    txt(p,'图 '+str(n)+'  '+title+'。',10.5,True,'黑体');txt(p,body,10.5)
    p.paragraph_format.keep_together=True

ne=0;nt=0
for num,pg in enumerate(src.split('==='),2):
    lines=pg.strip().splitlines();ii=0
    while ii<len(lines):
        l=lines[ii];ii+=1
        if l.startswith('# '):p=txt(fmt(doc.add_paragraph(style='Title'),29,Al.CENTER,post=10),l[2:],17,True,'黑体')
        elif l.startswith('#'):
            level=int(l[1]); p=doc.add_paragraph(style=f'Heading {level}')
            txt(fmt(p,24 if level==1 else 22,Al.LEFT,pre=7 if ii>1 else 0,post=5,keep=True),l[3:],16-level,True,'黑体')
        elif l.startswith(':'):
            lab,s=l[1:].split('  ');p=fmt(doc.add_paragraph(),20,post=3)
            txt(p,lab+'  ',12,True,'黑体');txt(p,s)
        elif l.startswith('= '):
            ne+=1;display(l[2:],ne)
        elif l.startswith('!'):
            figure(int(l[1]),l[3:])
        elif l.startswith('@'):
            nt+=1; assert nt==int(l[1])
            p=fmt(doc.add_paragraph(style='Caption'),17,Al.CENTER,pre=5,post=3,keep=True)
            txt(p,'表 '+l[1]+'  '+l[3:],10.5,True,'黑体')
            rows=[]
            while ii<len(lines) and lines[ii][0]=='|':rows.append(lines[ii][1:].split('|'));ii+=1
            table(nt,rows)
        elif l.startswith(';'):txt(fmt(doc.add_paragraph(style='Table Note'),14,pre=3,post=5),'注  '+l[1:],9.5,False,'宋体','35434C')
        elif l.startswith('['):
            p=fmt(doc.add_paragraph(style='References'),20,Al.LEFT,first=-22,post=2)
            p.paragraph_format.left_indent=Pt(22);p.paragraph_format.tab_stops.add_tab_stop(Pt(22))
            txt(p,l.replace('] ',']\t',1),10.5,cite=False)
        else:p=txt(fmt(doc.add_paragraph(),20,first=24,post=2),l)
        if ii==1:p.paragraph_format.page_break_before=True
doc.core_properties.author='';doc.core_properties.title=title
doc.core_properties.subject='现代信号处理课程设计'; doc.core_properties.last_modified_by=''
doc.save(out/(name+'.docx'))
# Use a private fontconfig scope to provide Song/Hei fallbacks for Linux only.
with tempfile.TemporaryDirectory(dir=root) as d:
    temp=Path(d)
    env=dict(os.environ,TMPDIR=d)
    if Path('/etc/fonts/fonts.conf').exists():
        conf=temp/'fonts.conf'
        conf.write_text('<?xml version="1.0"?><!DOCTYPE fontconfig SYSTEM "urn:fontconfig:fonts.dtd"><fontconfig><include>/etc/fonts/fonts.conf</include>'+''.join(f'<match target="pattern"><test name="family"><string>{k}</string></test><edit name="family" mode="prepend" binding="strong"><string>{v}</string></edit></match>' for k,v in [('宋体','Noto Serif CJK SC'),('SimSun','Noto Serif CJK SC'),('黑体','Noto Sans CJK SC'),('SimHei','Noto Sans CJK SC'),('Times New Roman','Liberation Serif')])+'</fontconfig>')
        env['FONTCONFIG_FILE']=str(conf)
    subprocess.run(['soffice','-env:UserInstallation='+(temp/'lo').as_uri(),'--headless','--convert-to','pdf','--outdir',d,str(out/(name+'.docx'))],env=env,check=True)
    pdf=fitz.open(temp/(name+'.pdf'))
    n=0
    # Some versions of Writer import the template's first footer as the default.
    for word in pdf[0].get_text('words'):
        if word[1]>755 and word[4]=='0':
            pdf[0].add_redact_annot(fitz.Rect(word[:4]))
    pdf[0].apply_redactions()
    for page in pdf:
        for info in page.get_image_info(xrefs=True):
            rect=fitz.Rect(info['bbox'])
            if rect.width<390:continue
            n+=1
            with fitz.open(next((root/'figures').glob('Fig'+str(n)+'_*.pdf'))) as figurepdf:
                assert abs(rect.width/rect.height-figurepdf[0].rect.width/figurepdf[0].rect.height)<.02
                page.delete_image(info['xref'])
                page.show_pdf_page(rect,figurepdf,0)
    assert n==6
    pdf.save(out/(name+'.pdf'),garbage=4,deflate=True)
print(ne,'equations,',nt,'tables,',len(pdf),'pages')
