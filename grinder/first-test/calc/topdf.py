"""guide.md + drawings -> one PDF"""
import subprocess,os
from docx import Document
from docx.shared import Pt,Cm,RGBColor
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
os.makedirs("/tmp/w/g",exist_ok=True); subprocess.run(["pandoc","../첫실험_안내.md","-o","/tmp/w/g/d.docx"],check=True); d=Document("/tmp/w/g/d.docx")
for s in d.sections: s.page_width,s.page_height=Cm(21),Cm(29.7); s.left_margin=s.right_margin=Cm(1.7); s.top_margin=s.bottom_margin=Cm(1.6)
for st in d.styles:
    if st.type in(1,2):
        rp=st.element.get_or_add_rPr(); f=rp.find(qn('w:rFonts'))
        if f is None: f=OxmlElement('w:rFonts'); rp.insert(0,f)
        for k in list(f.attrib): del f.attrib[k]
        for k in('ascii','hAnsi','eastAsia','cs'): f.set(qn('w:'+k),'NanumBarunGothic')
        if st.name.startswith('Heading') or st.name=='Title': st.font.color.rgb=RGBColor(0x1f,0x2f,0x45); st.font.size=Pt(18 if st.name=='Title' else 13)
        elif st.type==1: st.font.size=Pt(9.8)
W={5:[1.3,5.2,2.4,1.4,7.3],3:[4.2,6.0,7.4],8:[2.2]+[1.7]*5+[3.4,3.5]}
for t in d.tables:
    t.autofit=False; w=W.get(len(t.columns)) if len(t.columns)!=2 else [5,12.6]
    pr=t._tbl.tblPr; b=OxmlElement('w:tblBorders')
    for e in('top','bottom','insideH','insideV','left','right'): x=OxmlElement('w:'+e); x.set(qn('w:val'),'single'); x.set(qn('w:sz'),'4'); x.set(qn('w:color'),'AAAAAA'); b.append(x)
    pr.append(b)
    for i,g in enumerate(t._tbl.tblGrid.findall(qn('w:gridCol'))): g.set(qn('w:w'),str(int(w[i]*567)))
    for r in t.rows:
        r._tr.get_or_add_trPr().append(OxmlElement('w:cantSplit'))
        for i,c in enumerate(r.cells):
            c.width=Cm(w[i])
            for p in c.paragraphs: p.paragraph_format.space_before=p.paragraph_format.space_after=Pt(2)
d.save("/tmp/w/g/d2.docx"); subprocess.run(["soffice","--headless","--convert-to","pdf","--outdir","/tmp/w/g","/tmp/w/g/d2.docx"],check=True,capture_output=True)
subprocess.run(["pdfunite","/tmp/w/g/d2.pdf","../도면.pdf","../첫실험_20대1_구동부.pdf"],check=True)
