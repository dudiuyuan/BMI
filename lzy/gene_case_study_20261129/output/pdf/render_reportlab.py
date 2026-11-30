"""Portable PDF with embedded English fonts and embedded report figures."""
from pathlib import Path
import hashlib,html,json,re
from PIL import Image as PILImage
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4,landscape
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import mm
from reportlab.platypus import BaseDocTemplate,PageTemplate,Frame,Paragraph,Spacer,Table,TableStyle,Image,PageBreak,NextPageTemplate,KeepTogether
from pypdf import PdfReader

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[1]
SOURCE=ROOT/'gene_cases_and_boundary_diagnostics.md'
PDF=OUT/'gene_cases_and_boundary_diagnostics_with_figures.pdf'
METHODS=['standard','time','time-dynamics','diagonal-time-dynamics','diagonal-time','euclidean','pearson']
pdfmetrics.registerFont(TTFont('CJK','C:/Windows/Fonts/arial.ttf',subfontIndex=0))
pdfmetrics.registerFont(TTFont('CJKB','C:/Windows/Fonts/arialbd.ttf',subfontIndex=0))
pdfmetrics.registerFontFamily('CJK',normal='CJK',bold='CJKB',italic='CJK',boldItalic='CJKB')
NORMAL=ParagraphStyle('body',fontName='CJK',fontSize=9.5,leading=15.5,wordWrap=None,spaceAfter=6,textColor=colors.HexColor('#1d2c3e'))
STYLES={n:ParagraphStyle('h'+str(n),parent=NORMAL,fontName='CJKB',fontSize={1:19,2:13,3:11}[n],
    leading={1:27,2:20,3:17}[n],spaceBefore=12,spaceAfter=9,keepWithNext=True,textColor=colors.HexColor('#174a70')) for n in [1,2,3]}
CELL=ParagraphStyle('cell',parent=NORMAL,fontSize=8,leading=12,spaceAfter=0)
CAPTION=ParagraphStyle('caption',parent=NORMAL,fontSize=8,leading=12,alignment=1,spaceAfter=0)


def inline(s):
    s=html.escape(s)
    s=re.sub(r'`([^`]+)`',r'\1',s)
    s=re.sub(r'\*\*([^*]+)\*\*',r'<b>\1</b>',s)
    s=re.sub(r'\[([^\]]+)\]\((https?://[^)]+)\)',r'<link href="\2" color="#195f8a">\1</link>',s)
    return s


def footer(canvas,doc):
    w,h=canvas._pagesize
    canvas.saveState();canvas.setStrokeColor(colors.HexColor('#d4dee6'));canvas.line(15*mm,12*mm,w-15*mm,12*mm)
    canvas.setFont('CJK',7.5);canvas.setFillColor(colors.HexColor('#64748b'))
    canvas.drawString(15*mm,8*mm,'GSE3635 · Biological validation')
    canvas.drawRightString(w-15*mm,8*mm,f'Page {doc.page}');canvas.restoreState()


def run():
    source=SOURCE.read_bytes();lines=source.decode('utf-8-sig').splitlines()
    portrait=A4;wide=landscape(A4)
    doc=BaseDocTemplate(str(PDF),pagesize=A4,title='Biological validation: methods and results',author='Project 11',
        leftMargin=15*mm,rightMargin=15*mm,topMargin=17*mm,bottomMargin=17*mm)
    doc.addPageTemplates([PageTemplate(id='body',pagesize=portrait,
        frames=[Frame(15*mm,17*mm,portrait[0]-30*mm,portrait[1]-34*mm,leftPadding=0,rightPadding=0,topPadding=0,bottomPadding=0)],onPage=footer),
        PageTemplate(id='chart',pagesize=wide,
        frames=[Frame(15*mm,17*mm,wide[0]-30*mm,wide[1]-32*mm,leftPadding=0,rightPadding=0,topPadding=0,bottomPadding=0)],onPage=footer)])
    story=[];state='body';i=0;figures=[];pending_heading=None

    def body():
        nonlocal state
        if state!='body':story.extend([NextPageTemplate('body'),PageBreak()]);state='body'

    def figure(path,caption):
        nonlocal state,pending_heading
        assert path.exists(),path
        if state!='chart':story.extend([NextPageTemplate('chart'),PageBreak()]);state='chart'
        else:story.append(PageBreak())
        if pending_heading:
            level,title=pending_heading
            story.append(Paragraph(inline(title),STYLES[level]));pending_heading=None
        w,h=PILImage.open(path).size
        scale=min((wide[0]-30*mm)/w,153*mm/h)
        story.append(Image(str(path),width=w*scale,height=h*scale))
        story.append(Spacer(1,3*mm));story.append(Paragraph(inline(caption),CAPTION))
        figures.append(str(path.relative_to(ROOT)))

    while i<len(lines):
        line=lines[i].strip()
        if not line:i+=1;continue
        match=re.fullmatch(r'!\[([^\]]*)\]\(([^)]+)\)',line)
        if match:
            caption,relative=match.groups()
            if relative.endswith(('Process_coarse_phi_balloon.png','Phase_phi_balloon.png')):
                prefix='Process_coarse' if 'Process_coarse' in relative else 'Phase'
                for m in METHODS:figure(ROOT/'figures'/f'{prefix}_phi_{m}.png',caption+' / '+m)
            else:figure(ROOT/relative,caption)
            i+=1;continue
        heading=re.match(r'^(#{1,3})\s+(.+)',line)
        look=i+1
        while look<len(lines) and not lines[look].strip():look+=1
        if heading and look<len(lines) and lines[look].strip().startswith('!['):
            pending_heading=(len(heading[1]),heading[2]);i+=1;continue
        body()
        if line.startswith('```'):
            i+=1;code=[]
            while i<len(lines) and not lines[i].startswith('```'):code.append(lines[i]);i+=1
            box=Table([[Paragraph('<br/>'.join(html.escape(s) for s in code),NORMAL)]],colWidths=[portrait[0]-30*mm])
            box.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,-1),colors.HexColor('#f0f4f8')),('BOX',(0,0),(-1,-1),.4,colors.HexColor('#cbd5e1')),('LEFTPADDING',(0,0),(-1,-1),8),('TOPPADDING',(0,0),(-1,-1),8)]))
            story.extend([box,Spacer(1,3*mm)]);i+=1;continue
        if line.startswith('|'):
            rows=[]
            while i<len(lines) and lines[i].strip().startswith('|'):
                cells=[c.strip() for c in lines[i].strip().strip('|').split('|')]
                if not all(re.fullmatch(r':?-+:?',c) for c in cells):rows.append(cells)
                i+=1
            n=len(rows[0]);width=portrait[0]-30*mm
            weights={2:[.6,.4],3:[.15,.25,.6],5:[.28,.18,.18,.18,.18],6:[.21,.22,.09,.15,.13,.2]}.get(n,[1/n]*n)
            table=Table([[Paragraph(inline(c),CELL) for c in row] for row in rows],colWidths=[width*x for x in weights],repeatRows=1,hAlign='LEFT')
            table.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e7eff7')),('GRID',(0,0),(-1,-1),.35,colors.HexColor('#c4d0dc')),
                ('VALIGN',(0,0),(-1,-1),'TOP'),('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.white,colors.HexColor('#f7f9fb')]),
                ('LEFTPADDING',(0,0),(-1,-1),5),('RIGHTPADDING',(0,0),(-1,-1),5),('TOPPADDING',(0,0),(-1,-1),5),('BOTTOMPADDING',(0,0),(-1,-1),5)]))
            story.extend([table,Spacer(1,3*mm)]);continue
        match=re.match(r'^(#{1,3})\s+(.+)',line)
        if match:
            story.append(Paragraph(inline(match[2]),STYLES[len(match[1])]))
            if len(match[1])==1:
                story.append(Paragraph('Portable English edition: all figures and fonts are embedded.',CAPTION))
            i+=1;continue
        paragraph=[line];i+=1
        while i<len(lines) and lines[i].strip() and not lines[i].lstrip().startswith(('#','|','![','```')):
            paragraph.append(lines[i].strip());i+=1
        story.append(Paragraph(inline(' '.join(paragraph)),NORMAL))
    doc.build(story)
    assert SOURCE.read_bytes()==source
    reader=PdfReader(PDF);text='\n'.join(p.extract_text() for p in reader.pages)
    for phrase in ['data','ELM1','0.994','0.060','BioGRID']:assert phrase.lower() in text.lower(),phrase
    embedded_images=sum(len(p.images) for p in reader.pages)
    assert embedded_images==len(figures)==13
    metadata=dict(pages=len(reader.pages),embedded_images=embedded_images,embedded_fonts=True,
        source_unchanged=True,source_sha256=hashlib.sha256(source).hexdigest(),
        pdf_sha256=hashlib.sha256(PDF.read_bytes()).hexdigest(),pdf_bytes=PDF.stat().st_size,
        figure_files=figures,page_sizes=[list(map(float,p.mediabox[2:])) for p in reader.pages])
    (OUT/'export_verification.json').write_text(json.dumps(metadata,ensure_ascii=True,indent=2),encoding='utf-8')
    print(json.dumps({k:v for k,v in metadata.items() if k not in ['figure_files','page_sizes']},indent=2))


if __name__=='__main__':run()
