"""Render the versioned Markdown research checkpoint as a readable PDF."""
from pathlib import Path
import re,html
from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle,getSampleStyleSheet
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,Table,TableStyle,Image,Preformatted,KeepTogether

ROOT=Path(__file__).parent
FONTS=Path('/usr/share/fonts/truetype/dejavu')
for name,file in [('DejaVu','DejaVuSans.ttf'),('DejaVu-Bold','DejaVuSans-Bold.ttf'),('DejaVu-Oblique','DejaVuSans-Oblique.ttf'),('DejaVuMono','DejaVuSansMono.ttf')]:
    pdfmetrics.registerFont(TTFont(name,str(FONTS/file)))
pdfmetrics.registerFontFamily('DejaVu',normal='DejaVu',bold='DejaVu-Bold',italic='DejaVu-Oblique',boldItalic='DejaVu-Bold')
styles=getSampleStyleSheet()
styles.add(ParagraphStyle('ReportTitle',fontName='DejaVu-Bold',fontSize=23,leading=29,textColor=colors.HexColor('#18364b'),spaceAfter=18))
styles.add(ParagraphStyle('ReportH1',fontName='DejaVu-Bold',fontSize=15,leading=20,textColor=colors.HexColor('#18364b'),spaceBefore=17,spaceAfter=9,keepWithNext=True))
styles.add(ParagraphStyle('ReportH2',fontName='DejaVu-Bold',fontSize=11.5,leading=16,textColor=colors.HexColor('#246b91'),spaceBefore=12,spaceAfter=6,keepWithNext=True))
styles.add(ParagraphStyle('ReportBody',fontName='DejaVu',fontSize=9.5,leading=14,spaceAfter=8,splitLongWords=True,allowWidows=0,allowOrphans=0))
styles.add(ParagraphStyle('ReportSmall',parent=styles['ReportBody'],fontSize=8,leading=11,spaceAfter=4))
styles.add(ParagraphStyle('ReportTable',fontName='DejaVu',fontSize=8,leading=11,spaceAfter=0,splitLongWords=True))
styles.add(ParagraphStyle('ReportCode',fontName='DejaVuMono',fontSize=7,leading=10,backColor=colors.HexColor('#f3f6f8'),leftIndent=8,rightIndent=8,spaceBefore=5,spaceAfter=9))

def inline(text):
    out=html.escape(text)
    out=re.sub(r'`([^`]+)`',lambda m:'<font name="DejaVuMono" size="8">'+m.group(1)+'</font>',out)
    out=re.sub(r'\*\*([^*]+)\*\*',r'<b>\1</b>',out)
    out=re.sub(r'(?<!\*)\*([^*]+)\*(?!\*)',r'<i>\1</i>',out)
    def link(m):
        label,url=m.groups()
        if not url.startswith(('https://','http://')):
            if url.endswith('.zip'):
                url='https://drive.google.com/drive/folders/10F9jK_qVEspkle5ES9HpEJS-j7_VgMcn'
            else:
                kind='tree' if url.endswith('/') else 'blob'
                url='https://github.com/adriandunkley/Wobble-OLP/'+kind+'/olp-3.2-development/development/olp35/'+url
        return '<link href="'+url+'" color="#246b91">'+label+'</link>'
    out=re.sub(r'\[([^]]+)\]\(([^)]+)\)',link,out)
    return out

def page(canvas,doc):
    canvas.saveState();w,h=A4
    canvas.setFont('DejaVu',7);canvas.setFillColor(colors.HexColor('#697784'))
    canvas.drawString(42,25,'Adrian Dunkley | Wobble-OLP 3.5 | Research under revision')
    canvas.drawRightString(w-42,25,str(doc.page));canvas.restoreState()

def render(path):
    source=path.read_text()
    if '@@' in source:raise RuntimeError('Refusing to render incomplete research results')
    lines=source.splitlines();story=[];i=0;width=A4[0]-84
    while i<len(lines):
        line=lines[i].strip()
        if not line:i+=1;continue
        if line.startswith('```'):
            block=[];i+=1
            while i<len(lines) and not lines[i].strip().startswith('```'):
                s=lines[i]
                # Reproduction commands are deliberately short or wrapped by shell backslashes.
                block.append(s);i+=1
            story.append(Preformatted('\n'.join(block),styles['ReportCode']));i+=1;continue
        if line.startswith('|'):
            table=[]
            while i<len(lines) and lines[i].strip().startswith('|'):
                cells=[c.strip() for c in lines[i].strip().strip('|').split('|')]
                if not all(re.fullmatch(r':?-+:?',c.replace(' ','')) for c in cells):table.append(cells)
                i+=1
            n=len(table[0]);weights=[]
            for j in range(n):weights.append(min(35,max(10,max(len(row[j]) for row in table))))
            widths=[width*x/sum(weights) for x in weights]
            if table[0][0]=='Rebuilt HARPS fit':
                widths=[width*x for x in [.33,.14,.14,.15,.24]]
            data=[[Paragraph(inline(c),styles['ReportTable']) for c in row] for row in table]
            t=Table(data,colWidths=widths,repeatRows=1,hAlign='LEFT')
            t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e8f0f5')),
                 ('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.white,colors.HexColor('#f8fafb')]),
                 ('LINEBELOW',(0,0),(-1,0),.5,colors.HexColor('#b6c6d1')),
                 ('VALIGN',(0,0),(-1,-1),'TOP'),('LEFTPADDING',(0,0),(-1,-1),7),
                 ('RIGHTPADDING',(0,0),(-1,-1),7),('TOPPADDING',(0,0),(-1,-1),7),('BOTTOMPADDING',(0,0),(-1,-1),7)]))
            story.append(KeepTogether([t,Spacer(1,11)]));continue
        img=re.match(r'!\[([^]]*)\]\(([^)]+)\)',line)
        if img:
            p=ROOT/img.group(2)
            from PIL import Image as PILImage
            with PILImage.open(p) as im:w,h=im.size
            story.extend([Image(str(p),width=width,height=width*h/w),Spacer(1,10)])
            i+=1;continue
        if line.startswith('# '):story.append(Paragraph(inline(line[2:]),styles['ReportTitle']));i+=1;continue
        if line.startswith('## '):story.append(Paragraph(inline(line[3:]),styles['ReportH1']));i+=1;continue
        if line.startswith('### '):story.append(Paragraph(inline(line[4:]),styles['ReportH2']));i+=1;continue
        if line.startswith('- '):
            story.append(Paragraph('&#8226; '+inline(line[2:]),styles['ReportBody']));i+=1;continue
        paragraph=[line];i+=1
        while i<len(lines) and lines[i].strip() and not lines[i].lstrip().startswith(('#','|','```','![','- ')):
            paragraph.append(lines[i].strip());i+=1
        story.append(Paragraph(inline(' '.join(paragraph)),styles['ReportBody']))
    out=ROOT/'Wobble_OLP35_research_report.pdf'
    doc=SimpleDocTemplate(str(out),pagesize=A4,rightMargin=42,leftMargin=42,topMargin=42,bottomMargin=44,
        title='Wobble-OLP 3.5: expanded HARPS research and validation',author='Adrian Dunkley')
    doc.build(story,onFirstPage=page,onLaterPages=page)
    print(out)

if __name__=='__main__':render(ROOT/'RESEARCH_REPORT.md')
