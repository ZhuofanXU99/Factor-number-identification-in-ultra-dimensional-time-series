"""Landscape review renderer adapted from the previous master/advice."""
from pathlib import Path
import html,itertools
from PIL import Image as PILImage
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.pagesizes import A4,landscape
from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,Image,Table,TableStyle,PageBreak
ROOT=Path(__file__).resolve().parents[1]
class BookmarkedDoc(SimpleDocTemplate):
 def afterFlowable(self, flowable):
  if isinstance(flowable, Paragraph) and flowable.style.name=='title':
   title=flowable.getPlainText();key='page_'+str(self.page)
   self.canv.bookmarkPage(key);self.canv.addOutlineEntry(title,key,level=0,closed=False)


class Report:
 def __init__(self,title,subtitle):self.title=title;self.subtitle=subtitle;self.pages=[]
 def add(self,title,paras=None,rows=None,fig=None,caption='',widths=None,links=None):
  self.pages.append(dict(title=title,paras=paras or [],rows=rows,fig=fig,caption=caption,widths=widths,links=links or []))
 def write(self,stem):
  lines=['# '+self.title,'',self.subtitle,'','2026-11-03｜范围：ERA5 东亚四季｜完整2025春季重新拟合；包含表示、预测与诊断。','', '## 内容索引','']
  lines += [f'{i}. {p["title"]}' for i,p in enumerate(self.pages,1)];lines+=['']
  for p in self.pages:
   lines+=['## '+p['title'],'']
   for para in p['paras']:lines += [para,'']
   if p['rows']:
    rows=p['rows'];lines += ['| '+' | '.join(rows[0])+' |','| '+' | '.join(['---']*len(rows[0]))+' |']+['| '+' | '.join(map(str,r))+' |' for r in rows[1:]]+['']
   if p['fig']:lines += [f'![{p["caption"]}](figs/{p["fig"]}.png)','',p['caption'],'']
   for label,target in p['links']:lines += [f'[{label}]({target})','']
  (ROOT/(stem+'.md')).write_text('\n'.join(lines)+'\n')
  self.pdf(stem)
 def pdf(self,stem):
  for name,file in [('Latin','/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'),('CJK','/usr/share/fonts/truetype/droid/DroidSansFallbackFull.ttf')]:pdfmetrics.registerFont(TTFont(name,file))
  def rich(t):return ''.join('<font name="'+font+'">'+html.escape(''.join(chars))+'</font>' for font,chars in itertools.groupby(str(t),key=lambda c:'CJK' if ord(c)>=0x2e80 else 'Latin'))
  W,H=landscape(A4);margin=32;CW=W-2*margin
  body=ParagraphStyle('body',fontName='CJK',fontSize=10,leading=15,spaceAfter=7,wordWrap='CJK')
  title=ParagraphStyle('title',parent=body,fontSize=17,leading=23,spaceAfter=10)
  small=ParagraphStyle('small',parent=body,fontSize=8.5,leading=12,spaceAfter=5)
  cell=ParagraphStyle('cell',parent=body,fontSize=8.4,leading=12,spaceAfter=0)
  story=[]
  for i,p in enumerate(self.pages):
   if i:story.append(PageBreak())
   story.append(Paragraph(rich(p['title']),title))
   if i==0:story.append(Paragraph(rich(self.title+'｜'+self.subtitle+'｜2026-11-03'),small))
   for para in p['paras']:story.append(Paragraph(rich(para),body))
   if p['rows']:
    n=len(p['rows'][0]);widths=[CW*x/sum(p['widths']) for x in p['widths']] if p['widths'] else [CW/n]*n
    tab=Table([[Paragraph(rich(x),cell) for x in row] for row in p['rows']],colWidths=widths,repeatRows=1)
    tab.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e6eef5')),('GRID',(0,0),(-1,-1),.35,colors.HexColor('#bac7d1')),('VALIGN',(0,0),(-1,-1),'MIDDLE'),('TOPPADDING',(0,0),(-1,-1),5),('BOTTOMPADDING',(0,0),(-1,-1),5)]));story.extend([tab,Spacer(1,8)])
   if p['fig']:
    path=ROOT/'figs'/(p['fig']+'.png');w,h=PILImage.open(path).size
    # Keep maps large on landscape A4, leaving space for measured interpretation.
    used=34+sum(Paragraph(rich(x),body).wrap(CW,1000)[1]+7 for x in p['paras'])
    if p['rows']:used+=tab.wrap(CW,1000)[1]+8
    if i==0:used+=32
    available=max(180,H-76-used-42)
    scale=min(CW/w,available/h);story.append(Image(str(path),width=w*scale,height=h*scale))
    story.append(Spacer(1,4));story.append(Paragraph(rich(p['caption']),small))
   for label,target in p['links']:
    story.append(Paragraph(rich(label+'：'+target),small))
  def footer(c,d):
   c.setFont('Latin',8);c.drawString(margin,18,'ERA5 East Asia | ER3 | '+stem);c.drawRightString(W-margin,18,str(d.page))
  BookmarkedDoc(str(ROOT/(stem+'.pdf')),pagesize=(W,H),leftMargin=margin,rightMargin=margin,topMargin=26,bottomMargin=32,title=self.title,author='CP TimeSeries Experiment').build(story,onFirstPage=footer,onLaterPages=footer)

