from pathlib import Path
import re,html,argparse
from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,PageBreak,Table,TableStyle,Image,KeepTogether
from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.enums import TA_LEFT
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.utils import ImageReader
from fontTools.ttLib import TTFont as FontToolsFont
p=Path(__file__).resolve().parents[1]/'reports'
ap=argparse.ArgumentParser();ap.add_argument('--stem',default='EAST_ASIA_EXPERIMENT_ZH');args=ap.parse_args();stem=args.stem
assert re.fullmatch(r'[A-Za-z0-9_]+',stem)
for n,f in [('Latin','/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'),('LatinBold','/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf'),('CJK','/usr/share/fonts/truetype/droid/DroidSansFallbackFull.ttf')]:pdfmetrics.registerFont(TTFont(n,f))
cmap=FontToolsFont('/usr/share/fonts/truetype/droid/DroidSansFallbackFull.ttf').getBestCmap()
def chars(s,bold=False):
 out=[];prev=None;chunk=''
 for ch in s:
  font='CJK' if ord(ch) in cmap else ('LatinBold' if bold else 'Latin')
  if font!=prev and chunk:
   out.append(f'<font name="{prev}">{html.escape(chunk)}</font>');chunk=''
  prev=font;chunk+=ch
 if chunk:out.append(f'<font name="{prev}">{html.escape(chunk)}</font>')
 return ''.join(out)
def inline(s):
 parts=re.split(r'(\*\*.*?\*\*|`[^`]+`)',s)
 out=[]
 for part in parts:
  if part.startswith('**'):out.append('<font color="#173f63">'+chars(part[2:-2],True)+'</font>')
  elif part.startswith('`'):out.append('<font color="#43586b">'+chars(part[1:-1])+'</font>')
  else:out.append(chars(part))
 return ''.join(out)
styles={
'body':ParagraphStyle('body',fontName='Latin',fontSize=9.5,leading=15.3,spaceAfter=7,wordWrap='CJK',allowWidows=0,allowOrphans=0),
'h1':ParagraphStyle('h1',fontName='LatinBold',fontSize=21,leading=30,textColor=colors.HexColor('#143d61'),spaceAfter=12,keepWithNext=True,wordWrap='CJK'),
'h2':ParagraphStyle('h2',fontName='LatinBold',fontSize=15.5,leading=23,textColor=colors.HexColor('#16466c'),spaceAfter=10,keepWithNext=True,wordWrap='CJK'),
'h3':ParagraphStyle('h3',fontName='LatinBold',fontSize=11.5,leading=18,textColor=colors.HexColor('#16466c'),spaceBefore=5,spaceAfter=7,keepWithNext=True,wordWrap='CJK'),
'cell':ParagraphStyle('cell',fontName='Latin',fontSize=8.5,leading=13.2,wordWrap='CJK'),
'caption':ParagraphStyle('caption',fontName='Latin',fontSize=8,leading=12,textColor=colors.HexColor('#536778'),spaceAfter=8,wordWrap='CJK'),
}
W,H=595.276,841.89;left=46;right=46;avail=W-left-right
story=[];ht=[]
lines=(p/(stem+'.md')).read_text().splitlines();i=0
while i<len(lines):
 line=lines[i].strip()
 if not line:i+=1;continue
 if line=='<!-- PAGEBREAK -->':story.append(PageBreak());ht.append('<div class="pagebreak"></div>');i+=1;continue
 if line.startswith('|'):
  rows=[];raw=[]
  while i<len(lines) and lines[i].strip().startswith('|'):
   cells=[x.strip() for x in lines[i].strip().strip('|').split('|')];i+=1
   if all(re.fullmatch(r'[:\- ]+',x) for x in cells):continue
   rows.append([Paragraph(inline(x),styles['cell']) for x in cells]);raw.append(cells)
  n=len(rows[0]);weights={2:[.35,.65],3:[.45,.275,.275],4:[.29,.22,.22,.27],5:[.25,.20,.18,.185,.185]}.get(n,[1/n]*n)
  if '编号' in raw[0][0]:weights=[.08,.92]
  if '建议阶段' in raw[0][0]:weights=[.22,.49,.29]
  t=Table(rows,colWidths=[avail*q for q in weights],repeatRows=1,hAlign='LEFT')
  t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e8f0f6')),('GRID',(0,0),(-1,-1),.4,colors.HexColor('#c2cfdb')),('VALIGN',(0,0),(-1,-1),'TOP'),('LEFTPADDING',(0,0),(-1,-1),6),('RIGHTPADDING',(0,0),(-1,-1),6),('TOPPADDING',(0,0),(-1,-1),5),('BOTTOMPADDING',(0,0),(-1,-1),5),('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.white,colors.HexColor('#f8fafc')])]))
  story.append(KeepTogether([t,Spacer(1,10)]) if t.wrap(avail,700)[1]<620 else t)
  ht.append('<table>'+''.join('<tr>'+''.join(('<th>' if r==0 else '<td>')+html.escape(x)+('</th>' if r==0 else '</td>') for x in cells)+'</tr>' for r,cells in enumerate(raw))+'</table>')
  continue
 m=re.match(r'!\[(.*?)\]\((.*?)\)',line)
 if m:
  cap,src=m.groups();iw,ih=ImageReader(str(p/src)).getSize();height=min(620,avail*ih/iw)
  story.append(KeepTogether([Image(str(p/src),width=height*iw/ih,height=height),Spacer(1,4),Paragraph(inline(cap),styles['caption'])]))
  ht.append(f'<figure><img src="{src}"><figcaption>{html.escape(cap)}</figcaption></figure>');i+=1;continue
 if line.startswith('#'):
  q=len(line)-len(line.lstrip('#'));v=line[q:].strip();style={1:'h1',2:'h2',3:'h3'}[q];story.append(Paragraph(inline(v),styles[style]));ht.append(f'<h{q}>{html.escape(v)}</h{q}>')
 else:
  story.append(Paragraph(inline(line),styles['body']));hv=html.escape(line);hv=re.sub(r'\*\*(.*?)\*\*',r'<strong>\1</strong>',hv);hv=re.sub(r'`(.*?)`',r'<code>\1</code>',hv);ht.append('<p>'+hv+'</p>')
 i+=1

def footer(c,doc):
 c.saveState();c.setStrokeColor(colors.HexColor('#c5d5e1'));c.line(left,37,W-right,37)
 c.setFont('Latin',8);c.setFillColor(colors.HexColor('#536778'));c.drawString(left,24,'ERA5 East Asia | Data, calibration and model results');c.drawRightString(W-right,24,str(doc.page));c.restoreState()
doc=SimpleDocTemplate(str(p/(stem+'.pdf')),pagesize=(W,H),leftMargin=left,rightMargin=right,topMargin=42,bottomMargin=49,title='ERA5 东亚实验：进度、方法与结果',author='Project analysis',pageCompression=1)
doc.build(story,onFirstPage=footer,onLaterPages=footer)
css='''@page{size:A4;margin:16mm}body{font-family:"Noto Sans CJK SC",sans-serif;font-size:10pt;line-height:1.6;color:#243746;max-width:950px;margin:auto}h1,h2,h3{color:#16466c}table{border-collapse:collapse;width:100%;font-size:9pt;margin:12px 0}td,th{border:1px solid #c2cfdb;padding:7px;text-align:left}th{background:#e8f0f6}figure{margin:14px 0}img{width:100%}figcaption{font-size:9pt;color:#536778}code{font-size:9pt;overflow-wrap:anywhere}.pagebreak{break-before:page}'''
(p/(stem+'.html')).write_text('<!DOCTYPE html><html lang="zh-CN"><meta charset="UTF-8"><title>ERA5 东亚实验：进度、方法与结果</title><style>'+css+'</style><body>'+''.join(ht)+'</body></html>')
print(p/(stem+'.pdf'))
