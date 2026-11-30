#!/usr/bin/env python3
"""Render readable Chinese Markdown documentation to PDF using ReportLab."""
import re, sys, html
from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.styles import getSampleStyleSheet,ParagraphStyle
from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,Preformatted,Image,PageBreak
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
pdfmetrics.registerFont(TTFont('CJK','/usr/share/fonts/truetype/droid/DroidSansFallbackFull.ttf'))
styles=getSampleStyleSheet()
base=ParagraphStyle('CJK',fontName='CJK',fontSize=9,leading=14,wordWrap='CJK',spaceAfter=6)
head=ParagraphStyle('Head',parent=base,fontSize=14,leading=20,spaceBefore=10,spaceAfter=8)
code=ParagraphStyle('Code',parent=base,fontSize=8,leading=12)
for name in sys.argv[1:]:
 p=Path(name); story=[]; incode=False; lines=[]
 for line in p.read_text().splitlines():
  if line.startswith(('```','~~~')):
   incode=not incode;continue
  if not line.strip(): story.append(Spacer(1,4));continue
  if line.startswith('!['):
   m=re.search(r'\]\((.*?)\)',line)
   if m:
    img=(p.parent/m.group(1)).resolve()
    if img.exists():
     im=Image(str(img)); scale=min(480/im.imageWidth,330/im.imageHeight); im.drawWidth=im.imageWidth*scale;im.drawHeight=im.imageHeight*scale;story.append(im)
   continue
  line=re.sub(r'\[([^\]]+)\]\([^)]*\)',r'\1',line)
  line=re.sub(r'[*`]', '',line)
  st=head if line.startswith('#') else (code if incode else base)
  line=line.lstrip('# ').replace('$','')
  story.append(Paragraph(html.escape(line),st))
 def footer(c,d):
  c.setFont('CJK',8);c.drawString(42,25,p.stem);c.drawRightString(550,25,str(d.page))
 doc=SimpleDocTemplate(str(p.with_suffix('.pdf')),pagesize=(595.28,841.89),leftMargin=42,rightMargin=42,topMargin=40,bottomMargin=40)
 doc.build(story,onFirstPage=footer,onLaterPages=footer)
 print(p.with_suffix('.pdf'))
