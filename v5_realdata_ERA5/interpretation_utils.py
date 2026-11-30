"""Shared rendering/provenance helpers for measured v5 interpretation figures."""
from pathlib import Path
import hashlib
import html
import json
import numpy as np
from scipy.optimize import linear_sum_assignment


def file_hash(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(4 << 20), b''):
            h.update(block)
    return h.hexdigest()


def match_columns(old, new):
    """One-to-one absolute spatial cosine matching; no significance claim."""
    a = old / np.maximum(np.linalg.norm(old, axis=0), 1e-30)
    b = new / np.maximum(np.linalg.norm(new, axis=0), 1e-30)
    cos = a.T @ b
    i, j = linear_sum_assignment(-np.abs(cos))
    return cos, [(int(x + 1), int(y + 1), float(cos[x, y])) for x, y in zip(i, j)]


def save_figure(fig, root, name):
    import matplotlib.pyplot as plt
    folder = root / 'reports' / 'figures'
    folder.mkdir(parents=True, exist_ok=True)
    fig.savefig(folder / (name + '.png'), dpi=155, bbox_inches='tight')
    fig.savefig(folder / (name + '.pdf'), bbox_inches='tight')
    plt.close(fig)
    return 'figures/' + name + '.png'


def write_interpretation(root, sections, sources, checks):
    payload = {'kind': 'postprocessing of saved upper-bound-rank models; no refitting',
               'sources': [{'path': str(p), 'sha256': file_hash(p)} for p in sorted(set(sources))],
               'checks': checks, 'sections': sections}
    path = root / 'reports' / 'interpretation.json'
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + '\n')


def interpretation_markdown(root):
    path = root / 'reports' / 'interpretation.json'
    if not path.exists():
        return ''
    data = json.loads(path.read_text())
    lines = ['\n## 上界 rank 的图像与 interpretation\n']
    for section in data['sections']:
        lines += ['### ' + section['heading'], '']
        lines += [p + '\n' for p in section.get('paragraphs', [])]
        if section.get('figure'):
            lines += [f"![{section['caption']}]({section['figure']})", '']
        for label, target in section.get('links', []):
            lines += [f'[{label}]({target})', '']
    return '\n'.join(lines)


def interpretation_pdf(root):
    from reportlab.platypus import Paragraph, Image, PageBreak, Spacer
    from reportlab.lib.styles import ParagraphStyle
    from reportlab.lib.units import mm
    from reportlab.lib.utils import ImageReader
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont
    path = root / 'reports' / 'interpretation.json'
    if not path.exists():
        return []
    for name, font in [('VisualLatin', '/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'),
                       ('VisualCJK', '/usr/share/fonts/truetype/droid/DroidSansFallbackFull.ttf')]:
        pdfmetrics.registerFont(TTFont(name, font))
    def rich(text):
        # Embedded fonts: retain Latin superscripts and mathematical symbols.
        return ''.join(f'<font name="{"VisualCJK" if ord(c) >= 0x2e80 else "VisualLatin"}">{html.escape(c)}</font>' for c in text)
    body = ParagraphStyle('VisualBody', fontName='VisualCJK', fontSize=9, leading=13, wordWrap='CJK', spaceAfter=5)
    title = ParagraphStyle('VisualTitle', parent=body, fontSize=14, leading=19, spaceAfter=8)
    caption = ParagraphStyle('VisualCaption', parent=body, fontSize=8, leading=11)
    story = []
    for section in json.loads(path.read_text())['sections']:
        story += [PageBreak(), Paragraph(rich(section['heading']), title)]
        story += [Paragraph(rich(p), body) for p in section.get('paragraphs', [])]
        if section.get('figure'):
            image_path = root / 'reports' / section['figure']
            w, h = ImageReader(str(image_path)).getSize()
            scale = min(258 * mm / w, 127 * mm / h)
            story += [Spacer(1, 2 * mm), Image(str(image_path), width=w * scale, height=h * scale),
                      Paragraph(rich(section['caption']), caption)]
        for label, target in section.get('links', []):
            story += [Paragraph(rich(f'{label}：{target}'), caption)]
    return story
