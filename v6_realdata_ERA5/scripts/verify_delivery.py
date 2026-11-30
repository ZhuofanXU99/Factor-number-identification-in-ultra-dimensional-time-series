"""Check report artifacts, Markdown links, PDF text and final output digests."""
from pathlib import Path
import json,re,hashlib,subprocess,platform,importlib.metadata
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
pdf=ROOT/'reports/ERA5_ER3_vs_LogER_四季东亚对比报告.pdf';md=pdf.with_suffix('.md')
assert pdf.exists() and md.exists()
text=subprocess.check_output(['pdftotext','-layout',str(pdf),'-'],text=True)
info=subprocess.check_output(['pdfinfo',str(pdf)],text=True)
pages=int(re.search(r'Pages:\s+(\d+)',info).group(1))
for phrase in ['ERA5','ER3','Log-ER','DJF','MAM','JJA','SON','no_plateau_cap','terminal','0.6843','0.7228','GOE','真实']:
    assert phrase in text,phrase
assert '\ufffd' not in text
links=re.findall(r'\]\(([^)]+)\)',md.read_text())
assert links and all((md.parent/p).exists() for p in links)
assert len(list((ROOT/'figures').glob('*.png')))==8
assert len(list((ROOT/'figures').glob('*.pdf')))==8
for s in ['DJF','MAM','JJA','SON']:
    mf=json.loads((ROOT/f'results/{s}/reconstruction_manifest.json').read_text());assert mf['status']=='COMPLETE'
    assert json.loads((ROOT/f'results/{s}/reconstruction_audit.json').read_text())['status']=='PASS'
    assert json.loads((ROOT/f'results/{s}/spectrum_audit.json').read_text())['status']=='PASS'
audit=json.loads((ROOT/'validation/independent_validation.json').read_text());assert audit['status']=='PASS' and audit['reconstruction_baseline_rows_verified']==16
assert len(pd.read_csv(ROOT/'tables/reconstruction_comparison.csv'))==32
assert len(pd.read_csv(ROOT/'tables/reconstruction_by_level.csv'))==384
assert len(pd.read_csv(ROOT/'tables/hope_status_comparison.csv'))==16
versions={'python':platform.python_version(),'platform':platform.platform()}
for name in ['numpy','scipy','pandas','matplotlib','reportlab','Pillow']:versions[name]=importlib.metadata.version(name)
(ROOT/'validation/python_versions.json').write_text(json.dumps(versions,indent=2)+'\n')
(ROOT/'validation/report_extracted_text.txt').write_text(text)
record=dict(status='PASS',pdf_pages=pages,pdf_bytes=pdf.stat().st_size,markdown_bytes=md.stat().st_size,figure_pairs=8,markdown_image_links_verified=len(links),baseline_rows_verified=16,comparison_rows=32,level_rows=384,HOPE_status_rows=16)
(ROOT/'validation/delivery_validation.json').write_text(json.dumps(record,indent=2)+'\n')
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for chunk in iter(lambda:f.read(2**20),b''):h.update(chunk)
    return h.hexdigest()
artifacts=[p for p in ROOT.rglob('*') if p.is_file() and p.suffix in ['.m','.py','.json','.csv','.pdf','.png','.md'] and 'final_manifest' not in p.name and '__pycache__' not in str(p)]
(ROOT/'validation/final_manifest_sha256.json').write_text(json.dumps({str(p.relative_to(ROOT)):sha(p) for p in sorted(artifacts)},ensure_ascii=False,indent=2)+'\n')
print(json.dumps(record,indent=2))
