"""Verify delivered reports, links, artifacts, and make a portable reading ZIP."""
from pathlib import Path
import hashlib, json, re, subprocess, zipfile
import pandas as pd
from PIL import Image

ROOT=Path(__file__).resolve().parents[1]
def digest(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for block in iter(lambda:f.read(8*1024**2),b''):h.update(block)
    return h.hexdigest()
pdf=ROOT/'reports/ERA5_四季样本外回测_ER3与固定rank.pdf';md=pdf.with_suffix('.md')
info=subprocess.check_output(['pdfinfo',str(pdf)],text=True);pages=int(re.search(r'Pages:\s+(\d+)',info).group(1));assert pages==19
subprocess.run(['pdftotext','-layout',str(pdf),str(ROOT/'validation/report_text.txt')],check=True)
text=(ROOT/'validation/report_text.txt').read_text();assert all(k in text for k in ['21','34','35','32','1.000277','91.5%','98.1%','4576'])
assert not any(k in text for k in ['dtype:','Name:','Traceback','NaN'])
split=text.split('\f');assert all(len(t.strip())>50 for t in split[:pages])
links=0
for file in [md,ROOT/'README.md']:
    for target in re.findall(r'\]\(([^)]+)\)',file.read_text()):
        if target.startswith(('http:','https:','#')):continue
        assert (file.parent/target.split('#')[0]).exists(),(file,target)
        links+=1
figures=sorted((ROOT/'figures').glob('*.png'));assert len(figures)==14
for f in figures:
    with Image.open(f) as im:im.verify()
    assert f.with_suffix('.pdf').exists()
assert json.loads((ROOT/'validation/independent_checks.json').read_text())['status']=='PASS'
assert json.loads((ROOT/'validation/error_decomposition.json').read_text())['status']=='PASS'
metrics=pd.read_csv(ROOT/'tables/forecast_metrics.csv');assert len(metrics)==88
assert len(pd.read_csv(ROOT/'tables/paired_rank_comparison.csv'))==48

source={}
for s in ['MAM','JJA','SON','DJF']:
    meta=json.loads((ROOT/'cache'/s/'metadata.json').read_text())
    for f in meta['sources']:
        path=Path(f['path']);assert digest(path)==f['sha256'];source[str(path)]=f['sha256']
project=ROOT.parents[1]
deps=['v4_realdata_ERA5/+eastasia/build_gh.m','v4_realdata_ERA5/+eastasia/design.m','v4_realdata_ERA5/+eastasia/pairs.m','v4_realdata_ERA5/+eastasia/cpca.m','v4_realdata_ERA5/+eastasia/config.m','v4_realdata_ERA5/dependencies/+cpfm/basis.m','v4_realdata_ERA5/dependencies/+cpfm/leading_eigen.m','v4_realdata_ERA5/dependencies/+cpfm/options.m','v4_realdata_ERA5/dependencies/+cpfm/mode_unfold.m','v4_realdata_ERA5/dependencies/+logercp/read_block.m','v4_realdata_ERA5/dependencies/+loger/gamma_rand.m','v4_realdata_ERA5/dependencies/+era5exp/weights.m','v6_rankestimator/er_branch.m','v6_rankestimator/scan_method.m','v6_rankestimator/+erv6/goe_pool.m','v6_rankestimator/goe_top2_mex.mexa64','v6_realdata_ERA5/scripts/build_report.py','v4_realdata_ERA5/data/ne_110m_land.geojson']
for name in deps:
    f=project/name;source[str(f)]=digest(f)
(ROOT/'validation/source_manifest.json').write_text(json.dumps(source,ensure_ascii=False,indent=2)+'\n')
delivery=dict(status='PASS',pdf_pages=pages,figures_png=14,figures_pdf=14,verified_links=links,source_files=len(source),main_metric_rows=88,paired_rank_comparisons=48,
              visual_review='All 19 pages inspected via rendered contact sheets; main result and seasonal table pages inspected at readable resolution',
              independent_numeric_checks='PASS',reading_package='reports, figures, tables, scripts, protocol, validation; large model/data caches remain in workspace')
(ROOT/'validation/delivery_checks.json').write_text(json.dumps(delivery,ensure_ascii=False,indent=2)+'\n')
paths=[]
for folder in ['scripts','tables','reports','figures','validation','results']:
    for f in (ROOT/folder).rglob('*'):
        if not f.is_file() or '__pycache__' in f.parts:continue
        if 'render' in f.parts or f.name.startswith('contact_') or f.name=='output_manifest.json':continue
        paths.append(f)
paths.extend(ROOT/f for f in ['protocol.json','diagnostic_note.json','README.md'])
manifest={str(f.relative_to(ROOT)):digest(f) for f in sorted(paths)}
(ROOT/'validation/output_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n')
zip_path=ROOT/'ERA5_四季回测_阅读包.zip'
with zipfile.ZipFile(zip_path,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for f in sorted(paths+[ROOT/'validation/output_manifest.json']):
        if 'results' in f.relative_to(ROOT).parts:continue
        z.write(f,Path('ERA5_四季回测')/f.relative_to(ROOT))
with zipfile.ZipFile(zip_path) as z:
    assert z.testzip() is None
    assert any(n.endswith('.md') for n in z.namelist())
print(json.dumps(delivery,ensure_ascii=False));print(zip_path);print('ZIP bytes',zip_path.stat().st_size)
