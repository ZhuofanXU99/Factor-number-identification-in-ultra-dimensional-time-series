"""Verify the complete sensitivity delivery and package reading materials."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json,re,subprocess,zipfile
import pandas as pd
from PIL import Image
ROOT=Path(__file__).resolve().parents[1]
def digest(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for b in iter(lambda:f.read(8*1024**2),b''):h.update(b)
    return h.hexdigest()
pdf=ROOT/'reports/ERA5_完整春季_四季24h训练窗回测.pdf';md=pdf.with_suffix('.md')
info=subprocess.check_output(['pdfinfo',str(pdf)],text=True);pages=int(re.search(r'Pages:\s+(\d+)',info).group(1));assert 14<=pages<=20
subprocess.run(['pdftotext','-layout',str(pdf),str(ROOT/'validation/report_text.txt')],check=True)
t=(ROOT/'validation/report_text.txt').read_text();assert all(k in t for k in ['744','10224','40','78','99999'])
assert not any(k in t for k in ['dtype:','Name:','Traceback','NaN'])
assert all(len(p.strip())>60 for p in t.split('\f')[:pages])
links=0;link_paths=[]
for f in [ROOT/'README.md',md]:
    for target in re.findall(r'\]\(([^)]+)\)',f.read_text()):
        if target.endswith('.zip') or target.startswith(('https:','http:','#')):continue
        link_paths.append(f.parent/target.split('#')[0]);links+=1
fig=list((ROOT/'figures').glob('*.png'));assert len(fig)==7
for f in fig:
    with Image.open(f) as im:im.verify()
    assert f.with_suffix('.pdf').exists()
checks=json.loads((ROOT/'validation/independent_checks.json').read_text());assert checks['status']=='PASS' and checks['cases']==20 and checks['models']==40
assert checks['protocol_sha256']==digest(ROOT/'protocol.json')
q=pd.read_csv(ROOT/'tables/window_24h.csv');assert len(q)==40 and q.groupby(['season','algorithm']).size().eq(5).all()
v=pd.read_csv(ROOT/'tables/validation_selected_windows.csv')
assert len(v)==8
for row in v.itertuples():
    candidates=q[(q.season==row.season)&(q.algorithm==row.algorithm)]
    assert row.validation_RMSE_24h==candidates.validation_RMSE_24h.min()
    assert f'{row.weighted_RMSE_K:.3f}' in md.read_text()
sources={};p=json.loads((ROOT/'protocol.json').read_text())
for s in p['cases']:
    m=json.loads((ROOT/'cache'/s['case_id']/'metadata.json').read_text());f=Path(m['binary_path'])
    if str(f) not in sources:
        actual=digest(f);assert actual==m['raw_sha256'];sources[str(f)]=actual
    for phase in ['development','final']:
        model=ROOT/'results'/s['case_id']/phase/'model.mat';sources[str(model.resolve())]=digest(model)
for f in (ROOT.parents[1]/'v4_realdata_ERA5/data/processed').glob('era5_t_202503*.nc'):
    if f.is_file() and f.suffix in ['.nc','.grib']:sources[str(f)]=digest(f)
project=ROOT.parents[1]
deps=['v4_realdata_ERA5/+eastasia/build_gh.m','v4_realdata_ERA5/+eastasia/design.m','v4_realdata_ERA5/+eastasia/pairs.m','v4_realdata_ERA5/+eastasia/cpca.m','v4_realdata_ERA5/dependencies/+cpfm/basis.m','v4_realdata_ERA5/dependencies/+cpfm/leading_eigen.m','v4_realdata_ERA5/dependencies/+loger/gamma_rand.m','v6_rankestimator/er_branch.m','v6_rankestimator/scan_method.m','v6_rankestimator/+erv6/goe_pool.m','v6_rankestimator/goe_top2_mex.mexa64','v4_realdata_ERA5/scripts/download_era5.py','v4_realdata_ERA5/scripts/convert_era5.py','v4_realdata_ERA5/scripts/era5_io.py','v4_realdata_ERA5/scripts/range_download.py','v6_realdata_ERA5/scripts/build_report.py']
for f in deps:sources[str(project/f)]=digest(project/f)
(ROOT/'validation/source_manifest.json').write_text(json.dumps(sources,ensure_ascii=False,indent=2)+'\n')
review=ROOT/'validation/visual_review.json'
visual=json.loads(review.read_text()) if review.exists() else dict(status='PENDING',note='PDF pages rendered; manual visual inspection not yet completed')
visual_pass=visual.get('status')=='PASS' and visual.get('pdf_sha256')==digest(pdf)
delivery=dict(status='PASS' if visual_pass else 'PASS_NUMERIC_AND_FILES',cases=20,models=40,pdf_pages=pages,figure_pairs=7,verified_links=links,sources=len(sources),numeric_validation='PASS',visual_review=visual,selection_disclosure='All 5 windows reported; validation selection and test-minimum diagnostic explicitly separate')
(ROOT/'validation/delivery_checks.json').write_text(json.dumps(delivery,ensure_ascii=False,indent=2)+'\n')
task=dict(status='COMPLETE' if visual_pass else 'REPORT_READY_FOR_VISUAL_REVIEW',download_status='COMPLETE',numeric_validation='PASS',visual_review='PASS' if visual_pass else 'PENDING',cases=20,models=40,pdf_pages=pages,updated_utc=datetime.now(timezone.utc).isoformat())
(ROOT/'TASK_STATUS.json').write_text(json.dumps(task,ensure_ascii=False,indent=2)+'\n')
for target in link_paths:assert target.exists(),str(target)
paths=[]
for folder in ['scripts','tables','figures','reports','validation']:
    for f in (ROOT/folder).rglob('*'):
        if f.is_file() and '__pycache__' not in f.parts and 'render' not in f.parts and not f.name.startswith('contact_') and f.name!='output_manifest.json':paths.append(f)
paths += [ROOT/'README.md',ROOT/'protocol.json',ROOT/'TASK_STATUS.json']
manifest={str(f.relative_to(ROOT)):digest(f) for f in sorted(paths)}
(ROOT/'validation/output_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n')
zp=ROOT/'ERA5_完整春季四季回测_阅读包.zip'
with zipfile.ZipFile(zp,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for f in sorted(paths+[ROOT/'validation/output_manifest.json']):z.write(f,Path('ERA5_完整春季四季回测')/f.relative_to(ROOT))
with zipfile.ZipFile(zp) as z:assert z.testzip() is None
print(json.dumps(delivery,ensure_ascii=False));print(zp);print('ZIP bytes',zp.stat().st_size)
