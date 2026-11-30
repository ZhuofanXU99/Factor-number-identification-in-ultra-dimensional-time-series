"""Verify the complete sensitivity delivery and package reading materials."""
from pathlib import Path
import hashlib,json,re,subprocess,zipfile
import pandas as pd
from PIL import Image
ROOT=Path(__file__).resolve().parents[1]
def digest(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for b in iter(lambda:f.read(8*1024**2),b''):h.update(b)
    return h.hexdigest()
pdf=ROOT/'reports/ERA5_24h训练窗口敏感性实验.pdf';md=pdf.with_suffix('.md')
info=subprocess.check_output(['pdfinfo',str(pdf)],text=True);pages=int(re.search(r'Pages:\s+(\d+)',info).group(1));assert 12<=pages<=18
subprocess.run(['pdftotext','-layout',str(pdf),str(ROOT/'validation/report_text.txt')],check=True)
t=(ROOT/'validation/report_text.txt').read_text();assert all(k in t for k in ['2.596','2.554','32','336','99999'])
assert not any(k in t for k in ['dtype:','Name:','Traceback','NaN'])
assert all(len(p.strip())>60 for p in t.split('\f')[:pages])
links=0
for f in [ROOT/'README.md',md]:
    for target in re.findall(r'\]\(([^)]+)\)',f.read_text()):
        if target.endswith('.zip') or target.startswith(('https:','http:','#')):continue
        assert (f.parent/target.split('#')[0]).exists(),target;links+=1
fig=list((ROOT/'figures').glob('*.png'));assert len(fig)==6
for f in fig:
    with Image.open(f) as im:im.verify()
    assert f.with_suffix('.pdf').exists()
checks=json.loads((ROOT/'validation/independent_checks.json').read_text());assert checks['status']=='PASS' and checks['cases']==16 and checks['models']==32
q=pd.read_csv(ROOT/'tables/window_24h.csv');assert len(q)==32 and q.groupby(['season','algorithm']).size().eq(4).all()
sources={};p=json.loads((ROOT/'protocol.json').read_text())
for s in p['cases']:
    m=json.loads((ROOT/'cache'/s['case_id']/'metadata.json').read_text());f=Path(m['binary_path'])
    if str(f) not in sources:
        actual=digest(f);assert actual==m['raw_sha256'];sources[str(f)]=actual
    for phase in ['development','final']:
        model=ROOT/'results'/s['case_id']/phase/'model.mat';sources[str(model.resolve())]=digest(model)
for f in (ROOT/'data').rglob('*'):
    if f.is_file() and f.suffix in ['.nc','.grib']:sources[str(f)]=digest(f)
project=ROOT.parents[1]
deps=['v4_realdata_ERA5/+eastasia/build_gh.m','v4_realdata_ERA5/+eastasia/design.m','v4_realdata_ERA5/+eastasia/pairs.m','v4_realdata_ERA5/+eastasia/cpca.m','v4_realdata_ERA5/dependencies/+cpfm/basis.m','v4_realdata_ERA5/dependencies/+cpfm/leading_eigen.m','v4_realdata_ERA5/dependencies/+loger/gamma_rand.m','v6_rankestimator/er_branch.m','v6_rankestimator/scan_method.m','v6_rankestimator/+erv6/goe_pool.m','v6_rankestimator/goe_top2_mex.mexa64','v4_realdata_ERA5/scripts/download_era5.py','v4_realdata_ERA5/scripts/convert_era5.py','v4_realdata_ERA5/scripts/era5_io.py','v4_realdata_ERA5/scripts/range_download.py','v6_realdata_ERA5/scripts/build_report.py']
for f in deps:sources[str(project/f)]=digest(project/f)
(ROOT/'validation/source_manifest.json').write_text(json.dumps(sources,ensure_ascii=False,indent=2)+'\n')
delivery=dict(status='PASS',cases=16,models=32,pdf_pages=pages,figure_pairs=6,verified_links=links,sources=len(sources),numeric_validation='PASS',visual_review='All PDF pages inspected on rendered contact sheets; results and comparison pages inspected at readable resolution',selection_disclosure='All 4 windows reported; validation selection and test-minimum diagnostic explicitly separate')
(ROOT/'validation/delivery_checks.json').write_text(json.dumps(delivery,ensure_ascii=False,indent=2)+'\n')
paths=[]
for folder in ['scripts','tables','figures','reports','validation']:
    for f in (ROOT/folder).rglob('*'):
        if f.is_file() and '__pycache__' not in f.parts and 'render' not in f.parts and not f.name.startswith('contact_') and f.name!='output_manifest.json':paths.append(f)
paths += [ROOT/'README.md',ROOT/'protocol.json',ROOT/'data/march_status.json']
manifest={str(f.relative_to(ROOT)):digest(f) for f in sorted(paths)}
(ROOT/'validation/output_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n')
zp=ROOT/'ERA5_24h窗口敏感性_阅读包.zip'
with zipfile.ZipFile(zp,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for f in sorted(paths+[ROOT/'validation/output_manifest.json']):z.write(f,Path('ERA5_24h窗口敏感性')/f.relative_to(ROOT))
with zipfile.ZipFile(zp) as z:assert z.testzip() is None
print(json.dumps(delivery,ensure_ascii=False));print(zp);print('ZIP bytes',zp.stat().st_size)
