"""Verify deliverables and create hashes for the ratio/alpha supplement."""
from pathlib import Path
import hashlib,json,re,subprocess
import pandas as pd
import numpy as np

ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'loger_ratio_alpha'
reports=OUT/'reports';main=reports/'LogER_ratio曲线与alpha敏感性_四季东亚报告.pdf';atlas=reports/'LogER_四季逐lag前段ratio图册.pdf'
def pages(p):
    info=subprocess.check_output(['pdfinfo',str(p)],text=True)
    return int(re.search(r'Pages:\s+(\d+)',info).group(1))
main_text=subprocess.check_output(['pdftotext','-layout',str(main),'-'],text=True)
atlas_text=subprocess.check_output(['pdftotext','-layout',str(atlas),'-'],text=True)
for word in ['1005','1008','1028','1006','0.01630796','0.01129874','931','1004','Log-ER','SON','499','199','提前']:
    assert word in main_text,word
assert '\ufffd' not in main_text
assert pages(atlas)==16
for s in ['DJF','MAM','JJA','SON']:assert s in atlas_text
links=0
for md in [main.with_suffix('.md'),OUT/'逐lag图册.md',OUT/'README.md']:
    for link in re.findall(r'\]\(([^)]+)\)',md.read_text()):assert (md.parent/link).exists(),(md,link);links+=1
assert len(list((OUT/'figures').glob('*.png')))==9 and len(list((OUT/'figures').glob('*.pdf')))==9
assert len(list((OUT/'atlas').glob('*.png')))==16
rank=pd.read_csv(OUT/'tables/rank_summary.csv');assert len(rank)==16 and all(rank.status=='terminal') and all(rank.stop_lag==24)
assert len(pd.read_csv(OUT/'tables/all_lag_paths.csv'))==384
assert len(pd.read_csv(OUT/'tables/ratio_diagnostics_all_lags.csv'))==768
assert len(pd.read_csv(OUT/'tables/ratio_diagnostics_lag24.csv'))==32
expected={'DJF':[1005]*4,'MAM':[1008]*4,'JJA':[1028]*4,'SON':[1005,1005,1005,1006]}
for s,vals in expected.items():assert rank[rank.season==s].sort_values('alpha')['rank'].tolist()==vals
audit=json.loads((OUT/'validation/independent_validation.json').read_text());assert audit['status']=='PASS' and audit['full_domain_equals_informative_log_domain']
src=json.loads((OUT/'validation/sources.json').read_text())
for row in src['data']:
    for prefix in ['spectra','calibration']:assert hashlib.sha256(Path(row[prefix+'_source']).read_bytes()).hexdigest()==row[prefix+'_sha256']
for row in src['code']:assert hashlib.sha256(Path(row['path']).read_bytes()).hexdigest()==row['sha256']
(OUT/'validation/main_extracted_text.txt').write_text(main_text)
result=dict(status='PASS',main_pdf_pages=pages(main),atlas_pdf_pages=pages(atlas),figure_pairs=9,atlas_pngs=16,markdown_links_verified=links,rank_settings=16,all_lag_paths=384,branch_diagnostics=768,all_ratio_values=audit['all_ratio_count'],source_hashes_verified=True)
(OUT/'validation/delivery_validation.json').write_text(json.dumps(result,indent=2)+'\n')
files=[p for p in OUT.rglob('*') if p.is_file() and p.name!='manifest_sha256.json']
files += [ROOT/'scripts'/n for n in ['run_loger_ratio_alpha.m','analyze_loger_ratio_alpha.py','report_loger_ratio_alpha.py','verify_loger_ratio_alpha.py','build_report.py','validate_results.py','setup_paths.m']]
(OUT/'validation/manifest_sha256.json').write_text(json.dumps({str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(files)},ensure_ascii=False,indent=2)+'\n')
print(json.dumps(result,indent=2))
