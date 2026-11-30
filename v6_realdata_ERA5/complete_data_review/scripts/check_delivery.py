"""Check report links/content, hash sources, and package the portable review."""
from pathlib import Path
from datetime import datetime,timezone
import json,hashlib,re,subprocess,zipfile
import numpy as np
import pandas as pd
from PIL import Image
ROOT=Path(__file__).resolve().parents[1]
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(8<<20),b''):h.update(b)
 return h.hexdigest()
def main():
 checks={k:json.loads((ROOT/f'check/{k}.json').read_text()) for k in ['data','independent','representation','atlas','train_test','percentages']};assert all(v['status']=='PASS' for v in checks.values())
 for rel,value in checks['percentages']['sources'].items():assert sha(ROOT/rel)==value
 links=[];books={};ranks=pd.read_csv(ROOT/'tables/rank.csv');fore=pd.read_csv(ROOT/'tables/forecast_24h.csv')
 assert len(fore[fore.selector!='baseline'])==32
 for stem in ['master','advice']:
  pdf=ROOT/f'{stem}.pdf';md=ROOT/f'{stem}.md';info=subprocess.check_output(['pdfinfo',str(pdf)],text=True);pages=int(re.search(r'Pages:\s+(\d+)',info).group(1));expected=len(re.findall(r'^## ',md.read_text(),re.M))-1;assert pages==expected,(stem,pages,expected)
  subprocess.run(['pdftotext','-layout',str(pdf),str(ROOT/f'check/{stem}.txt')],check=True);text=(ROOT/f'check/{stem}.txt').read_text();assert not any(x in text for x in ['Traceback','dtype:','NaN','nan','None'])
  assert all(len(v.strip())>50 for v in text.split('\f')[:pages]);books[stem]=dict(pages=pages,pdf_sha256=sha(pdf),markdown_sha256=sha(md))
  for target in re.findall(r'\]\(([^)]+)\)',md.read_text()):
   assert (ROOT/target).exists(),target;links.append(target)
  for row in fore[fore.selector=='ER3'].itertuples():assert f'{row.weighted_RMSE_K:.3f}' in md.read_text(),(stem,row.season,row.algorithm)
 figs=list((ROOT/'figs').glob('*.png'))
 for fig in figs:
  with Image.open(fig) as im:im.verify()
  assert fig.with_suffix('.pdf').exists()
 sources={};protocol=json.loads((ROOT/'protocol.json').read_text())
 for season in ['MAM','JJA','SON','DJF']:
  meta=json.loads((ROOT/f'cache/{season}/metadata.json').read_text());p=Path(meta['binary_path']);value=sha(p);assert value==meta['raw_sha256'];sources[str(p)]=value
  for phase in ['fullseason','early','late','development','final']:
   for name in ['model.mat','complete.json']:
    f=(ROOT/f'results/{season}/{phase}/{name}').resolve();sources[str(f)]=sha(f)
  for f in (ROOT/f'results/{season}').glob('*.npz'):sources[str(f)]=sha(f)
 for f in (ROOT/'scripts').glob('*'):
  if f.is_file():sources[str(f)]=sha(f)
 for T in [2136,2160,2184]:
  f=ROOT.parent/f'calibration/T{T}/pool.mat';sources[str(f)]=sha(f)
 for season in ['JJA','SON','DJF']:
  f=ROOT.parent/f'loger_ratio_alpha/calibration/{season}_pool.mat';sources[str(f)]=sha(f)
 project=ROOT.parent.parent
 deps=['v4_realdata_ERA5/+eastasia/config.m','v4_realdata_ERA5/+eastasia/design.m','v4_realdata_ERA5/+eastasia/build_gh.m','v4_realdata_ERA5/+eastasia/pairs.m','v4_realdata_ERA5/+eastasia/cpca.m','v4_realdata_ERA5/dependencies/+cpfm/basis.m','v4_realdata_ERA5/dependencies/+cpfm/leading_eigen.m','v4_realdata_ERA5/dependencies/+loger/scan_spectra.m','v4_realdata_ERA5/dependencies/+loger/count_branch.m','v6_rankestimator/scan_method.m','v6_rankestimator/er_branch.m','v6_rankestimator/loger_branch_v6.m','v6_rankestimator/+erv6/goe_pool.m','v6_rankestimator/goe_top2_mex.mexa64']
 for rel in deps:
  f=project/rel;sources[str(f)]=sha(f)
 inventory=pd.read_csv(ROOT/'tables/data_inventory.csv')
 for row in inventory.itertuples():
  f=project/'v4_realdata_ERA5/data/processed'/row.file
  assert row.sha256==json.loads(f.with_suffix('.audit.json').read_text())['output_sha256']
  sources[str(f)]=row.sha256
 for name in ['window_24h.csv','validation_selected_windows.csv','spring_history.csv']:
  original=ROOT.parent/f'full_spring_backtest/tables/{name}';assert sha(original)==sha(ROOT/f'tables/{name}');sources[str(original)]=sha(original)
 (ROOT/'check/sources.json').write_text(json.dumps(sources,indent=2)+'\n')
 visualfile=ROOT/'check/visual_review.json';visual=json.loads(visualfile.read_text()) if visualfile.exists() else {'status':'PENDING'}
 passed=visual.get('status')=='PASS' and all(visual.get('pdf_sha256',{}).get(k)==b['pdf_sha256'] for k,b in books.items())
 delivery=dict(status='PASS' if passed else 'NUMERIC_AND_FILES_PASS_VISUAL_PENDING',books=books,figures=len(figs),verified_links=len(links),source_files=len(sources),forecast_models=32,window_models=40,visual_review=visual)
 (ROOT/'check/delivery.json').write_text(json.dumps(delivery,ensure_ascii=False,indent=2)+'\n')
 (ROOT/'TASK_STATUS.json').write_text(json.dumps(dict(status='COMPLETE' if passed else 'VISUAL_REVIEW_PENDING',updated_utc=datetime.now(timezone.utc).isoformat(),books=books,figures=len(figs)),ensure_ascii=False,indent=2)+'\n')
 paths=[ROOT/'master.pdf',ROOT/'master.md',ROOT/'advice.pdf',ROOT/'advice.md',ROOT/'README.md',ROOT/'protocol.json',ROOT/'train_test_protocol.json',ROOT/'TASK_STATUS.json']
 for folder in ['figs','tables','check','scripts']:
  paths.extend(p for p in (ROOT/folder).rglob('*') if p.is_file() and '__pycache__' not in p.parts and 'render' not in p.parts and not p.name.startswith('contact_') and p.name!='manifest.json')
 manifest={str(p.relative_to(ROOT)):sha(p) for p in sorted(paths)};(ROOT/'check/manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n')
 package=ROOT/'era5_complete_review.zip'
 with zipfile.ZipFile(package,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
  for p in paths+[ROOT/'check/manifest.json']:z.write(p,Path('era5_complete_review')/p.relative_to(ROOT))
 with zipfile.ZipFile(package) as z:
  assert z.testzip() is None
  for rel,hashvalue in manifest.items():assert hashlib.sha256(z.read('era5_complete_review/'+rel)).hexdigest()==hashvalue
 print(json.dumps(delivery,ensure_ascii=False));print('PACKAGE',package,package.stat().st_size)
if __name__=='__main__':main()
