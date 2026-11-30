"""Publication table, timing summary and immutable deliverable checksums."""
from pathlib import Path
import pandas as pd, numpy as np, hashlib,json
from scipy.io import loadmat
root=Path(__file__).resolve().parent;out=root/'results/er_vs_loger_alpha'
S=pd.read_csv(out/'rank_summary.csv',keep_default_na=False)
timing=[]
for kind,expected,draws in [('main',1200,1200),('null',800,800),('cp',100,100),('goe',400,399996),('actual_extra',3600,36000)]:
 files=sorted((out/kind).glob('job_?????.mat'));assert len(files)==expected
 sec=[];fallback=0;maxres=0
 for p in files:
  z=loadmat(p,simplify_cells=True)['result'];sec.append(z['seconds']);assert z['numericalStatus']=='ok'
  if kind=='actual_extra':fallback+=np.sum(z['fallback']);maxres=max(maxres,np.max(z['residual']))
 timing.append(dict(kind=kind,files=expected,draws=draws,summedWorkerSeconds=sum(sec),medianJobSeconds=np.median(sec),fallbacks=int(fallback),maxResidual=float(maxres)))
pd.DataFrame(timing).to_csv(out/'timing_summary.csv',index=False)
# Tables expose all 9 combinations per case and T, as percentages.
lines=['% Automatically generated from MATLAB rank_summary.csv.','% Each cell N=100; no evaluation samples removed.']
for tier in ['historical','goe_refined','refined']:
 x=S[(S.family=='main')&(S.tier==tier)];tiertex=tier.replace('_','\\_')
 lines += ['\\begin{table}[ht]','\\centering',f'\\caption{{Strong-factor recovery (\\%) with calibration tier \\texttt{{{tiertex}}}.}}','\\begin{tabular}{rr'+'r'*9+'}','\\hline','Case & $T$ & \\multicolumn{3}{c}{Log-ER} & \\multicolumn{3}{c}{ER1} & \\multicolumn{3}{c}{ER3} \\\\', ' & & $.05$ & $.005$ & $.001$ & $.05$ & $.005$ & $.001$ & $.05$ & $.005$ & $.001$ \\\\','\\hline']
 for ca in [1,2,3]:
  for T in [160,320,640,1280]:
   row=[str(ca),str(T)]
   for m in ['loger','er1','er3']:
    for a in [.05,.005,.001]:
     z=x[(x.caseId==ca)&(x['T']==T)&(x.method==m)&(x.alpha==a)];assert len(z)==1;row.append(f'{z.iloc[0].correctPct:.0f}')
   lines.append(' & '.join(row)+' \\\\')
 lines+=['\\hline','\\end{tabular}','\\end{table}','']
(out/'rank_comparison.tex').write_text('\n'.join(lines))
files=sorted([*root.glob('*.m'),*root.glob('*.py'),*root.glob('*.c'),*root.glob('*.pdf'),*root.glob('*.md'),*(root/'+erv6').glob('*.m'),*out.glob('*.csv'),*out.glob('*.json'),*out.glob('*.tex')])
manifest={str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
(root/'validation/final_manifest_sha256.json').write_text(json.dumps(manifest,indent=2))
print('Final artifacts:',len(manifest))
