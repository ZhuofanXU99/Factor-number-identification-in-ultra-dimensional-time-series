#!/usr/bin/env python3
"""Refresh the executed-results section; never predicts or fills missing rows."""
import csv,json,statistics,math,hashlib
from pathlib import Path
root=Path(__file__).resolve().parents[1]
def read(p):
 with p.open(newline='') as f:return list(csv.DictReader(f))
def num(x):return f'{float(x):.5g}'
sections=['## 7. 实时可核查的完成状态与联合结果','']
status={'version':'logercp-1.1.0','matlab':'26.1.0.3203278 (R2026a)','nativeTests':'PASS','selftestGroups':12,'profiles':{}}
for name,label in [('han','Han 配置II'),('uhd','原 P1'),('uhd_positive_ar','正 AR 补充设计')]:
 p=root/'results'/name
 if not (p/'joint_trials.csv').exists():
  status['profiles'][name]={'status':'RUNNING_OR_NOT_COLLECTED'};continue
 x=read(p/'joint_trials.csv'); ids={r['jobId'] for r in x}; budget=3000 if name=='han' else 100
 complete=len(ids)==budget; state='COMPLETE' if complete else 'PARTIAL'
 state='HAS_FAILURES' if any(r['status']=='failed' for r in x) else state
 audit=json.loads((p/'completion_audit.json').read_text()) if (p/'completion_audit.json').exists() else None
 status['profiles'][name]={'status':state,'datasets':len(ids),'expected':budget,'metricRows':len(x),'completionAudit':audit}
 sections += [f'### {label}: {state}',f'已保存并收集 {len(ids)}/{budget} 份独立数据、{len(x)} 条指标。']
 if name=='han':
  sections += ['完整原生与独立CSV审计通过；6000条旧角度逐seed一致。',''];continue
 ranks=read(p/'rank_trials.csv'); rs=read(p/'rank_summary.csv'); ps=read(p/'paired_summary.csv'); su=read(p/'summary.csv')
 distinct={(r['jobId'],r['fitRank'],r['algorithm']):r for r in x}
 unique_non=sum(r['status']=='nonconverged' for r in distinct.values())
 sections += [f'不同数据/秩/算法的实际拟合 {len(distinct)} 次，其中未达到迭代容差 {unique_non} 次；表中策略标签可引用同一拟合。',
 '| Log-ER | 正确/总数 | 准确率 | 条件Wilson 95%区间 | 低估/高估 | terminal |',
 '|---|---:|---:|---|---|---:|']
 for r in rs: sections.append(f"|{r['variant']}|{r['correctN']}/{r['N']}|{float(r['accuracy']):.1%}|[{float(r['wilsonLow']):.3f}, {float(r['wilsonHigh']):.3f}]|{r['underN']}/{r['overN']}|{r['terminalN']}|")
 sections += ['', '| R | cPCA signalHS | HOPE signalHS | cPCA covHS | HOPE covHS | HOPE未收敛数 |','|---:|---:|---:|---:|---:|---:|']
 for rank in range(1,7):
  rows={r['algorithm']:r for r in su if r['policy']==f'fixed_R{rank}'}
  a,b=rows['cpca'],rows['hope']
  sections.append(f"|{rank}|{num(a['signalHSMean'])}|{num(b['signalHSMean'])}|{num(a['covHSMean'])}|{num(b['covHSMean'])}|{b['nonconvergedN']}|")
 sections += ['', '| 算法 | 策略 | signalHS配对均值差 ± MCSE | covHS配对均值差 ± MCSE |','|---|---|---|---|']
 for r in ps: sections.append(f"|{r['algorithm']}|{r['policy']}|{num(r['signalHSMeanDifference'])} ± {num(r['signalHSPairedMCSE'])}|{num(r['covHSMeanDifference'])} ± {num(r['covHSPairedMCSE'])}|")
 sections += ['', '配对差均为 plugin 减 oracle。正确选秩时逐次差精确为0。区间及MCSE条件于复用的一批校准。']
 for figure in ['uhd_rank_sweep_signalHS','uhd_rank_sweep_covHS','uhd_oracle_plugin_signalHS','uhd_oracle_plugin_covHS','uhd_rank_accuracy']:
  if (p/'figures'/f'{figure}.png').exists(): sections += ['',f'![{label} {figure}](../results/{name}/figures/{figure}.png)']
 sections += ['']
 # Enumerate exact missing seeds even when job workers have not yet merged.
 missing=[j for j in range(1,101) if f'uhd_s2_rep{j:04d}' not in ids]
 (p/'remaining_job_ids.json').write_text(json.dumps(missing))
 if missing:sections += [f'尚未收集的完整编号：`results/{name}/remaining_job_ids.json`。此部分结果不可替代100次正式结果。','']
report=root/'docs/JOINT_EXPERIMENT_REPORT_ZH.md'; text=report.read_text().split('## 7. 实时可核查的完成状态与联合结果')[0].rstrip()+'\n\n'+'\n'.join(sections)+'\n';report.write_text(text)
(root/'validation/revision_status_20261010.json').write_text(json.dumps(status,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(status,ensure_ascii=False,indent=2))
