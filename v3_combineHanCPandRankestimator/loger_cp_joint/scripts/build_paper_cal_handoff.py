#!/usr/bin/env python3
"""Package finished MATLAB results for a local manuscript-editing task."""
from pathlib import Path
import shutil,hashlib,json,zipfile
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT.parents[1]
RANK=BASE/'v3_rankestimator/loger_project'
RES=ROOT/'results/uhd_positive_ar_max_v3'
PAPER=RANK/'results/paper_max_v3'
BUNDLE=BASE/'v3_rankestimator/PAPER_UPDATE_TABLE2_FIGURE4_CAL_MAX_V3'
for d in ['assets','latex','data/table2','data/figure4','matlab','matlab/reference','verification','reference']:(BUNDLE/d).mkdir(parents=True,exist_ok=True)
def copy(src,dst):shutil.copy2(src,BUNDLE/dst)
def write(name,text): (BUNDLE/name).write_text(text,encoding='utf-8')
for ext in ['png','pdf','fig']:copy(RES/f'figure4_cal_max_v3.{ext}',f'assets/figure4_cal_max_v3.{ext}')
copy(ROOT/'Plot_Figure4_Cal_Max_V3.m','matlab/Plot_Figure4_Cal_Max_V3.m')
for name in ['table2_max_v3.csv','replicates_max_v3.csv','summary_max_v3.csv','paired_differences_max_v3.csv','rank_transitions_max_v3.csv','frozen_calibration_max_v3.csv','configuration_max_v3.json','seed_manifest_max_v3.csv']:
 copy(PAPER/name,'data/table2/'+name)
for name in ['rank_trials_max_v3.csv','joint_trials_max_v3.csv','fit_summary_max_v3.csv','fit_paired_differences_max_v3.csv']:
 x=pd.read_csv(RES/name);x=x[x.variant=='cal']; x.to_csv(BUNDLE/'data/figure4'/name.replace('_max_v3','_cal_max_v3'),index=False)
for name in ['rank_summary_max_v3.csv','rank_paired_differences_max_v3.csv','rank_transitions_max_v3.csv']:
 x=pd.read_csv(RES/name);x=x[x.scenario_id=='uhd_positive_ar_cal'];x.to_csv(BUNDLE/'data/figure4'/name.replace('_max_v3','_cal_max_v3'),index=False)
f=pd.read_csv(RES/'joint_trials_max_v3.csv');f=f[(f.variant=='cal')&f.rank_aggregation.isin(['oracle','max'])]
f.to_csv(BUNDLE/'data/figure4/figure4_cal_plot_data.csv',index=False)
copy(RES/'configuration_max_v3.json','data/figure4/configuration_max_v3.json')
copy(RES/'seed_manifest_max_v3.csv','data/figure4/seed_manifest_max_v3.csv')
copy(RES/'source_manifest_max_v3.csv','verification/figure4_legacy_source_manifest.csv')
copy(PAPER/'source_manifest_max_v3.csv','verification/table2_legacy_source_manifest.csv')
copy(RANK/'validation/independent_artifact_audit_max_v3.json','verification/independent_artifact_audit_max_v3.json')
copy(RANK/'validation/replay_report_max_v3.json','verification/replay_report_max_v3.json')
copy(RANK/'validation/regeneration_max_v3.csv','verification/rank_regeneration_max_v3.csv')
copy(ROOT/'validation/matlab_joint_selftest.txt','verification/matlab_joint_selftest.txt')
for rep in [3,51]:copy(ROOT/f'validation/refit_rep{rep:04d}_max_v3/refit_comparison_max_v3.csv',f'verification/refit_rep{rep:04d}_max_v3.csv')
copy(ROOT/'validation/figure4_cal_layout_verification.json','verification/figure4_cal_layout_verification.json')
copy(BASE/'v3_rankestimator/main.pdf','reference/manuscript_before_result_insertion.pdf')
copy(RANK/'+loger/ridge_values.m','matlab/reference/ridge_values.m')
copy(RANK/'+loger/aggregate_branches.m','matlab/reference/aggregate_branches.m')
write('README.md',r'''# 论文更新包：Table 2 + Figure 4 cal/max

**当前选定版本：Table 2 和 Figure 4 均使用 actual/cal + terminal max。此包取代此前误选的 INFL 改稿包。**

请让本地 Codex 首先读取 `00_CODEX_HANDOFF_PAPER_UPDATE_ZH.md`，然后在已有论文 LaTeX 工程中实际完成改写与编译。可直接复制 `START_HERE_PROMPT_ZH.txt`。

指定图为 `assets/figure4_cal_max_v3.png`，同时提供对应PDF和FIG。Figure 4正确率97%，HOPE平均signal HS误差6.002。图例已放到图下方，两个条目加宽间距，底部说明小字已删除。

- `assets/`：仅包含指定cal图的PNG、PDF、可编辑MATLAB FIG；论文优先使用PDF。
- `latex/`：新Table 2、Figure 4、实验设定和结果讨论的英文LaTeX片段；min/avgceil比较单列为可选补充。
- `data/`：Table 2与Figure 4的逐次数据、汇总统计、配置、种子。Table 2原始归档含cal/infl两种ridge，主表明确取actual/cal；Figure 4数据全部筛选为cal。
- `matlab/`：独立MATLAB重绘脚本，不需要服务器路径、Han包或Statistics Toolbox；reference子目录提供原公式实现供核对。
- `verification/`：可运行的包内核验脚本、原计算/复算证据、来源hash和本次图形数值不变验证。
- `reference/`：编辑前论文PDF，仅供定位；其中旧Table 2/Figure 4不是新数值来源。本地最新TeX工程是实际编辑基线。
- `SELECTION.json` / `MANIFEST_SHA256.json`：所选配置与包内文件hash。

本包用于将已经完成的实验写入论文，不需要重新仿真。当前包内不含改写后的论文PDF，本地Codex应使用用户最新工程完成该步骤。配置中的原服务器路径仅作来源记录，重绘和插入入口使用相对路径。

''')
write('START_HERE_PROMPT_ZH.txt',r'''请读取解压目录中的 00_CODEX_HANDOFF_PAPER_UPDATE_ZH.md，按其要求把新的 Table 2 和 Figure 4（均为 cal + terminal max）整合到我当前的论文 LaTeX 工程中，并同步修改实验设定、图注、结果讨论和必要交叉引用。请实际修改并编译论文，交付新PDF、改动说明及数值/图表一致性核验。Figure 4使用本包的figure4_cal_max_v3，图例在下方、间距已加宽、没有底部小字。此包取代之前误选的INFL包；保留已经完成的max理论和不受影响的Figure 3。

''')
write('00_CODEX_HANDOFF_PAPER_UPDATE_ZH.md',r'''# 本地 Codex 任务：将新版 Table 2 与 Figure 4 写入论文

## 1. 要完成的工作

用户已授权：读取本地论文工程，替换受影响的 Table 2 和 Figure 4，连贯改写相应实验设定、图注、结果解释与必要的交叉引用，编译并检查新论文PDF。请直接完成修改，不要停在计划、建议或重复要求用户确认这两项替换。依照本地工程适用的 AGENTS.md 与构建说明执行；先保存可审阅的基线/diff，保护用户现有改动。

本包已有正式实验产物，无需重新运行仿真。`reference/manuscript_before_result_insertion.pdf` 是服务器收到的稿件参考，可能不是用户本地最新版本；必须以本地最新TeX源码为编辑基线，不要用参考PDF覆盖最新论文。

**当前指定选择不可混淆：**

|对象|rank聚合|ridge / 数据配置|必须使用的资产|
|---|---|---|---|
|Table 2|terminal max|actual校准、cal ridge；3 cases × 4 sizes × 100|`data/table2/table2_max_v3.csv` 与 `latex/table2_max_v3.tex`|
|Figure 4|terminal max|正AR phi=(.65,.55,.45)、CP lag1、cal ridge；100次|`assets/figure4_cal_max_v3.pdf`（对应用户指定PNG）|

用户已更正此前选图：Figure 4应为cal，不是infl。本包取代之前的INFL改稿包。Table 2和Figure 4均使用cal/max，论文保持统一的calibrated ridge定义。若本地Codex已经按旧INFL包修改过论文，需要撤回仅因误选而加入的infl设定/数值，并用本包更正；用户其他修改须保留。

## 2. 定位现有章节，保持标签一致

参考稿件：Section 3的Simulation小节位于 `sections/sec_application_CP.tex`，Table 2和Figures 3–4在PDF第27–31页附近；实际文件以本地工程为准。

- Table 2 label：`table rank simulation results`。
- Figure 4 label：`fig uhd oracle plugin combined`。
- 原图路径：`pictures/simulation_combine_hanCPandrankestimator/uhd_oracle_plugin_combined_no_infl.png`。
- Figure 3 label：`fig uhd rank sweep signalHS`，固定R=1,…,6误设实验，不依赖自动选秩；保持已有正确图和实验。
- Table 1 (`table rank experiment design`)、Figures 1–2、相变附录、Table E.1、已知秩Han复现图不需要因本次聚合变化改写。
- Definition 3.1、Remark 3.2、Appendix D.4已经迁移为max，保留其数学内容；不要再改回min、改变证明假设或声称新的最优性定理。
- 实证章节不属于本次改稿任务，不填造ERA5结果。

按label定位并替换原对象，不要新增第二个Table 2或第二个Figure 4。图文件建议复制到现有pictures子目录，使用明确的 `figure4_cal_max_v3.pdf` 新名称，明确记录当前图版本。保留原label，避免不必要的编号变化。

## 3. Table 2 数值与正文

表格保留原五列：T、估计r_s均值(SD)、停止lag均值(SD)、正确率、terminal率；每格100次，含所有terminal样本。真值是强成分数：Case 1/2/3分别r_s=3/2/1，结构秩均为3。

新的cal/max在T=160：

|Case|均值(SD)|正确率|低估|高估|terminal|
|---|---|---|---|---|---|
|1|2.79 (0.48)|82%|18%|0%|63%|
|2|1.97 (0.17)|97%|3%|0%|44%|
|3|1.02 (0.14)|98%|0%|2%|6%|

其余行使用所附完整CSV/TeX。Case 2按T=160,320,640,1280的正确率是97%,94%,99%,100%，不是严格单调。T=1280三例均100/100正确，仍有terminal；不把经验100%解释为零错误概率。

替换旧“smaller branch count at H”“All observed errors are underestimates”及旧52%、84%的当前结果解读。停止规则/terminal比例未变：只在最终实际返回位置聚合；H处接受仍是accepted。允许明确保留带“legacy min comparison”说明的旧值作为补充，不能让读者误以为它们是新方法结果。

## 4. Figure 4 使用 cal，并核对实验设定

图数据：dims=(80,160,240)，d=3,072,000，T=320，H=24，n=344；r=r_s=3，phi=(.65,.55,.45)，a=(2.4,2.2,2.0)，sigma²=1；100次独立重复。cPCA/HOPE用lag1、全部344个观测；HOPE tol=1e-6、maxIter=200、Gram floor=.1。rbar=8，pairTol=.10；所有有限未收敛输出保留。

Table 2和Figure 4均使用匹配Gaussian空模型校准的ridge：

\[
c_T^{\mathrm{cal}}=\max\{q_{0.95},\tfrac12T^{-2/3}\}.
\]

q来自999次独立校准样本的全lag、双侧log-score最大值，order statistic index=950。Figure 4中T=320，cCal=0.0359865340235624。本图不乘inflation因子。不要沿用上一INFL包的cInfl=0.0633496304705293、log-log乘数，或“两处ridge不同”的文字；若此前已经加入，需要针对本次图设定修正。原文若使用c_T而不加cal上标，可保留原统一记号并明确其校准定义，不必强行新增记号。

用 `latex/figure4_cal_setting_and_results.tex` 更新相应段落，避免重复定义和重复介绍DGP。已有校准公式通常在Appendix D.6（参考稿Eq.84），请查找真实label引用，不硬编码84。固定95%校准不等于已验证随机ridge一致性所需的所有速率条件，不额外强化理论结论。

图内样式：图例在两面板下方，True rank为蓝、Log-ER max为橙，两项间距明确；底部小字已删除。图注仍说明N=100、有限未收敛结果保留。不要把科学上的样本量和收敛说明一起删除。

## 5. 正确的 cal 数值

- 新max选秩正确97/100，低估3/100，高估0；rank3:97、rank2:3，未出现rank1。terminal为56/100。
- 同样本legacy min为88/100正确；avgceil为97/100，且**cal下avgceil与max逐次完全一致**，实际拟合结果也一致。
- HOPE：max平均signal HS=6.0019091174，中位数3.5922830726，上四分位3.7357436562；oracle平均5.7647322398，中位数3.5922830726，上四分位3.7001421540。
- cPCA：max平均signal HS=14.5424694441，中位数14.1567051897；oracle平均14.4711386256。
- HOPE未达到容差：max 15/100，oracle 16/100；没有数值失败，全部有限输出保留，不能写成全部收敛。
- 可选legacy比较：HOPE min平均7.0107224374→max 6.0019091174；上四分位14.7845409878→3.7357436562。配对原始HS差=-1.0088133201，MCSE=.345062；配对log HS差=-.1203337354，MCSE=.041092。MCSE条件于固定共享校准样本。

此前infl包的96%正确率、58% terminal和6.180的HOPE平均误差不属于本图，不能写入cal结果段落。

主图是100份，不是90份结果筛选子集。箱线图纵轴是每次误差的自然对数；不要把mean(log(error))误写成log(mean(error))。异秩angle error=1，故log angle=0；signal HS对无噪声潜在信号计算，绝对RMSE，不按d或信号范数归一化。

学术行文主段落描述最终max方法及结果，保持紧凑，不把迁移流程、路径、脚本名、版本号、hash塞入正文。min/avgceil比较若无必要可放补充，所附`optional_paired_comparison.tex`供选择；不强制增加无关表图。不要宣称max普遍最优、一定降低每份样本的损失或保证HOPE收敛。

## 6. 文件可信度与可复现性

实验已经由MATLAB完成：完整计数/ratio路径重放、同样本同秩真实拟合缓存复用，另按原seed重新生成31个选秩数据集，以及2个完整张量样本/8个实际拟合，数值核对通过。`verification/`提供证据。原始大张量未逐份保留，不要声称所有原始数据或模型参数都在本包内；源文件hash不是原始数据hash。

本地可先运行 `python3 verification/verify_package.py`（需numpy/pandas）核验文件哈希和表图统计；重绘图可在MATLAB运行：

```matlab
addpath('matlab');
Plot_Figure4_Cal_Max_V3('data/figure4/figure4_cal_plot_data.csv', 'replot');
```

这个脚本可独立重绘，无服务器依赖；已有资产可直接入稿，本地没有MATLAB也不阻碍论文整合。包内完整用户论文TeX未提供，请使用本地工程；若实际缺少源码，精确说明缺失项并完成可执行的片段准备，不假称已经编译。

## 7. 修改后检查与交付

1. 修改完成后对照逐行核验Table 2的12行；检查均值、sample SD、百分比、目标r_s、terminal定义。
2. 确认Figure 4引用本包cal资产，图例下置、没有旧小字；Table 2与Figure 4均使用calibrated ridge，Figure 4正确率97%、平均HOPE HS为6.002；检查旧INFL改稿文字已修正。
3. 重新搜索全文的旧min终端描述、旧结果数字和旧图路径，按上下文更新；仅历史比较允许保留旧数字，不进行盲目全局替换。
4. 使用本地原有构建方法实际编译，检查未定义引用、图表缺失/越界、重复label、异常页码和新增警告；目视检查Table 2及Figure 4所在PDF页面。
5. 交付新main.pdf、实际修改文件列表/可审阅diff，以及简短`PAPER_UPDATE_VERIFICATION_ZH.md`，列出数值检查、使用的资产哈希、编译命令与任何残余警告。

成功条件是论文已实际修改、数值与版本一致、PDF已编译并检查；只复制文件或提供计划不算完成。
''')
t=(PAPER/'table2_max_v3.tex').read_text()
t=t.replace('with terminal maximum aggregation over 100 repetitions','with the calibrated ridge $c_T^{\\mathrm{cal}}$ and terminal maximum aggregation over 100 repetitions')
t=t.replace('\\end{tabular}\n\\end{table}',r'''\end{tabular}

\smallskip
\begin{minipage}{0.97\textwidth}
\footnotesize
All repetitions, including terminal samples, enter the summaries.
Terminal denotes the absence of an accepted lag among $1,\ldots,24$;
acceptance at lag $24$ is recorded as accepted. At termination the larger
branch count at $H=24$ is returned. Each size uses an independent calibration
batch of 999 Gaussian pure-noise samples, shared across cases.
Correct refers to the strong-component count $r_s$, which is 3, 2, and 1
in Cases 1, 2, and 3, respectively.
\end{minipage}
\end{table}''')
write('latex/table2_max_v3.tex',t)
write('latex/table2_results_max_v3.tex',r'''% Final-result prose. Adapt notation and references to the local manuscript.
All summaries in Table~\ref{table rank simulation results} include terminal
samples, for which the estimate is the larger branch count at $H$.
With the calibrated ridge $c_T^{\mathrm{cal}}$, the recovery rates at
$T=160$ are $82\%$, $97\%$, and $98\%$ in Cases 1--3, respectively.
The corresponding mean estimates are $2.79$, $1.97$, and $1.02$, with sample
standard deviations $0.48$, $0.17$, and $0.14$. The errors in Cases 1 and 2
are underestimates, whereas Case 3 has two overestimates at $T=160$.
Recovery is perfect in all four sizes for Case 1 except at $T=160$, and
in Case 3 except at $T=160$. Case 2 has recovery rates $94\%$, $99\%$,
and $100\%$ at $T=320$, $640$, and $1280$, respectively; the finite-sample
recovery rates therefore need not increase monotonically with $T$.

Pairing becomes more frequent across the examined sizes in Cases 1 and 2:
their terminal frequencies decrease from $63\%$ and $44\%$ at $T=160$
to $5\%$ and $2\%$ at $T=1280$. The corresponding mean stopping lags
fall from $20.20$ and $17.20$ to $11.47$ and $10.70$. Terminal status
need not imply an incorrect estimate: all terminal estimates at $T=1280$
are correct. Empirical perfect recovery in 100 repetitions does not
establish zero error probability or verify the additional rate conditions
required for consistency.
''')
write('latex/figure4_cal_max_v3.tex',r'''% Copy the supplied cal asset into this manuscript path, or adapt the path.
\begin{figure}[tbp]
\centering
\includegraphics[width=\textwidth]{pictures/simulation_combine_hanCPandrankestimator/figure4_cal_max_v3.pdf}
\caption{Boxplots of logarithmic estimation losses over all 100 replications
for the three-mode CP factor sequence described in the text. The left and
right panels show $\log\operatorname{error}_{\mathrm{angle}}$ and
$\log\operatorname{error}_{HS}$ for cPCA and HOPE. Blue denotes fitting
with the true rank, and orange denotes fitting with the rank selected by
the Log-ER estimator using the calibrated ridge $c_T^{\mathrm{cal}}$ and
maximum terminal aggregation. The angle error equals one when the fitted
and true ranks differ. The signal HS error is the root mean squared
reconstruction error of the latent signal over the $n=344$ observed time
points. Boxes span the interquartile range; whiskers extend to the most
extreme observations within 1.5 interquartile ranges. All finite outputs
are retained, including those reaching the 200-iteration limit.}
\label{fig uhd oracle plugin combined}
\end{figure}

''')
write('latex/figure4_cal_setting_and_results.tex',r'''% Integrate with existing setup and notation; avoid duplicate definitions.
For the rank-selected fits in Figure~\ref{fig uhd oracle plugin combined},
we use maximum terminal aggregation with the calibrated ridge
\[
c_T^{\mathrm{cal}}=\max\{q_{0.95},\tfrac12 T^{-2/3}\},
\]
where $q_{0.95}$ is the calibrated quantile of the maximum log-score over
both spectral branches and all scanned lags, computed from $B=999$
matching Gaussian pure-noise replications. This is the same calibration
rule used in Table~\ref{table rank simulation results}; at $T=320$,
$c_T^{\mathrm{cal}}\approx0.035987$.
The dimensions, factor strengths, positive autoregressive coefficients,
and observations are those of the three-mode experiment described above.
The rank estimator uses $H=24$, $\bar r=8$, and pairing tolerance $0.10$.
The cPCA and HOPE fits use lag one and all $n=344$ observations. HOPE is
initialized by cPCA and uses tolerance $10^{-6}$, at most 200 iterations,
and a Gram eigenvalue floor of $0.1$. Finite outputs at the iteration
limit are retained.

The selected rank equals the true rank in 97 of the 100 replications.
The remaining three estimates are ranks of two; no rank is overestimated.
The scan has terminal status in 56 replications, which need not correspond
to rank errors. The rank-selected cPCA and HOPE fits have mean signal HS
losses of $14.542$ and $6.002$, respectively, compared with $14.471$ and
$5.765$ when fitting with the true rank. For HOPE, the median signal loss
is $3.592$ under both rank policies, and the upper quartiles are $3.736$
and $3.700$ under the selected and true ranks, respectively. These central
summaries are close, although larger errors remain in the tails. HOPE
reaches the iteration limit in 15 rank-selected fits and 16 true-rank fits.
The displayed losses therefore describe the retained finite-iteration
estimators and do not imply that all fits have converged.

''')
write('latex/optional_paired_comparison.tex',r'''% Optional supplementary comparison; all values below use cal.
On the same samples, replacing minimum terminal aggregation by maximum
aggregation increases the recovery rate from $88\%$ to $97\%$ with
$c_T^{\mathrm{cal}}$. The mean HOPE signal HS loss decreases from
$7.011$ to $6.002$, while its upper quartile decreases from $14.785$ to
$3.736$. The paired mean difference in raw signal HS loss is $-1.009$
with Monte Carlo standard error $0.345$; the paired mean difference in
log loss is $-0.120$ with Monte Carlo standard error $0.041$.
These uncertainties condition on the shared calibration sample.
Ceiling-average and maximum aggregation select identical ranks in every
replication of this calibrated experiment and consequently have identical
fitted losses. The comparisons support reduced under-selection in this
design but do not establish uniform dominance across models or losses.

''')
write('verification/verify_package.py',r'''#!/usr/bin/env python3
"""Check packaging integrity and the selected Table 2/Figure 4 numerical data."""
from pathlib import Path
import hashlib,json
import pandas as pd
import numpy as np
root=Path(__file__).resolve().parents[1]
manifest=json.loads((root/'MANIFEST_SHA256.json').read_text())
for file,digest in manifest.items():
 assert hashlib.sha256((root/file).read_bytes()).hexdigest()==digest,file
T=pd.read_csv(root/'data/table2/table2_max_v3.csv')
R=pd.read_csv(root/'data/table2/replicates_max_v3.csv');R=R[(R.calibration=='actual')&(R.variant=='cal')]
assert len(T)==12 and len(R)==1200
for _,q in T.iterrows():
 x=R[(R.caseName.str.startswith(f'P{int(q["case"])}_'))&(R['T']==q['T'])]
 assert len(x)==100
 for key,value in {'mean_rank':x.rank_max.mean(),'sd_rank':x.rank_max.std(ddof=1),
   'mean_stop_lag':x.stop_lag.mean(),'sd_stop_lag':x.stop_lag.std(ddof=1),
   'correct_pct':100*(x.rank_max==x.rank_target).mean(),
   'terminal_pct':100*(x.status=='terminal').mean()}.items():
  assert np.isclose(q[key],value,rtol=1e-12,atol=1e-12),(key,q['case'],q['T'])
F=pd.read_csv(root/'data/figure4/figure4_cal_plot_data.csv')
R=pd.read_csv(root/'data/figure4/rank_trials_cal_max_v3.csv')
S=pd.read_csv(root/'data/figure4/fit_summary_cal_max_v3.csv')
assert len(F)==400 and len(R)==100 and (F.variant=='cal').all() and (R.variant=='cal').all()
assert R.rank_max.value_counts().to_dict()=={3:97,2:3}
assert (R.status=='terminal').sum()==56
assert np.isclose(R.cT.iloc[0],0.0359865340235624,rtol=1e-12)
assert (R.rank_avgceil==R.rank_max).all()
assert (R.rank_min==R.rank_target).sum()==88
assert not list((root/'assets').glob('*infl*'))
for file in (root/'latex').glob('*.tex'):
 assert 'infl' not in file.read_text().lower(),file
q=S[(S.algorithm=='hope')&(S.rank_aggregation=='max')&(S.metric=='signalHS')].iloc[0]
assert np.isclose(q.mean_error,6.00190911737344,rtol=1e-12)
for (algorithm,policy),x in F.groupby(['algorithm','rank_aggregation']):
 assert sorted(x.rep)==list(range(1,101))
 assert (x.rank_requested==x.rank_used).all()
 if policy=='max':
  a=x.merge(R[['replicate_id','rank_max']],left_on='rep',right_on='replicate_id',validate='one_to_one')
  assert (a.fitRank==a.rank_max).all()
 for metric in ['angle','signalHS']:
  q=S[(S.algorithm==algorithm)&(S.rank_aggregation==policy)&(S.metric==metric)].iloc[0]
  assert np.isclose(x[metric].mean(),q.mean_error,rtol=1e-12)
  assert np.isclose(x[metric].quantile(.75),q.q75,rtol=1e-12)
  assert np.isclose(np.log(np.maximum(x[metric],1e-12)).mean(),q.mean_log_error,rtol=1e-12)
 assert (x.status=='failed').sum()==0
 expected_nonconverged=(15 if policy=='max' else 16) if algorithm=='hope' else 0
 assert (x.status=='nonconverged').sum()==expected_nonconverged
print(json.dumps({'passed':True,'files_verified':len(manifest),'table2':'actual/cal + max; 12 cells, 100 each',
 'figure4':'positive AR cal + max; all 100 replications in each box','rank_accuracy':0.97,
 'legend':'bottom, spaced; no bottom footnote','source':'completed MATLAB outputs'},indent=2))
''')
# Always include the precise current-selected statistics in a machine-readable index.
write('SELECTION.json',json.dumps({'table2':{'aggregation':'max','ridge':'cal','calibration':'actual','N_per_cell':100,'cells':12},'figure4':{'aggregation':'max','ridge':'cal','profile':'uhd_positive_ar','N':100,'asset':'assets/figure4_cal_max_v3.pdf','png':'assets/figure4_cal_max_v3.png','rank_accuracy':.97,'hope_signalHS_mean':6.00190911737344,'hope_nonconverged':15,'legend_position':'below','bottom_note':False}},ensure_ascii=False,indent=2))
manifest={str(p.relative_to(BUNDLE)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(BUNDLE.rglob('*')) if p.is_file() and p.name!='MANIFEST_SHA256.json'}
write('MANIFEST_SHA256.json',json.dumps(manifest,indent=2))
archive=BUNDLE.with_suffix('.zip')
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED,compresslevel=9) as z:
 for p in sorted(BUNDLE.rglob('*')):
  if p.is_file():z.write(p,Path(BUNDLE.name)/p.relative_to(BUNDLE))
with zipfile.ZipFile(archive) as z:assert z.testzip() is None
print(archive);print(f'{len(manifest)+1} files; {archive.stat().st_size:,} bytes')
