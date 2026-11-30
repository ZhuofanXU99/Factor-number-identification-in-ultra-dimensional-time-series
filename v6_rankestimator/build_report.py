"""Tables/figures and Chinese PDF. Numerical simulation and selection are MATLAB."""
from pathlib import Path
import json, math, html, re
import numpy as np, pandas as pd
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4, landscape
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, PageBreak, Image
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from scipy.stats import beta
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def read_csv(path):
 return pd.read_csv(path,keep_default_na=False,na_values=['NaN','nan'])
root=Path(__file__).resolve().parent;out=root/'results'/'er_vs_loger_alpha';fig=out/'figures';fig.mkdir(exist_ok=True)
S=read_csv(out/'rank_summary.csv').rename(columns={'xCase':'caseId'});R=read_csv(out/'replicate_results.csv').rename(columns={'case':'caseId'});C=read_csv(out/'reconstruction_summary.csv');CR=read_csv(out/'reconstruction_replicates.csv');K=read_csv(out/'calibration_summary.csv');N=read_csv(out/'null_validation.csv');P=read_csv(out/'paired_comparison.csv');Q=read_csv(out/'quantile_uncertainty.csv');O=read_csv(out/'overall_summary.csv');A=read_csv(out/'alpha_final_rank_diagnostics.csv');CP=read_csv(out/'reconstruction_paired.csv')
tiers=[t for t in ['historical','goe_refined','refined'] if t in set(S.tier)];primary=tiers[-1]
labels={'historical':'历史批量：B=999，m=500','goe_refined':'仅 GOE 扩充：B=999，m=99,999','refined':'扩充校准：B=9,999，m=99,999'}
ml={'loger':'Log-ER','er1':'ER1','er3':'ER3','oracle':'Oracle'};alphas=[.05,.005,.001];methods=['loger','er1','er3'];Ts=[160,320,640,1280]
font='/usr/share/fonts/truetype/droid/DroidSansFallbackFull.ttf';pdfmetrics.registerFont(TTFont('CN',font));pdfmetrics.registerFont(TTFont('Latin','/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'))
ps=ParagraphStyle('body',fontName='CN',fontSize=10,leading=16,spaceAfter=7,wordWrap='CJK')
small=ParagraphStyle('small',parent=ps,fontSize=8,leading=12,spaceAfter=5)
title=ParagraphStyle('title',parent=ps,fontSize=19,leading=27,spaceAfter=14,textColor=colors.HexColor('#173b58'))
sub=ParagraphStyle('sub',parent=ps,fontSize=13,leading=19,spaceAfter=8,textColor=colors.HexColor('#173b58'))
W,H=landscape(A4);CW=W-64;story=[];toc=[]
def p(t,style=ps):
 parts=re.split(r'([^\u2e80-\uffff]+)',str(t));ss=[]
 for segment in parts:
  text=html.escape(segment).replace('\n','<br/>')
  ss.append('<font name="Latin">'+text+'</font>' if segment and ord(segment[0])<0x2e80 else text)
 return Paragraph(''.join(ss),style)
def para(t,style=ps):story.append(p(t,style))
def page(t):
 if story:story.append(PageBreak())
 para(t,title);toc.append(t)
def fmt(v,n=2):return '-' if pd.isna(v) else f'{v:.{n}f}'
def ai(v):return f'{v:g}'
def tbl(headers,rows,widths=None,size=8,pad=3):
 if widths is None:widths=[CW/len(headers)]*len(headers)
 else:widths=[CW*x/sum(widths) for x in widths]
 cs=ParagraphStyle('cell',fontName='CN',fontSize=size,leading=size+2,alignment=1,wordWrap='CJK')
 data=[[p(x,cs) for x in headers]]+[[p(v,cs) for v in row] for row in rows]
 t=Table(data,colWidths=widths,repeatRows=1,hAlign='CENTER')
 t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#dfebf3')),('TEXTCOLOR',(0,0),(-1,0),colors.HexColor('#173b58')),('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.white,colors.HexColor('#f5f8fa')]),('LINEBELOW',(0,0),(-1,0),.6,colors.HexColor('#65829a')),('LINEBELOW',(0,-1),(-1,-1),.6,colors.HexColor('#65829a')),('VALIGN',(0,0),(-1,-1),'MIDDLE'),('TOPPADDING',(0,0),(-1,-1),pad),('BOTTOMPADDING',(0,0),(-1,-1),pad)]))
 story.append(t);story.append(Spacer(1,9))
def one(frame,**kw):
 x=frame
 for k,v in kw.items():x=x[x[k]==v]
 assert len(x)==1,(kw,len(x));return x.iloc[0]
def rank(tier,case,T,m,a):return one(S,family='main',tier=tier,caseId=case,T=T,method=m,alpha=a)
def saveplot(name):
 plt.savefig(fig/(name+'.png'),dpi=180,bbox_inches='tight');plt.savefig(fig/(name+'.pdf'),bbox_inches='tight');plt.close()
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False})
colorsm={'loger':'#126d9e','er1':'#bd553c','er3':'#309273'}
f,axs=plt.subplots(1,3,figsize=(11.4,3.2),sharey=True)
for case,ax in enumerate(axs,1):
 for m in methods:
  for a,ls in zip(alphas,['-','--',':']):
   vals=[rank(primary,case,T,m,a).correctPct for T in Ts];ax.plot(Ts,vals,marker='o',ms=3,color=colorsm[m],ls=ls,label=f'{ml[m]} a={a:g}')
 ax.set_title(f'Case {case}, target={4-case}');ax.set_xticks(Ts);ax.set_xlabel('T');ax.grid(alpha=.2);ax.set_ylim(0,104)
axs[0].set_ylabel('Correct (%)');axs[-1].legend(fontsize=6,loc='lower right',ncol=1);f.tight_layout();saveplot('rank_accuracy_by_T')
f,axs=plt.subplots(1,3,figsize=(11.4,2.8))
for ax,col,lab in zip(axs,['c','xi','epsilon'],['Log-ER ridge c','ER threshold xi','ER epsilon=1-xi']):
 for T in Ts:
  x=K[(K.tier==primary)&(K['T']==T)].sort_values('alpha');ax.plot(x.alpha,x[col],'-o',ms=3,label=f'T={T}')
 ax.set_xscale('log');ax.set_xlabel('alpha');ax.set_title(lab);ax.grid(alpha=.2)
axs[0].legend(fontsize=7);f.tight_layout();saveplot('threshold_vs_alpha')
x=CR[(CR.tier==primary)&(CR.algorithm=='hope')];vals=[];tick=[]
for m in ['oracle']+methods:
 for a in ([None] if m=='oracle' else alphas):
  z=x[x.method==m];z=z if a is None else z[z.alpha==a];vals.append(z.logSignalHS);tick.append(ml[m] if a is None else f'{ml[m]}\n{a:g}')
f,ax=plt.subplots(figsize=(11.4,2.9));ax.boxplot(vals,tick_labels=tick,showfliers=True,flierprops={'markersize':2});ax.set_ylabel('log(signal HS)');ax.grid(axis='y',alpha=.2);f.tight_layout();saveplot('reconstruction_boxplots')
# Page 1: concrete coverage and outcome.
page('Log-ER、ER1、ER3：配对仿真与 alpha 敏感度')
para('v6_rankestimator  |  2026-10-30  |  MATLAB R2026a',sub)
if primary!='refined':para('内部预览：T=1280 的实际噪声扩充仍在运行，当前显示已完成校准层。最终交付要求三个层次完整。')
para('主实验使用原论文的 1200 份数据：3 个 case × 4 个尺寸 × 100 次重复。每份样本的九个方法/alpha 组合共用全部 24 个 lag 的谱；另外完成 800 份独立纯噪声检验及正 AR 配置的 100 份选择后重构。旧论文、旧代码及旧结果均保留。')
rows=[]
for m in methods:
 vals=[]
 for a in alphas:
  z=one(O,tier=primary,method=m,alpha=a);vals.append(f'{z.correctPct:.2f} / {z.underPct:.2f} / {z.overPct:.2f}')
 rows.append([ml[m]]+vals)
tbl(['方法','alpha=0.05','alpha=0.005','alpha=0.001'],rows,[1,2.6,2.6,2.6],10,6)
para('上表为 '+labels[primary]+' 下跨 12 个设计格的描述性平均；每格权重相同。单元格依次为“正确 / 低估 / 高估 (%)”。完整分格结果及配对区间在后页，不能把这个平均当作所有模型的普适排序。',small)
para('主要观察：ER1 在多强因子配置中存在提前停在信号内部近一比值的风险；ER3 减少了这一类低估，但较大的 alpha 也会带来高估。Log-ER 的三个 alpha 在多数大样本格上接近，T=160 的 Case 1 对增大的 ridge 更敏感。上述判断来自本次数据，不是 ER 或 Log-ER 的一般一致性结论。')
para('阅读索引：设计与定义 → 校准阈值 → 三层准确率总表 → 低估/高估明细 → 扫描与界限 → 配对比较 → 正 AR 重构 → 纯噪声检验 → 校准不确定性 → 验证与复现。',small)
# Design
page('1. 设计、定义与来源核对')
tbl(['尺寸','(d1,d2,d3)','d','T','n=T+24'],[[i+1,str(dim),f'{np.prod(dim):,}',T,T+24] for i,(dim,T) in enumerate(zip([(40,80,120),(80,160,240),(160,320,480),(320,640,960)],Ts))],[.7,2.2,1.8,1,1],9)
avec=np.array([[2.4,2.2,2],[2.4,2.2,.76],[2.4,.76,.62]]);betas=np.sqrt(np.sqrt(2)*avec)
tbl(['case','a=beta²/sqrt(2)','beta（实际代码）','phi','强因子目标'],[[i+1,'('+', '.join(f'{a:g}' for a in avec[i])+')',', '.join(f'{b:.9f}' for b in betas[i]),ph,3-i] for i,ph in enumerate(['(.65,-.35,.20)','(.65,-.35,-.88)','(.65,-.88,.45)'])],[.6,1.7,3,2,1],8)
para('结构秩为 3，噪声方差为 1；w_i=beta_i(d/T)^(1/4)。因子初始化服从 N(0,1)，随后为单位平稳方差 AR(1)，不作样本标准化或观测去均值。强因子目标为 beta_i² > sqrt(2) 的分量数。使用原代码的完整强度，未采用论文表中两位小数的 beta。',small)
para('Log-ER：L_j=log(max(1,x_j/2))；L_1≤c 时为 0，否则取 (L_(j+1)+c)/(L_j+c) 的最早最小索引。ER：theta_j=x_(j+1)/x_j；候选 k=0,...,8 在 theta_(k+1),...,theta_(k+K)>xi 时确认，K=1 或 3；无平台返回 8 并另记状态。',small)
para('双侧分别取最大特征值序列及负的最小特征值序列，每侧 12 个。两侧计数相等时比较前 r 个幅度，容差 0.10；首次配对通过即接受，否则在 H=24 取两侧最大值。ER 不借用 Log-ER 零秩 gate。',small)
para('来源：当前 main.pdf §3.1、§3.4、附录 D.6；v3 +loger 源码与 v2 原始逐次记录；正 AR 的 +logercp 与 Han +cpfm 源码。每份主样本和重构样本均核对原 Log-ER 路径。详见 implementation_audit.md。',small)
# Calibration
page('2. 校准：同一池内改变 alpha')
tbl(['层次','实际噪声 B','GOE m','用途'],[['historical',999,500,'保留原批量 Log-ER；新建历史批量 ER'],['goe_refined',999,99999,'只改变 ER 的校准精度'],['refined',9999,99999,'同时提高实际噪声校准精度']],[1.5,1,1,4],9)
rows=[]
for tier in ['historical',primary]:
 if tier==primary and primary=='historical':continue
 for T in Ts:
  for a in alphas:
   z=one(K,tier=tier,T=T,alpha=a);rows.append([tier,T,ai(a),int(z.logOrderIndex),int(z.erOrderIndex),f'{z.c:.8f}',f'{z.xi:.8f}',f'{z.epsilon:.8f}'])
tbl(['层','T','alpha','Log次序 k','ER次序 j','c_T','xi','epsilon'],rows,[1.3,.6,.65,.8,.8,1.25,1.25,1.25],7.5,2)
para('Log：k=(B+1)-floor((B+1)alpha)，c=max(T^(-2/3)/2,M_(k))。M 是同一实际时间 Gram 下双侧、24 lag 最大 log-score。ER：j=ceil(m alpha)，xi=eta_(j)，eta=lambda_2/lambda_1；精确 GOE 三对角模型，不插值。所有已用阈值均高于 Log-ER 下限。',small)
# Accuracy matrix 3 tiers on own pages
for tier in tiers:
 page('3. 正确率全表 | '+labels[tier]);rows=[]
 for ca in [1,2,3]:
  for T in Ts:rows.append([f'{ca} (r={4-ca})',T]+[f'{rank(tier,ca,T,m,a).correctPct:.0f}' for m in methods for a in alphas])
 tbl(['case','T']+[f'{ml[m]}\n{a:g}' for m in methods for a in alphas],rows,[1,.7]+[1]*9,8.5,3)
 para('每格 N=100，因此 1 个百分点就是 1 份样本。列内 alpha 从 0.05 下降至 0.001；三种方法使用相同数据。原 Log-ER alpha=.05 的 12 个正确率精确复原：Case 1 为 82/100/100/100，Case 2 为 97/94/99/100，Case 3 为 98/100/100/100。',small)
 if tier==primary:story.append(Image(str(fig/'rank_accuracy_by_T.png'),width=CW,height=175))
# Main detail and stopping tables per case, refined/hist
for tier in ['historical',primary]:
 for ca in [1,2,3]:
  page(f'4. 误差分解 | {labels[tier]} | Case {ca}, r_s={4-ca}');rows=[]
  for T in Ts:
   for m in methods:
    for a in alphas:
     z=rank(tier,ca,T,m,a);rows.append([T,ml[m],ai(a),f'{z.correctPct:.0f}',f'{z.underPct:.0f}',f'{z.overPct:.0f}',f'{z.meanRank:.2f} ({z.sdRank:.2f})',f'{z.meanStopLag:.2f}',f'{z.terminalPct:.0f}',f'[{z.lowerDetMean:.2f},{z.upperDetMean:.2f}]'])
  tbl(['T','方法','alpha','正确%','低估%','高估%','秩均值(SD)','停止lag','terminal%','可检测界限均值'],rows,[.6,.8,.65,.7,.7,.7,1.2,.8,.9,1.4],7.2,1)
  para('全部 24 lag 代入：L=max{max_h max(r+,r-), max_h(r++r-)-min_h(r++r-)}，U=max_h(r++r-)。端点未裁剪到结构秩 3；ER 的端点属于相同公式的实证比较。全部 terminal 样本留在分母。',small)
# Paired T160 and 320 case2 key only; fullcsv every combinations
page('5. 同 seed 配对比较与 alpha 敏感度')
rows=[]
for ca,T in [(1,160),(1,320),(2,160),(2,320),(3,160)]:
 for a in alphas:
  z=one(P,family='main',caseId=ca,T=T,tier=primary,alpha=a,comparison='loger - er3')
  rows.append([ca,T,ai(a),f'{z.differencePP:+.1f}',f'[{z.ciLowPP:+.1f},{z.ciHighPP:+.1f}]',int(z.gain),int(z.loss),f'{z.mcNemarP:.4f}'])
tbl(['case','T','alpha','Log-ER−ER3 (pp)','配对 bootstrap 95%','仅Log-ER正确','仅ER3正确','McNemar p'],rows,[.5,.6,.65,1.5,1.8,1.2,1.2,1],8,4)
para('差值为正确率之差，正值有利于 Log-ER。每格对同一 100 个 seed 重采样 5000 次；p 为双侧精确 McNemar 检验。区间条件于当前校准池，未对多重比较校正。无不一致样本时 bootstrap 区间退化为 [0,0]，不能解释为未来总体差异恰为零。完整方法/alpha 配对见 paired_comparison.csv。',small)
rows=[]
for m in methods:
 x=A[(A.family=='main')&(A.tier==primary)&(A.method==m)].iloc[0];rows.append([ml[m],int(x.N),int(x.rankChangesOnAlphaDecrease),int(x.finalRankIncreaseOnAlphaDecrease)])
tbl(['方法','主样本数','alpha下降时最终秩变化的样本','其中出现最终秩增加'],rows,[1,1,3,3],8,3)
para('固定每个 lag、每一侧的分支秩在 alpha 下降时均不增加，程序已逐条检查。最终秩可能因停止 lag 改变而增加；上表保留这种算法层面的非单调性。',small)
# CP pages, all tiers main9 plus oracle
for tier in ['historical',primary]:
 page('6. 正 AR 选择后重构 | '+labels[tier])
 para('dims=(80,160,240)，T=320，n=344，phi=(.65,.55,.45)，a=(2.4,2.2,2)，r=3。选择与重构来自同一实际观测；cPCA/HOPE 使用全部 344 个观测和 lag 1。HOPE：tol=10^-6，maxiter=200，Gram floor=.1。',small)
 rows=[]
 for m in ['oracle']+methods:
  for a in ([0] if m=='oracle' else alphas):
   cp=one(C,tier=tier,method=m,alpha=a,algorithm='cpca');ho=one(C,tier=tier,method=m,alpha=a,algorithm='hope')
   rows.append([ml[m],'-' if m=='oracle' else ai(a),f'{ho.correctPct:.0f}',f'{cp.signalHSMean:.3f}',f'{ho.signalHSMean:.3f}',f'{ho.signalHSMedian:.3f}',f'{ho.signalHSQ75:.3f}',f'{ho.signalHSQ95:.3f}',f'{ho.angleMean:.3f}',f'{ho.iterationLimitPct:.0f}'])
 tbl(['方法','alpha','秩正确%','cPCA HS均值','HOPE HS均值','HOPE中位数','HOPE Q75','HOPE Q95','HOPE angle均值','HOPE上限%'],rows,[.9,.65,.8,1.2,1.2,1.1,1.1,1.1,1.2,1],8.2,4)
 para('HS = sqrt(mean_t ||S_hat_t−S_t||_HS²)，未除以 d 或真信号范数；rank≠3 时 angle=1。所有有限的迭代上限结果保留。零秩为零重构，其 HS 由该份真信号精确计算；未强迫 CP 求解器处理空模型。',small)
 if tier==primary:story.append(Image(str(fig/'reconstruction_boxplots.png'),width=CW,height=155))
page('7. 重构损失分布与配对损失差')
rows=[]
for m in methods:
 for a in alphas:
  z=one(CP,tier=primary,method=m,alpha=a,algorithm='hope');r=one(S,family='cp',tier=primary,method=m,alpha=a)
  dist=', '.join(f'{k}:{int(r[f"rank{k}Count"])}' for k in range(9) if r[f'rank{k}Count'])
  rows.append([ml[m],ai(a),dist,f'{z.meanHSExcess:+.3f}',f'[{z.ciLow:+.3f},{z.ciHigh:+.3f}]',f'{r.terminalPct:.0f}'])
tbl(['方法','alpha','所选秩:次数（N=100）','HOPE均值HS−Oracle','配对bootstrap 95%','terminal%'],rows,[.8,.7,2.8,1.7,2,1],8.5,5)
para('对每个 seed 先计算所选秩损失减 oracle 损失，再在 100 个差值上做 10,000 次 bootstrap。相同秩复用相同已拟合结果，避免初始化差异混入比较。ER3 即使高估，可能增加较小的噪声分量而保持 HS 较低；angle 在错误秩处恒为 1，因此不能用 angle 判断低估与高估的损失大小。',small)
para('若某个组合在本批样本中恰好达到 100/100 的正确率，它的拟合误差与 oracle 完全相同。这不表示未来样本一定正确，也不证明该 alpha 普适最优；本批三个 alpha 都预先指定并全部报告。',small)
# Null all36 rows at refined, 8pt
page('8. 独立纯噪声验证 | '+labels[primary])
rows=[]
for T in Ts:
 for m in methods:
  for a in alphas:
   z=one(N,tier=primary,T=T,method=m,alpha=a)
   rows.append([T,ml[m],ai(a),f'{int(z.falsePositiveCount)}/200',f'{z.falsePositivePct:.2f}',f'[{z.ciLowPct:.2f},{z.ciHighPct:.2f}]',f'{z.anyPositiveBranchPct:.1f}'])
tbl(['T','方法','alpha','最终正秩次数','误报%','精确二项95%区间','任一lag分支正秩%'],rows,[.6,.9,.7,1.3,1,2,1.8],7.4,1)
para('校准与验证使用不同 seed。末列对 Log-ER 是任一 gate 打开率；对 ER 是任一分支正秩率。多 lag 前向扫描可能在很早的双零 lag 接受，故最终误报远小于“任一分支正秩”。0/200 的 95%上界约为 1.83%，不足以验证 0.1% 尾部。',small)
# Quantile uncertainty and alpha
page('9. 校准精度与可解释范围')
rows=[]
for tier in ['historical',primary]:
 for fam in ['actual','goe']:
  for a in alphas:
   z=one(Q,tier=tier,T=160,family=fam,alpha=a)
   rows.append([tier,'Log-ER 上尾' if fam=='actual' else 'ER 下尾',ai(a),int(z.n),int(z.k),f'{z.meanAttainedTail:.6f}',f'[{z.tail95Low:.6f},{z.tail95High:.6f}]'])
tbl(['层','校准分布','alpha','样本量','次序','平均实际尾质量','尾质量95%范围'],rows,[1.2,1.5,.7,1,1,1.6,2.5],8,4)
para('这里的范围描述假想重复独立校准池时，次序统计量对应的尾概率变化；依据 Beta 分布计算，四个 T 的概率范围相同。ER 适用于连续 GOE 比值分布；Log-ER 的正阈值区域为连续尾部，且本实验 floor 未激活。这不是实际多 lag ER 错误率的置信区间。',small)
para('m=500、alpha=.001 取最小值，新 GOE 比值落在其下的平均概率为 1/501≈.001996。B=999 的 Log-ER 最大值有正确的交换性边际界，但阈值的校准间波动仍较大。B=9999、alpha=.001 仅约 10 个上尾观测，较大池改善分辨率，仍不能声称尾部已经完全稳定。未进一步扩到 B=49999/99999。',small)
story.append(Image(str(fig/'threshold_vs_alpha.png'),width=CW,height=175))
# precision changes and no plateau
page('10. 校准扩充改变了哪些结果')
D=read_csv(out/'calibration_sensitivity.csv');rows=[]
for m in methods:
 for a in alphas:
  z=D[(D.method==m)&(D.alpha==a)]
  rows.append([ml[m],ai(a),f'{z.histAccuracy.mean():.2f}',f'{z.goeAccuracy.mean():.2f}',f'{z.refinedAccuracy.mean():.2f}',int(z.goeChangedRanks.sum()),int(z.actualChangedRanks.sum())])
tbl(['方法','alpha','历史正确率%','仅GOE扩充%','两池扩充%','GOE扩充改秩/1200','实际池扩充改秩/1200'],rows,[.9,.7,1.2,1.2,1.2,2,2],8.5,5)
para('三层之间始终使用相同主样本谱。historical→goe_refined 仅替换 ER 的 xi；goe_refined→refined 仅替换 Log-ER 的 c。因此可以把校准批量敏感度和 alpha 效应区分开。完整逐 case/T 对照在 calibration_sensitivity.csv。',small)
x=S[(S.family=='main')&(S.tier==primary)];caps=[]
for m in methods:
 z=x[x.method==m];caps.append([ml[m],f'{z.noPlateauAnyPct.max():.1f}',f'{z.noPlateauStopPct.max():.1f}',f'{z.noPlateauPlusPct.max():.3f}',f'{z.noPlateauMinusPct.max():.3f}'])
tbl(['方法','最大任意lag截顶比例%','最大停止lag截顶比例%','正侧全部lag截顶最大%','负侧全部lag截顶最大%'],caps,[1,2,2,2,2],8,4)
para('上表为各 case/T/alpha 格的最大值。no_plateau_cap 与 confirmed_at_cap 分开记录；两者不会从统计中删除。所有方法的最终完整秩直方图（0到8）、端点均值、accepted/terminal 和分支截顶次数均在 CSV 中。',small)
# Computation and retained provenance.
if (out/'timing_summary.csv').exists():
 page('11. 计算范围与运行记录')
 ti=read_csv(out/'timing_summary.csv');names={'main':'主表原seed谱重算','null':'独立纯噪声评估','cp':'正AR实际观测Gram重生','goe':'精确GOE校准','actual_extra':'实际噪声扩充校准'}
 rows=[[names[z.kind],f'{z.draws:,}',f'{z.files:,}',f'{z.summedWorkerSeconds/3600:.2f}',f'{z.medianJobSeconds:.2f}'] for z in ti.itertuples()]
 tbl(['计算模块','抽样份数','缓存文件数','worker累计小时','每job时间中位数(s)'],rows,[2.7,1.4,1.4,1.5,2],9,6)
 para('worker累计时间是各并行任务墙钟时间之和，不能解释成用户等待时间。主表、GOE和纯噪声采用16个单线程MATLAB进程；正AR观测重生采用8个；实际噪声扩充采用24个。末尾265个未完成批次重新均分并固定CPU；已完成缓存保留。固定种子与调度顺序无关。',small)
 para('实际噪声每尺寸保留原999份，并预先固定新增9000份；独立预算pilot不进入任何池。所有批次均有可恢复编号。前三个尺寸与最后的T=1280预算一致，没有根据准确率或阈值达到某值提前停止。',small)
 para('正AR重构使用原100份观测的固定秩拟合缓存，未重复计算完全相同的HOPE。98份实际张量按原RNG和blockRows=32768顺序重生Gram；另2份复用v3中已独立重生并核验的实际Gram。每份的新谱均核对原Log-ER路径。',small)
 para('初始校准模块曾因旧接口禁止rbar=0而报错，修正为请求两个边缘值再取最大log-score，从相同固定seed恢复；最后优化为直接调用已审计的极值求解器，每侧只求1个，四尺寸与两极值路径的差小于7×10^-15。该接口异常及失败日志留在validation/initial_calibration_interface_errors/；最终36,000个新增draw全部保留，无数值失败样本被删除。',small)
 para('进一步扩大实际噪声校准到49,999或99,999份未执行。可从现有seed命名空间另行预定批量；本次对alpha=.001的报告如实保留约10个上尾点的精度限制。',small)
# validated notes
page('12. 验证、复现与交付文件')
v=json.loads((out/'validation_summary.json').read_text());iv=json.loads((out/'independent_audit.json').read_text())
tbl(['检查','结果'],[['主表原 Log-ER 逐次分支/停止/方差',f"{v['mainBaselineMatches']}/1200 匹配"],['正 AR 原 Log-ER 逐次路径',f"{v['cpBaselineMatches']}/100 匹配"],['分支 alpha 单调性 / ER3≥ER1',f"违反数 {v['branchAlphaViolations']} / {v['er3VsEr1Violations']}"],['每侧第12个边缘值为正',f"异常样本 {v['nonpositiveEdge']}"],['独立 Python 全谱重放',f"{iv['independentSpectralReplays']:,} 条全部一致"],['独立汇总最大差',f"{iv['maxSummaryDifference']:.2e}"],['重构损失均值核验最大差',f"{iv['maxReconstructionSummaryDifference']:.2e}"],['评估谱求解残差 / fallback',f"{v['maxResidual']:.2e} / {v['fallbackCount']}"],['重构有限输出',str(iv['allFiniteReconstruction'])]],[3,4],8.5,4)
para('自检包括：ER 索引/三连次/严格不等号/上界，Log-ER 定义/重复 outlier/零 gate，固定谱单调性，显式 Y 的 Gram 切块与尺度不变性，终端与 lag H 接受，GOE dense 与三对角分布、同一三对角的 LAPACK 与 eig 数值核对，以及 Bartlett Wishart 矩/分布。',small)
para('核心 MATLAB：er_branch.m、er_estimator.m、loger_branch_v6.m、scan_method.m、Run_V6_Worker.m、Run_V6_Collect.m、+erv6/。运行入口：run_er_simulation(\'full\')；进程并行命令见 README.md。GOE 的可选 MEX 仅调用 LAPACK；随机抽样与数值实验均在 MATLAB 内执行。',small)
para('结果：results/er_vs_loger_alpha/ 下的 calibration_summary.csv、rank_summary.csv、paired_comparison.csv、reconstruction_summary.csv、null_validation.csv；逐次及逐lag CSV、原始谱与校准池 MAT、运行日志和独立核验 JSON 均保留。未拟合本次没有选中的 rank 7/8；若以后出现则入口不会裁剪秩或伪造缓存。',small)
# Footer and write
pdf=root/'ER_LOGER_EXPERIMENT_REPORT_ZH.pdf'
def foot(c,doc):
 c.setFont('Latin',7);c.setFillColor(colors.HexColor('#5d7181'));c.drawString(32,17,'v6_rankestimator | paired MATLAB experiments | 2026-10-30');c.drawRightString(W-32,17,str(doc.page))
class ReportDoc(SimpleDocTemplate):
 def afterFlowable(self,flowable):
  if isinstance(flowable,Paragraph) and flowable.style.name=='title':
   name=f'section_{self.page}';self.canv.bookmarkPage(name);self.canv.addOutlineEntry(flowable.getPlainText(),name,level=0)
doc=ReportDoc(str(pdf),pagesize=(W,H),leftMargin=32,rightMargin=32,topMargin=25,bottomMargin=30,title='Log-ER / ER1 / ER3 paired simulation and alpha sensitivity',author='v6_rankestimator')
doc.build(story,onFirstPage=foot,onLaterPages=foot)
# Markdown report provides searchable navigation and key summary.
md=['# Log-ER / ER1 / ER3 实验报告','',f'PDF：[{pdf.name}]({pdf.name})','',f'完成校准层：{", ".join(tiers)}。MATLAB 数值实验；Python 独立核验与报告。','', '## 目录']+['- '+x for x in toc]+['','## 主结果（每格正确/低估/高估百分比）','```csv\n'+O.to_csv(index=False)+'```','','## 验证',json.dumps(iv,ensure_ascii=False,indent=2),'','## 限制','每格100次；区间条件于校准池；未校正多重比较。B=9999 的 .001 上尾仅约10个校准点。纯噪声每尺寸200次不足以验证 .001 误报。GOE参考分布不是实际 lag 矩阵精确分布。固定alpha不构成一致性证明。','', '## 复现','见 README.md、implementation_audit.md、validation/ 与 results/er_vs_loger_alpha/。']
(root/'simulation_report.md').write_text('\n'.join(md))
print(pdf)
