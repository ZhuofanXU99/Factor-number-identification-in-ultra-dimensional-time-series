"""Visualize every attempted window; no test-based suppression or selection."""
from pathlib import Path
import importlib.util,json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.colors import TwoSlopeNorm
from reportlab.platypus import SimpleDocTemplate
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.lib import colors
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT.parent/'backtest';FIG=ROOT/'figures';OUT=ROOT/'reports'
spec=importlib.util.spec_from_file_location('base_report',ROOT.parent/'scripts/build_report.py');base=importlib.util.module_from_spec(spec);spec.loader.exec_module(base);base.FIG=FIG
P=json.loads((ROOT/'protocol.json').read_text());SEASONS=['MAM','JJA','SON','DJF'];ALGS=['cpca_ls','eof'];AN={'cpca_ls':'CPCA+LS','eof':'EOF'}
WINDOWS=['short28','short14','original','long14'];WN={'short28':'缩短28天','short14':'缩短14天','original':'原窗口','long14':'扩大14天'};COL={'cpca_ls':'#ac3d58','eof':'#267c93'}
Q=pd.read_csv(ROOT/'tables/window_24h.csv');V=pd.read_csv(ROOT/'tables/validation_selected_windows.csv');O=pd.read_csv(ROOT/'tables/test_best_windows_diagnostic.csv');R=pd.read_csv(ROOT/'tables/ranks.csv');REP=pd.read_csv(ROOT/'tables/representation_metrics.csv');LOSS=pd.read_csv(ROOT/'tables/origin_losses.csv');ALL=pd.read_csv(ROOT/'tables/all_forecast_metrics.csv');PAIR=pd.read_csv(ROOT/'tables/paired_window_changes.csv')
plt.rcParams.update({'font.family':FontProperties(fname='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc').get_name(),'font.size':10,'axes.unicode_minus':False,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'savefig.facecolor':'white'})
def get(s,a,w):return Q[(Q.season==s)&(Q.algorithm==a)&(Q.window==w)].iloc[0]
def baseline(s):return ALL[(ALL.season==s)&(ALL.window=='original')&(ALL.algorithm=='persistence')&(ALL.horizon==24)].iloc[0].weighted_RMSE_K
def save(fig,name):
    fig.savefig(FIG/f'{name}.png',dpi=180,bbox_inches='tight');fig.savefig(FIG/f'{name}.pdf',bbox_inches='tight');plt.close(fig)
def figures():
    fig,axs=plt.subplots(2,2,figsize=(11,8),layout='constrained')
    for ax,s in zip(axs.flat,SEASONS):
        for a in ALGS:
            z=Q[(Q.season==s)&(Q.algorithm==a)].sort_values('final_days');ax.plot(z.final_days,z.weighted_RMSE_K,'o-',color=COL[a],label=AN[a])
            chosen=V[(V.season==s)&(V.algorithm==a)].iloc[0];ax.plot(chosen.final_days,chosen.weighted_RMSE_K,'*',ms=15,color=COL[a],mec='#222')
        ax.axhline(baseline(s),ls='--',color='#333',label='persistence');ax.set(title=s+' · 24h',xlabel='最终拟合窗长度（天）',ylabel='加权 RMSE（K）');ax.grid(alpha=.2);ax.legend(fontsize=8)
    save(fig,'01_window_rmse')
    fig,axs=plt.subplots(1,2,figsize=(12,5),layout='constrained');matrices=[]
    for a in ALGS:matrices.append(np.array([[get(s,a,w).skill_vs_persistence for w in WINDOWS] for s in SEASONS]))
    norm=TwoSlopeNorm(vmin=min(-.1,min(m.min() for m in matrices)),vcenter=0,vmax=max(.1,max(m.max() for m in matrices)))
    for ax,a,m in zip(axs,ALGS,matrices):
        im=ax.imshow(m,cmap='RdBu',norm=norm,aspect='auto')
        for i in range(4):
            for j in range(4):ax.text(j,i,f'{m[i,j]:+.3f}',ha='center',va='center',fontsize=12,color='black')
        ax.set(xticks=range(4),xticklabels=[WN[w] for w in WINDOWS],yticks=range(4),yticklabels=SEASONS,title=AN[a]+' · 24h skill');ax.tick_params(axis='x',rotation=15)
    fig.colorbar(im,ax=list(axs),shrink=.75,label='1 − SSE模型 / SSE持续性');save(fig,'02_skill_heatmap')
    fig,axs=plt.subplots(2,2,figsize=(11,8),layout='constrained')
    for ax,s in zip(axs.flat,SEASONS):
        for a in ALGS:
            z=Q[(Q.season==s)&(Q.algorithm==a)].sort_values('final_days');ax.plot(z.final_days,z.validation_RMSE_24h,'o--',color=COL[a],label=AN[a]+' 验证');ax.plot(z.final_days,z.weighted_RMSE_K,'s-',color=COL[a],label=AN[a]+' 测试')
        ax.set(title=s,xlabel='最终拟合窗长度（天）',ylabel='24h RMSE（K）');ax.legend(fontsize=8);ax.grid(alpha=.2)
    save(fig,'03_validation_test')
    fig,axs=plt.subplots(1,2,figsize=(12,4.7),layout='constrained')
    for ax,a in zip(axs,ALGS):
        for off,w,col in [(-.24,'short28','#9c5d6c'),(-.08,'short14','#d0a658'),(.08,'original','#3e869d'),(.24,'long14','#4b9a76')]:
            z=[get(s,a,w) for s in SEASONS];y=np.array([q.skill_vs_persistence for q in z]);ax.errorbar(np.arange(4)+off,y,yerr=[y-np.array([q.skill_lo for q in z]),np.array([q.skill_hi for q in z])-y],fmt='o',capsize=2,color=col,label=WN[w])
        ax.axhline(0,color='#222',lw=1);ax.set(xticks=range(4),xticklabels=SEASONS,title=AN[a],ylabel='24h skill 与95%描述区间');ax.legend(fontsize=8,ncol=2);ax.grid(alpha=.15)
    save(fig,'04_skill_intervals')
    fig,axs=plt.subplots(1,3,figsize=(13,4.5),layout='constrained')
    for s,col in zip(SEASONS,plt.cm.tab10.colors[:4]):
        z=R[(R.season==s)&(R.phase=='final')].copy();z['days']=z.n/24;z=z.sort_values('days');axs[0].plot(z.days,z['rank'],'o-',label=s,color=col)
        for ax,a in zip(axs[1:],ALGS):
            z=REP[(REP.season==s)&(REP.algorithm==a)].sort_values('final_days');ax.plot(z.final_days,z.weighted_R2,'o-',label=s,color=col)
    axs[0].set(title='训练窗改变 ER3 rank',ylabel='rank');axs[1].set(title='CPCA+LS 留出表示',ylabel='336小时加权 R²');axs[2].set(title='EOF 留出表示',ylabel='336小时加权 R²')
    for ax in axs:ax.set_xlabel('最终拟合窗长度（天）');ax.grid(alpha=.15);ax.legend(fontsize=8)
    save(fig,'05_rank_representation')
    fig,axs=plt.subplots(2,2,figsize=(11,8),layout='constrained')
    for ax,s in zip(axs.flat,SEASONS):
        for a in ALGS:
            sel=V[(V.season==s)&(V.algorithm==a)].iloc[0];z=LOSS[(LOSS.case_id==sel.case_id)&(LOSS.algorithm==a)&(LOSS.horizon==24)].copy();z['day']=pd.to_datetime(z.origin_unix,unit='s',utc=True).dt.floor('D');daily=z.groupby('day').weighted_MSE_K2.mean();ax.plot(range(1,14),np.sqrt(daily),'o-',ms=3,color=COL[a],label=AN[a]+' '+WN[sel.window])
        z=LOSS[(LOSS.season==s)&(LOSS.window=='original')&(LOSS.algorithm=='persistence')&(LOSS.horizon==24)].copy();z['day']=pd.to_datetime(z.origin_unix,unit='s',utc=True).dt.floor('D');ax.plot(range(1,14),np.sqrt(z.groupby('day').weighted_MSE_K2.mean()),'--',color='#333',label='persistence');ax.set(title=s,xlabel='预测起点日序号',ylabel='24h RMSE（K）');ax.grid(alpha=.15);ax.legend(fontsize=8)
    save(fig,'06_daily_selected')

class Report(base.Report):
    def write(self):
        name='ERA5_24h训练窗口敏感性实验';(OUT/f'{name}.md').write_text('\n'.join(self.md),encoding='utf8')
        def footer(canvas,doc):
            canvas.setFont('Latin',7);canvas.setFillColor(colors.HexColor('#61727a'));canvas.drawString(15*mm,10*mm,'ERA5 | exploratory window sensitivity | 24h');canvas.drawRightString(195*mm,10*mm,str(doc.page))
        doc=SimpleDocTemplate(str(OUT/f'{name}.pdf'),pagesize=A4,leftMargin=15*mm,rightMargin=15*mm,topMargin=14*mm,bottomMargin=17*mm,title=name);doc.build(self.story,onFirstPage=footer,onLaterPages=footer);print(OUT/f'{name}.pdf')
def report():
    d=Report();d.title('ERA5：24h预测的训练窗口敏感性\n四季 ER3 + CPCA/EOF')
    d.p('问题：原回测只有部分秋冬模型超过持续性，是否因为训练窗选择不当？本轮保持验证期、测试期、52个预测起点、气压层和空间权重不变，只移动训练起始日，比较缩短28天、缩短14天、原窗口、扩大14天。')
    win=Q.groupby(['algorithm','window']).skill_vs_persistence.apply(lambda v:int((v>0).sum()));allwin=bool((win==4).any());oracle_all=bool(O.groupby('algorithm').skill_vs_persistence.apply(lambda v:(v>0).all()).any())
    d.p(('本轮找到至少一个统一窗口在四季的24h点估计均超过持续性。' if allwin else '本轮没有找到一个统一窗口能使四季24h预测全部超过持续性。')+('允许按测试成绩为每季挑窗口后，可得到四季点估计全部为正的组合；这只能作为乐观诊断。' if oracle_all else '即使事后按每季测试成绩挑最好的窗口，也没有得到四季全部为正的同一表示方法。'))
    d.p('本轮是在看过此前测试结果后进行的探索性敏感性分析。所有16个季节窗口、32个ER3模型结果全部保留；没有按胜负删去窗口，没有改测试日期，也没有持续扩大搜索直到获得正skill。')
    d.p('最明显的改善来自春季扩大14天：EOF的24h RMSE从2.778降至2.596 K，但持续性为2.554 K，仍差约1.65%；CPCA从本轮原窗2.838降至2.750 K，也仍落后。夏季EOF扩大后为2.137 K，对照持续性2.059 K，仍差约3.78%。因此窗口确实影响成绩，但本轮范围内不足以解决春夏的落后。')
    d.h('验证期选窗后的四季成绩')
    d.table(['季节','方法','所选窗','天数','rank','RMSE/K','skill'],[[q.season,AN[q.algorithm],WN[q.window],q.final_days,q['rank'],f'{q.weighted_RMSE_K:.3f}',f'{q.skill_vs_persistence:+.3f}'] for _,q in V.iterrows()],[.7,1.1,1.2,.6,.6,1,1])
    d.p('窗口只按24h验证RMSE选择；并列时优先较长窗口。表中测试成绩未参与这一选择。另列测试最优窗口只是为了回答“本次候选里有没有潜在的四季全胜组合”，不能作为独立泛化成绩。')
    d.page();d.h('1. 窗口设计及数据范围')
    d.table(['季节','缩短28天','缩短14天','原窗','扩大14天','固定测试期'],[[s]+[str(next(q for q in P['cases'] if q['season']==s and q['window']==w)['final_days'])+'天' for w in WINDOWS]+[next(q for q in P['cases'] if q['season']==s)['test_start']+'—'+next(q for q in P['cases'] if q['season']==s)['test_end']] for s in SEASONS],[.7,1,1,1,1,2.8])
    d.p('表中天数是最终重拟合的训练+验证长度。训练端用于选参的长度：春季12/26/40/54天，其余季节在对应最终长度基础上减14天；春季验证7天，其他季验证14天。每季末两周为测试，预测起点每6h一次，24h目标全部落在测试期。')
    d.p('春季扩大窗补下载了2025-03-18—03-31的336小时同口径东亚ERA5数据，坐标15–55°N、70–140°E、0.25°逐小时温度和12层保持一致，最终expver=1。其他季扩大窗纳入前一季末14天；这检验的是更长局部训练窗，不能直接解释为纯同季样本增加。未将2026年3月用于2025年5月预测。')
    d.p('每个窗口重新估计六项背景、ER3 rank、CPCA/EOF空间基。ER3固定alpha=.05、H=24、三比值确认、pairTol=.1，按有效T校准99999次GOE。原窗口已校验模型直接复用；新窗口完整重拟合。')
    d.h('2. 相较上轮，仅24h选参与窗口变化')
    d.p('用户明确重点24h，因此AR参数改为仅最小化24h验证MSE；候选仍为p={1,24}和ridge={0.0001,0.001,0.01}。原窗口也按该规则重评，避免把选参目标变化误认为窗口效果。6h仅作为兼容性辅助输出，不用于选参、选窗或结论。')
    old=pd.read_csv(BASE/'tables/forecast_metrics.csv')
    comparison=[]
    for s in SEASONS:
        for a in ALGS:
            before=old[(old.season==s)&(old.algorithm==a)&(old.selector=='ER3')&(old.horizon==24)].iloc[0].weighted_RMSE_K
            comparison.append([s,AN[a],f'{before:.3f}',f'{get(s,a,"original").weighted_RMSE_K:.3f}'])
    d.table(['季节','方法','上轮原窗24h','本轮原窗24h'],comparison,[1,1.3,1.5,1.5])
    d.page();d.h('3. 训练长度与24h误差')
    d.fig('01_window_rmse','图1。共同测试时刻的RMSE；星号表示验证期选出的窗口，虚线为相同持续性基线。',maxh=170)
    d.p('窗口变化同时改变样本量、时间局部性、背景外推、估计rank和空间方向。此图显示完整训练流程对窗口的敏感性；不能把差异全部归因于样本量本身。')
    d.p('所有季节/方法的缩短28天窗口都比本轮原窗口差；缩短14天只改善夏季CPCA。扩大14天改善春季两方法、夏季EOF、秋季EOF和冬季CPCA，但夏季CPCA、秋季CPCA及冬季EOF更差。不存在统一的“越短越好”或“越长越好”。')
    d.page();d.h('4. 所有尝试的正负skill')
    d.fig('02_skill_heatmap','图2。全部32个ER3模型的24h skill；正数表示优于persistence，负数保留。色标以零为中心，两侧分别线性缩放。',maxh=105)
    d.table(['方法','窗口','四季中胜出数','最差季skill'],[[a,WN[w],int((Q[(Q.algorithm==a)&(Q.window==w)].skill_vs_persistence>0).sum()),f'{Q[(Q.algorithm==a)&(Q.window==w)].skill_vs_persistence.min():+.3f}'] for a in ALGS for w in WINDOWS],[1.2,1.3,1.2,1.5])
    d.page();d.h('5. 验证和测试是否选择相同方向')
    d.fig('03_validation_test','图3。虚线为验证误差，实线为测试误差。验证结果最好的窗口不一定在后续两周测试中最好。',maxh=170)
    d.p('由于每个窗口都使用同一段验证和同一段测试，可以直接比较误差。先按验证选择窗口，再查看测试表现，是本轮主要选择规则；读取测试表现后挑窗口的成绩只作为描述性乐观参照。')
    d.page();d.h('6. 事后测试最优窗口：乐观诊断')
    d.table(['季节','方法','测试最优窗','天数','rank','RMSE/K','skill'],[[q.season,AN[q.algorithm],WN[q.window],q.final_days,q['rank'],f'{q.weighted_RMSE_K:.3f}',f'{q.skill_vs_persistence:+.3f}'] for _,q in O.iterrows()],[.7,1.1,1.2,.6,.6,1,1])
    d.p('此表明确利用了测试损失来寻找最优窗口，存在选择乐观偏差；它不是推荐部署配置或新的确认性预测结果。若最优窗口仍不能超过持续性，则本轮窗口调整不足以达到四季全胜。')
    d.fig('04_skill_intervals','图4。每个窗口的72h循环时间块bootstrap 95%描述区间；2000次，固定种子20261103。区间条件于拟合模型，不计入选窗及多重比较不确定性。',maxh=100)
    d.page();d.h('7. rank与空间表示随窗口变化')
    d.fig('05_rank_representation','图5。训练窗对应的ER3 rank，以及336小时固定字典留出表示R²。表示系数用目标观测求得，因此不是未来预测成绩。',maxh=100)
    d.p('缩短窗口通常减少ER3识别的方向，也会改变背景趋势。较长窗口可能改善空间覆盖，同时引入相邻季节或更早天气。表示改善不能保证时间系数更好预测；这一点应与实际24h误差一起判断。')
    unstable=Q[Q.final_max_spectral_radius>=1]
    d.p(f'最终重拟合后AR根模≥1的模型共有{len(unstable)}个。按预定规则记录并保留，没有据测试结果裁剪根或替换参数。最大根模为{Q.final_max_spectral_radius.max():.6f}；具体配置见parameters.csv。验证期不稳定候选被排除，最终所有24h预测均为有限值。')
    d.page();d.h('8. 验证选窗后的逐日起点损失')
    d.fig('06_daily_selected','图6。按起点日聚合的24h RMSE。每季13个起点日，预测目标延伸到第14天。',maxh=170)
    for s in SEASONS:
        d.page();d.h(f'9. {s}：完整窗口结果与参数')
        q=Q[Q.season==s].copy();q['wi']=q.window.map({w:i for i,w in enumerate(WINDOWS)});q=q.sort_values(['algorithm','wi'])
        d.table(['方法','窗口','最终r','AR p','ridge','验证RMSE','测试RMSE','skill'],[[AN[r.algorithm],WN[r.window],r['rank'],r.ar_order,f'{r.ridge:g}',f'{r.validation_RMSE_24h:.3f}',f'{r.weighted_RMSE_K:.3f}',f'{r.skill_vs_persistence:+.3f}'] for _,r in q.iterrows()],[1.1,1.1,.6,.6,.8,1,1,1])
        d.p(f'{s}的共同persistence RMSE为{baseline(s):.6f} K。每个窗口均使用同样的52个目标时刻；背景模型也重新评分，详见all_forecast_metrics.csv。')
        d.table(['方法','窗口','与原窗RMSE差/K','95%描述区间'],[[AN[r.algorithm],WN[r.window],f'{r.delta_RMSE_vs_original:+.3f}',f'[{r.delta_lo:+.3f}, {r.delta_hi:+.3f}]'] for r in PAIR[(PAIR.season==s)&(PAIR.window!='original')].itertuples()],[1,1.2,1.8,2])
        d.p('差值=新窗口RMSE−本轮原窗口RMSE，负值表示改善。区间配对重采样相同起点的损失，不将网格点视为独立样本。')
    d.page();d.h('10. 核验与后续判断')
    d.p('独立核验覆盖32个训练阶段的完整双侧ER3计数、停止规则和GOE分位数；对原始温度抽样位置重新OLS核验训练背景；独立增广最小二乘核验AR系数、逐步递推核验24h预测。所有窗口的起点与上轮一致，persistence/季节朴素误差精确复现。全场直接评分与二次型评分、逐起点汇总一致。')
    d.p('本轮没有将“预测结果不好”当作删除依据。原报告完整保留，新报告解释训练窗的影响。如果研究重点仍是rank和低维表示，可以把这些预测实验作为探索性补充，而不强行要求所有季节胜出。')
    d.p('若进一步改善预测，建议在单独开发阶段检验未表示残差的持续项/衰减项，或联合ridge VAR；这些属于模型变化，需要与窗口变化分开设计。任何从本轮测试结果获得的调参方向，都应在新的时间段进行确认。')
    d.p('入口：../README.md；配置：../protocol.json；全部24h结果：../tables/window_24h.csv；验证选窗：../tables/validation_selected_windows.csv；测试最优诊断：../tables/test_best_windows_diagnostic.csv；逐起点损失：../tables/origin_losses.csv；独立核验：../validation/independent_checks.json。')
    d.md.append('[全部24h结果](../tables/window_24h.csv) · [验证选窗](../tables/validation_selected_windows.csv) · [测试最优诊断](../tables/test_best_windows_diagnostic.csv) · [独立核验](../validation/independent_checks.json)\n')
    d.write()
if __name__=='__main__':figures();report()
