"""Complete spring, common validation, and all four seasonal window curves."""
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
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT.parent/'backtest';PREV=ROOT.parent/'window_sensitivity';FIG=ROOT/'figures';OUT=ROOT/'reports'
spec=importlib.util.spec_from_file_location('base_report',ROOT.parent/'scripts/build_report.py');base=importlib.util.module_from_spec(spec);spec.loader.exec_module(base);base.FIG=FIG
P=json.loads((ROOT/'protocol.json').read_text());SEASONS=['MAM','JJA','SON','DJF'];ALGS=['cpca_ls','eof'];AN={'cpca_ls':'CPCA+LS','eof':'EOF'}
WINDOWS=['w28','w42','w56','w70','full'];WN={'w28':'28天','w42':'42天','w56':'56天','w70':'70天','full':'完整季节窗'};COL={'cpca_ls':'#ac3d58','eof':'#267c93'}
Q=pd.read_csv(ROOT/'tables/window_24h.csv');V=pd.read_csv(ROOT/'tables/validation_selected_windows.csv');O=pd.read_csv(ROOT/'tables/test_best_windows_diagnostic.csv');R=pd.read_csv(ROOT/'tables/ranks.csv');REP=pd.read_csv(ROOT/'tables/representation_metrics.csv');LOSS=pd.read_csv(ROOT/'tables/origin_losses.csv');ALL=pd.read_csv(ROOT/'tables/all_forecast_metrics.csv');PAIR=pd.read_csv(ROOT/'tables/paired_window_changes.csv')
plt.rcParams.update({'font.family':FontProperties(fname='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc').get_name(),'font.size':10,'axes.unicode_minus':False,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'savefig.facecolor':'white'})
def get(s,a,w):return Q[(Q.season==s)&(Q.algorithm==a)&(Q.window==w)].iloc[0]
def baseline(s):return ALL[(ALL.season==s)&(ALL.window=='full')&(ALL.algorithm=='persistence')&(ALL.horizon==24)].iloc[0].weighted_RMSE_K
def save(fig,name):
    fig.savefig(FIG/f'{name}.png',dpi=180,bbox_inches='tight');fig.savefig(FIG/f'{name}.pdf',bbox_inches='tight');plt.close(fig)
def figures():
    fig,axs=plt.subplots(2,2,figsize=(11,8),layout='constrained')
    for ax,s in zip(axs.flat,SEASONS):
        for a in ALGS:
            z=Q[(Q.season==s)&(Q.algorithm==a)].sort_values('final_days');ax.plot(z.final_days,z.weighted_RMSE_K,'o-',color=COL[a],label=AN[a]);sel=V[(V.season==s)&(V.algorithm==a)].iloc[0];ax.plot(sel.final_days,sel.weighted_RMSE_K,'*',ms=15,color=COL[a],mec='#222')
        ax.axhline(baseline(s),ls='--',color='#333',label='persistence');ax.set(title=s+' · 24h',xlabel='最终训练+验证长度（天）',ylabel='加权 RMSE（K）');ax.legend(fontsize=8);ax.grid(alpha=.15)
    save(fig,'01_window_rmse')
    fig,axs=plt.subplots(1,2,figsize=(12,5),layout='constrained');mats=[np.array([[get(s,a,w).skill_vs_persistence for w in WINDOWS] for s in SEASONS]) for a in ALGS];norm=TwoSlopeNorm(vmin=min(-.1,min(v.min() for v in mats)),vcenter=0,vmax=max(.1,max(v.max() for v in mats)))
    for ax,a,m in zip(axs,ALGS,mats):
        im=ax.imshow(m,cmap='RdBu',norm=norm,aspect='auto')
        for i in range(4):
            for j in range(5):
                rgba=plt.cm.RdBu(norm(m[i,j]));ink='white' if np.dot(rgba[:3],[.2126,.7152,.0722])<.45 else '#111'
                ax.text(j,i,f'{m[i,j]:+.3f}',ha='center',va='center',fontsize=10,color=ink)
        ax.set(xticks=range(5),xticklabels=['28天','42天','56天','70天','完整窗'],yticks=range(4),yticklabels=SEASONS,title=AN[a]+' · 24h skill')
    fig.colorbar(im,ax=list(axs),shrink=.75,label='1 − SSE模型 / SSE持续性');save(fig,'02_skill_heatmap')
    fig,axs=plt.subplots(2,2,figsize=(11,8),layout='constrained')
    for ax,s in zip(axs.flat,SEASONS):
        for a in ALGS:
            z=Q[(Q.season==s)&(Q.algorithm==a)].sort_values('final_days');ax.plot(z.final_days,z.validation_RMSE_24h,'o--',color=COL[a],label=AN[a]+' 验证');ax.plot(z.final_days,z.weighted_RMSE_K,'s-',color=COL[a],label=AN[a]+' 测试')
        ax.set(title=s,xlabel='最终训练+验证长度（天）',ylabel='24h RMSE（K）');ax.legend(fontsize=8);ax.grid(alpha=.15)
    save(fig,'03_validation_test')
    fig,axs=plt.subplots(1,2,figsize=(12,4.8),layout='constrained')
    for ax,a in zip(axs,ALGS):
        for off,w,col in zip([-.28,-.14,0,.14,.28],WINDOWS,['#ab6374','#c3a252','#888888','#3b8a9c','#56865a']):
            z=[get(s,a,w) for s in SEASONS];y=np.array([q.skill_vs_persistence for q in z]);ax.errorbar(np.arange(4)+off,y,yerr=[y-np.array([q.skill_lo for q in z]),np.array([q.skill_hi for q in z])-y],fmt='o',capsize=2,color=col,label=WN[w])
        ax.axhline(0,color='#333');ax.set(xticks=range(4),xticklabels=SEASONS,title=AN[a],ylabel='24h skill及95%描述区间');ax.legend(ncol=3,fontsize=7);ax.grid(alpha=.15)
    save(fig,'04_skill_intervals')
    fig,axs=plt.subplots(1,3,figsize=(13,4.5),layout='constrained')
    for s,col in zip(SEASONS,plt.cm.tab10.colors[:4]):
        z=R[(R.season==s)&(R.phase=='final')].sort_values('n');axs[0].plot(z.n/24,z['rank'],'o-',label=s,color=col)
        for ax,a in zip(axs[1:],ALGS):
            z=REP[(REP.season==s)&(REP.algorithm==a)].sort_values('final_days');ax.plot(z.final_days,z.weighted_R2,'o-',color=col,label=s)
    axs[0].set(title='ER3 rank',ylabel='rank');axs[1].set(title='CPCA+LS留出表示',ylabel='加权 R²');axs[2].set(title='EOF留出表示',ylabel='加权 R²')
    for ax in axs:ax.set_xlabel('最终训练+验证长度（天）');ax.legend(fontsize=8);ax.grid(alpha=.15)
    save(fig,'05_rank_representation')
    fig,axs=plt.subplots(2,2,figsize=(11,8),layout='constrained')
    for ax,s in zip(axs.flat,SEASONS):
        for a in ALGS:
            sel=V[(V.season==s)&(V.algorithm==a)].iloc[0];z=LOSS[(LOSS.case_id==sel.case_id)&(LOSS.algorithm==a)&(LOSS.horizon==24)].copy();z['day']=pd.to_datetime(z.origin_unix,unit='s',utc=True).dt.floor('D');ax.plot(range(1,14),np.sqrt(z.groupby('day').weighted_MSE_K2.mean()),'o-',ms=3,color=COL[a],label=AN[a]+f' {sel.final_days}天')
        z=LOSS[(LOSS.season==s)&(LOSS.window=='full')&(LOSS.algorithm=='persistence')&(LOSS.horizon==24)].copy();z['day']=pd.to_datetime(z.origin_unix,unit='s',utc=True).dt.floor('D');ax.plot(range(1,14),np.sqrt(z.groupby('day').weighted_MSE_K2.mean()),'--',color='#333',label='persistence');ax.set(title=s,xlabel='起点日序号',ylabel='24h RMSE（K）');ax.legend(fontsize=8);ax.grid(alpha=.15)
    save(fig,'06_daily_selected')
    previous=pd.read_csv(PREV/'tables/window_24h.csv');first=pd.read_csv(BASE/'tables/forecast_metrics.csv');labels=['原47天\n兼顾6/24h','47天\n仅24h','61天\n仅24h','完整78天\n验证14天']
    fig,axs=plt.subplots(1,2,figsize=(11,4.5),layout='constrained')
    spring=[]
    for ax,a in zip(axs,ALGS):
        vals=[first[(first.season=='MAM')&(first.algorithm==a)&(first.selector=='ER3')&(first.horizon==24)].iloc[0].weighted_RMSE_K,previous[(previous.season=='MAM')&(previous.algorithm==a)&(previous.window=='original')].iloc[0].weighted_RMSE_K,previous[(previous.season=='MAM')&(previous.algorithm==a)&(previous.window=='long14')].iloc[0].weighted_RMSE_K,get('MAM',a,'full').weighted_RMSE_K]
        ax.plot(range(4),vals,'o-',color=COL[a]);ax.axhline(baseline('MAM'),ls='--',color='#333',label='persistence');ax.set(xticks=range(4),xticklabels=labels,title='春季 '+AN[a],ylabel='24h RMSE（K）');ax.legend();ax.grid(alpha=.15)
        for i,v in enumerate(vals):ax.annotate(f'{v:.3f}',(i,v),xytext=(0,7),textcoords='offset points',ha='center')
        for label,value in zip(labels,vals):spring.append(dict(algorithm=a,stage=label.replace('\n',' '),weighted_RMSE_K=value))
    pd.DataFrame(spring).to_csv(ROOT/'tables/spring_history.csv',index=False);save(fig,'07_spring_history')

class Report(base.Report):
    def write(self):
        name='ERA5_完整春季_四季24h训练窗回测';(OUT/f'{name}.md').write_text('\n'.join(self.md),encoding='utf8')
        def foot(canvas,doc):
            canvas.setFont('Latin',7);canvas.setFillColor(colors.HexColor('#61727a'));canvas.drawString(15*mm,10*mm,'ERA5 | complete spring | 24h window backtest');canvas.drawRightString(195*mm,10*mm,str(doc.page))
        SimpleDocTemplate(str(OUT/f'{name}.pdf'),pagesize=A4,leftMargin=15*mm,rightMargin=15*mm,topMargin=14*mm,bottomMargin=17*mm,title=name).build(self.story,onFirstPage=foot,onLaterPages=foot);print(OUT/f'{name}.pdf')
def report():
    d=Report();d.title('补齐2025年3月后的四季回测\nER3 + CPCA/EOF：24h训练窗口比较')
    d.p('本轮先完成v4_realdata_ERA5中2025年3月的CDS下载与核验，再以完整连续2025年3—5月重新做春季实验，并统一四季验证期为14天。每季比较28、42、56、70天及完整季节内测试前窗口，测试日期与此前保持一致。')
    counts=Q.groupby(['algorithm','window']).skill_vs_persistence.apply(lambda v:int((v>0).sum()));vs=V.groupby('algorithm').skill_vs_persistence.apply(lambda v:int((v>0).sum()));oracle=O.groupby('algorithm').skill_vs_persistence.apply(lambda v:int((v>0).sum()))
    d.p(f'实际结果：统一窗口规则下，CPCA四季最多胜出{counts.loc["cpca_ls"].max()}季，EOF最多胜出{counts.loc["eof"].max()}季。按验证期选择每季窗口后，CPCA胜出{vs["cpca_ls"]}季，EOF胜出{vs["eof"]}季；事后按测试成绩选择的乐观诊断分别胜出{oracle["cpca_ls"]}季和{oracle["eof"]}季。正skill只代表当前测试窗的点估计优势。')
    d.table(['季节','方法','验证所选天数','rank','RMSE/K','skill'],[[s,AN[a],int(q.final_days),int(q['rank']),f'{q.weighted_RMSE_K:.3f}',f'{q.skill_vs_persistence:+.3f}'] for s in SEASONS for a in ALGS for q in [V[(V.season==s)&(V.algorithm==a)].iloc[0]]],[.8,1.2,1.4,.6,1,1])
    spring_eof=get('MAM','eof','full')
    d.p(f'补齐春季后，完整78天窗的EOF春季RMSE为{spring_eof.weighted_RMSE_K:.3f} K，低于persistence的{baseline("MAM"):.3f} K，RMSE降低{100*(1-spring_eof.weighted_RMSE_K/baseline("MAM")):.2f}%。验证所选配置中，EOF在春、秋、冬胜出，夏季仍落后；CPCA+LS只有秋季胜出。五档窗口尚未实现四季全部优于persistence。')
    d.p(f'春季EOF skill的95%描述区间为[{spring_eof.skill_lo:+.3f}, {spring_eof.skill_hi:+.3f}]，仍跨过0；因此春季优势应理解为这一测试窗中的点估计改善，尚不足以确认跨时间稳定胜出。')
    d.p('本轮是看过此前测试成绩后的探索性实验。完整报告保留全部20个季节窗口、40个模型和负skill；窗口只按验证RMSE选择，测试最优配置另列为事后诊断，不能作为独立确认性成绩。')
    d.page();d.h('1. 下载完成与东亚数据统一归档')
    status=json.loads((ROOT.parents[1]/'v4_realdata_ERA5/data/MARCH_2025_COMPLETION.json').read_text())
    d.p('2025-03-01—03-17新增下载408小时，03-18—03-31复用已核验的336小时，现已全部归入v4_realdata_ERA5/data/raw与data/processed。3月合计744小时、8928个小时×层字段。v4整体覆盖2025-03-01—2026-04-30，共10224小时，连续且无重复或缺失。')
    d.p('口径：ERA5气压层temperature，15–55°N、70–140°E，0.25°逐小时，12层100/125/150/175/200/225/250/300/350/400/450/500 hPa，expver=1，单位K。GRIB逐字段语义、NetCDF全部3月数值、坐标、时间和SHA-256通过核验。原9480小时索引及数据文件保持一致，旧索引和manifest另存备份。')
    d.h('2. 完整春季与统一验证划分')
    d.table(['季节','完整训练期','验证期14天','测试期14天','最终完整窗'],[[s['season'],s['start']+'—'+s['train_end'],str(pd.Timestamp(s['train_end'])+pd.Timedelta(days=1))[:10]+'—'+s['val_end'],str(pd.Timestamp(s['val_end'])+pd.Timedelta(days=1))[:10]+'—'+s['test_end'],str(s['final_n']//24)+'天'] for s in P['seasons']],[.7,2.2,2.2,2.2,.8])
    d.p('春季完整训练为3月1日—5月3日64天，验证5月4—17日14天，最终重拟合3月1日—5月17日78天。此前春季验证只有5月11—17日7天。本轮春季同时增加历史数据并统一验证设计，因此跨报告变化不能全部归于数据长度。')
    d.page();d.h('3. 五档窗口与无未来数据的预测流程')
    d.table(['窗口','训练天数','验证天数','最终拟合天数'],[['28天',14,14,28],['42天',28,14,42],['56天',42,14,56],['70天',56,14,70],['完整季节窗','春夏64/秋63/冬62',14,'春夏78/秋77/冬76']],[1.5,2,1,2])
    d.p('每个窗口只移动训练起始日，固定验证和测试日期；所有窗口均在对应季节内。每个起点只用当时及此前的实际温度更新历史系数，冻结模型参数并递推24小时。测试期每6小时一个起点，共52个，所有方法及窗口一致。')
    d.p('六项训练背景为截距、线性时间项、24h和12h正余弦，训练时间参考用于验证/测试外推。ER3按窗口有效T重新校准99999次GOE，alpha=.05、H=24、三比值平台、pairTol=.1。两种表示共用训练窗口ER3 rank，CPCA各rank使用联合LS。')
    d.p('AR候选为p∈{1,24}、ridge∈{0.0001,0.001,0.01}，仅按24h验证MSE选择。训练+验证重拟合一次后测试参数冻结。验证不稳定候选排除，最终重拟合后的不稳定根明确记录，不按测试成绩裁剪或改参。6h仅作为代码兼容的辅助输出，不用于本轮主要分析。')
    d.page();d.h('4. 各季节训练窗长度与24h RMSE')
    d.fig('01_window_rmse','图1。星号为验证选出的窗口，虚线为persistence。比较相同52个目标时刻，单位K，越低越好。',maxh=180)
    d.page();d.h('5. 全部40个模型的skill')
    d.fig('02_skill_heatmap','图2。skill=1−SSE模型/SSE持续性，正值优于持续性；负值完整保留。',maxh=110)
    d.table(['方法','窗口','四季胜出数','最差季skill'],[[AN[a],WN[w],int((Q[(Q.algorithm==a)&(Q.window==w)].skill_vs_persistence>0).sum()),f'{Q[(Q.algorithm==a)&(Q.window==w)].skill_vs_persistence.min():+.3f}'] for a in ALGS for w in WINDOWS],[1.2,1.5,1.2,1.5])
    d.page();d.h('6. 验证与测试的窗口曲线')
    d.fig('03_validation_test','图3。虚线是验证RMSE，实线是测试RMSE。验证优选不保证同一个窗口在测试中最好。',maxh=180)
    d.page();d.h('7. 测试最优窗口：仅为乐观诊断')
    d.table(['季节','方法','测试最优天数','rank','RMSE/K','skill'],[[s,AN[a],int(q.final_days),int(q['rank']),f'{q.weighted_RMSE_K:.3f}',f'{q.skill_vs_persistence:+.3f}'] for s in SEASONS for a in ALGS for q in [O[(O.season==s)&(O.algorithm==a)].iloc[0]]],[.8,1.2,1.4,.6,1,1])
    d.p('此表使用测试误差寻找候选中最好的窗口，存在选择乐观偏差。它用于回答本次候选范围是否可能出现四季同时胜出，不用于确定可泛化的模型成绩。主要窗口选择仍以验证期为准。')
    d.fig('04_skill_intervals','图4。72h循环时间块配对bootstrap的95%描述区间，2000次。区间不包含训练重估、窗口选择或多重比较的不确定性。',maxh=105)
    d.page();d.h('8. rank与留出表示')
    d.fig('05_rank_representation','图5。窗口改变对应ER3 rank和空间字典；留出表示使用测试温度求系数，不是预测。',maxh=105)
    unstable=Q[Q.final_max_spectral_radius>=1];d.p(f'最终AR根模≥1的配置有{len(unstable)}个，最大根模为{Q.final_max_spectral_radius.max():.6f}。全部24h预测为有限值；具体根模、验证参数和rank保存在parameters.csv。')
    d.p('CPCA与EOF均未加权拟合，评分采用cos(latitude)和层间等权。留出表示R²分母是去训练背景后的测试能量；加权LS最优性未被假定。窗口影响包含样本量、天气局部性、背景趋势、空间基和选阶，不能只解释为增加数据量。')
    d.page();d.h('9. 验证选窗后的逐日起点误差')
    d.fig('06_daily_selected','图6。每季13个起点日，24h目标延伸至测试第14天；日内四个起点按MSE聚合后开方。',maxh=180)
    d.page();d.h('10. 补齐春季后的历史对照')
    d.fig('07_spring_history','图7。春季从47天到61天及本轮78天的24h误差。最后一档同时将验证期由7天调整为14天，不能视作纯长度消融。',maxh=110)
    history=pd.read_csv(ROOT/'tables/spring_history.csv')
    history_rows=[]
    for label in history.stage.unique():
        values=history[history.stage==label].set_index('algorithm').weighted_RMSE_K
        history_rows.append([label]+[f'{values[a]:.3f}' for a in ALGS])
    d.table(['阶段','CPCA RMSE/K','EOF RMSE/K'],history_rows,[2.5,1.5,1.5])
    d.p(f'春季persistence始终为{baseline("MAM"):.6f} K，因为测试目标和起点完全一致。原47天、61天模型与本轮模型在时间划分和选参目标上的差别已在标签和正文明确。')
    for s in SEASONS:
        d.page();d.h(f'11. {s}：全部窗口与参数')
        q=Q[Q.season==s].sort_values(['algorithm','final_days'])
        d.table(['方法','天数','rank','p','ridge','验证RMSE','测试RMSE','skill'],[[AN[r.algorithm],int(r.final_days),int(r['rank']),int(r.ar_order),f'{r.ridge:g}',f'{r.validation_RMSE_24h:.3f}',f'{r.weighted_RMSE_K:.3f}',f'{r.skill_vs_persistence:+.3f}'] for _,r in q.iterrows()],[1.1,.6,.6,.5,.8,1.2,1.2,1])
        d.p(f'共同persistence RMSE={baseline(s):.6f} K。模型和基线使用相同52个起点、12层和空间网格。完整MAE及背景skill见all_forecast_metrics.csv。')
        d.table(['方法','窗口','对完整窗RMSE差/K','95%描述区间'],[[AN[r.algorithm],WN[r.window],f'{r.delta_RMSE_vs_full:+.3f}',f'[{r.delta_lo:+.3f}, {r.delta_hi:+.3f}]'] for r in PAIR[(PAIR.season==s)&(PAIR.window!='full')].itertuples()],[1.1,1.1,1.7,2])
    d.page();d.h('12. 核验及文件入口')
    d.p('独立核验40个训练阶段的双侧谱rank、停止规则、GOE第5000个顺序统计量；原温度抽样行重新OLS核验背景；增广最小二乘独立核验AR参数；逐步递推核验24h预测。全场误差与二次型误差一致，逐起点汇总一致，所有窗口persistence和预测日期与此前精确一致。')
    d.p('全部20个窗口、40个ER3预测配置完整保留。未按负skill过滤结果，未根据测试结果扩大候选网格。若从结果中提出新的模型或选窗方案，应使用新的后续时间段确认；本报告不把探索性回测当作实时业务天气预报或跨年泛化证据。')
    d.p('README.md包含复现命令；protocol.json冻结设计；tables/window_24h.csv主表；validation_selected_windows.csv验证选窗；test_best_windows_diagnostic.csv事后诊断；origin_losses.csv逐起点损失；parameters.csv参数；ranks.csv选阶；spring_history.csv历史对照；validation/independent_checks.json独立核验。')
    d.md.append('[主评分](../tables/window_24h.csv) · [验证选窗](../tables/validation_selected_windows.csv) · [测试最优诊断](../tables/test_best_windows_diagnostic.csv) · [核验](../validation/independent_checks.json)\n')
    d.write()
if __name__=='__main__':figures();report()
