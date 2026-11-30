"""Chinese report plus standalone PNG/PDF figures from executed results."""
from pathlib import Path
import json, sys, importlib.util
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

ROOT=Path(__file__).resolve().parents[1];FIG=ROOT/'figures';OUT=ROOT/'reports'
spec=importlib.util.spec_from_file_location('base_report',ROOT.parent/'scripts/build_report.py');base=importlib.util.module_from_spec(spec);spec.loader.exec_module(base);base.FIG=FIG
P=json.loads((ROOT/'protocol.json').read_text())
SEASONS=['MAM','JJA','SON','DJF'];ZH={'MAM':'春季 MAM','JJA':'夏季 JJA','SON':'秋季 SON','DJF':'冬季 DJF'}
ALGS=['cpca_ls','eof'];AN={'cpca_ls':'CPCA+LS','eof':'EOF'};SELECTORS=['r8','r16','r24','ER3'];COL={'r8':'#abb5c0','r16':'#6999bd','r24':'#e0a247','ER3':'#a43d57'}
M=pd.read_csv(ROOT/'tables/forecast_metrics.csv');REP=pd.read_csv(ROOT/'tables/representation_metrics.csv');PAIRS=pd.read_csv(ROOT/'tables/paired_rank_comparison.csv');RANKS=pd.read_csv(ROOT/'tables/ranks.csv');LOSS=pd.read_csv(ROOT/'tables/origin_losses.csv');LEVEL=pd.read_csv(ROOT/'tables/by_level.csv');DECOMP=pd.read_csv(ROOT/'tables/error_decomposition.csv');PARAMS=pd.read_csv(ROOT/'tables/selected_parameters.csv')
plt.rcParams.update({'font.family':FontProperties(fname='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc').get_name(),'font.size':10,'axes.unicode_minus':False,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'savefig.facecolor':'white'})

def row(s,a,sel,h):return M[(M.season==s)&(M.algorithm==a)&(M.selector==sel)&(M.horizon==h)].iloc[0]
def save(fig,name):
    fig.savefig(FIG/f'{name}.png',dpi=170,bbox_inches='tight');fig.savefig(FIG/f'{name}.pdf',bbox_inches='tight');plt.close(fig)

def coast(ax):
    for feat in LAND['features']:
        geom=feat['geometry'];polys=geom['coordinates'] if geom['type']=='MultiPolygon' else [geom['coordinates']]
        for poly in polys:
            for ring in poly:
                xy=np.asarray(ring);ax.plot(xy[:,0],xy[:,1],color='#303d4b',lw=.4)
    ax.set(xlim=(70,140),ylim=(15,55),xticks=[70,100,130],yticks=[20,35,50]);ax.set_aspect(1/np.cos(np.deg2rad(35)))
LAND=json.loads((ROOT.parents[1]/'v4_realdata_ERA5/data/ne_110m_land.geojson').read_text())

def figures():
    fig,ax=plt.subplots(figsize=(9,4),layout='constrained');x=np.arange(4)
    for offset,phase,label,color in [(-.18,'development','验证选参前的训练窗','#6999bd'),(.18,'final','最终训练窗（训练+验证）','#a43d57')]:
        vals=[int(RANKS[(RANKS.season==s)&(RANKS.phase==phase)].iloc[0]['rank']) for s in SEASONS];b=ax.bar(x+offset,vals,.34,label=label,color=color);ax.bar_label(b,padding=3)
    for r in [8,16,24]:ax.axhline(r,ls=':',color='#999',lw=.8);ax.text(3.65,r,f'r={r}',fontsize=8,va='center')
    ax.set(xticks=x,xticklabels=[ZH[s] for s in SEASONS],ylim=(0,41),ylabel='ER3 rank');ax.legend();save(fig,'01_ranks')
    fig,axs=plt.subplots(2,4,figsize=(13,7),layout='constrained')
    for j,s in enumerate(SEASONS):
        for i,h in enumerate([6,24]):
            ax=axs[i,j]
            for a,marker,color in [('cpca_ls','o','#a43d57'),('eof','s','#287b91')]:ax.plot(range(4),[row(s,a,sel,h).weighted_RMSE_K for sel in SELECTORS],marker+'-',color=color,label=AN[a])
            ax.axhline(row(s,'persistence','baseline',h).weighted_RMSE_K,color='#333',ls='--',label='持续性')
            ax.axhline(row(s,'background','baseline',h).weighted_RMSE_K,color='#aaa',ls=':',label='仅背景')
            ax.set(xticks=range(4),xticklabels=['8','16','24','ER3'],title=f'{ZH[s]} · {h}h',ylabel='加权 RMSE（K）',xlabel='rank 规则');ax.grid(alpha=.15)
    axs[0,0].legend(fontsize=8);save(fig,'02_rank_rmse')
    fig,axs=plt.subplots(1,2,figsize=(12,4.5),layout='constrained')
    for ax,h in zip(axs,[6,24]):
        for offset,a,col in [(-.12,'cpca_ls','#a43d57'),(.12,'eof','#287b91')]:
            z=[row(s,a,'ER3',h) for s in SEASONS];y=np.array([q.skill_vs_persistence for q in z]);lo=np.array([q.skill_lo for q in z]);hi=np.array([q.skill_hi for q in z]);ax.errorbar(x+offset,y,yerr=[y-lo,hi-y],fmt='o',capsize=4,color=col,label=AN[a])
        ax.axhline(0,color='#333',lw=1);ax.set(xticks=x,xticklabels=SEASONS,title=f'ER3 · {h}h',ylabel='相对持续性 skill');ax.grid(axis='y',alpha=.2);ax.legend()
    save(fig,'03_skill_intervals')
    fig,axs=plt.subplots(2,2,figsize=(11,8),layout='constrained')
    for i,a in enumerate(ALGS):
        for j,h in enumerate([6,24]):
            ax=axs[i,j]
            for off,sel in [(-.22,'r8'),(0,'r16'),(.22,'r24')]:
                q=PAIRS[(PAIRS.algorithm==a)&(PAIRS.horizon==h)&(PAIRS.comparator==sel)].set_index('season').loc[SEASONS];y=q.RMSE_reduction_pct.to_numpy();ax.errorbar(x+off,y,yerr=[y-q.reduction_lo.to_numpy(),q.reduction_hi.to_numpy()-y],fmt='o',capsize=3,label='ER3 vs '+sel,color=COL[sel])
            ax.axhline(0,color='#333',lw=1);ax.set(xticks=x,xticklabels=SEASONS,title=f'{AN[a]} · {h}h',ylabel='ER3 的 RMSE 降幅（%）');ax.grid(alpha=.15);ax.legend(fontsize=8)
    save(fig,'04_rank_gain')
    fig,axs=plt.subplots(1,2,figsize=(12,4.5),layout='constrained')
    for ax,a in zip(axs,ALGS):
        for k,sel in enumerate(SELECTORS):
            vals=[REP[(REP.season==s)&(REP.algorithm==a)&(REP.selector==sel)].iloc[0].weighted_R2 for s in SEASONS];ax.bar(x+(k-1.5)*.19,vals,.19,color=COL[sel],label=sel)
        ax.set(xticks=x,xticklabels=SEASONS,title=AN[a]+' · 全部336个测试小时',ylabel='留出表示加权 R²');ax.axhline(0,color='#333',lw=.8);ax.legend(ncol=2)
    save(fig,'05_representation')
    fig,axs=plt.subplots(1,2,figsize=(12,4.6),layout='constrained')
    labels=[s+'\n'+AN[a] for s in SEASONS for a in ALGS]
    for ax,h in zip(axs,[6,24]):
        zz=[DECOMP[(DECOMP.season==s)&(DECOMP.algorithm==a)&(DECOMP.selector=='ER3')&(DECOMP.horizon==h)].iloc[0] for s in SEASONS for a in ALGS];rr=np.array([q.representation_MSE for q in zz]);dy=np.array([q.dynamics_MSE for q in zz]);xx=np.arange(8)
        ax.bar(xx,rr,color='#6999bd',label='空间表示误差');ax.bar(xx,dy,bottom=rr,color='#e0a247',label='系数预测误差');ax.set(xticks=xx,xticklabels=labels,title=f'ER3 · {h}h · 未加权正交分解',ylabel='MSE（K²）');ax.tick_params(axis='x',labelsize=8);ax.legend(fontsize=8)
    save(fig,'06_error_decomposition')
    fig,axs=plt.subplots(2,4,figsize=(13,7),layout='constrained')
    for j,s in enumerate(SEASONS):
        for i,h in enumerate([6,24]):
            ax=axs[i,j]
            for a,sel,col,label in [('persistence','baseline','#333','持续性'),('cpca_ls','ER3','#a43d57','CPCA+LS'),('eof','ER3','#287b91','EOF')]:
                q=LOSS[(LOSS.season==s)&(LOSS.algorithm==a)&(LOSS.selector==sel)&(LOSS.horizon==h)].copy();q['day']=pd.to_datetime(q.origin_unix,unit='s',utc=True).dt.floor('D');daily=q.groupby('day').weighted_MSE_K2.mean();ax.plot(np.arange(1,len(daily)+1),np.sqrt(daily),'o-',ms=3,color=col,label=label)
            ax.set(title=f'{ZH[s]} · {h}h',xlabel='测试起点日序号',ylabel='当日起点 RMSE（K）');ax.grid(alpha=.15)
    axs[0,0].legend(fontsize=8);save(fig,'07_daily')
    fig,axs=plt.subplots(2,4,figsize=(13,7.6),sharey=True,layout='constrained')
    for j,s in enumerate(SEASONS):
        for i,h in enumerate([6,24]):
            ax=axs[i,j]
            for a,sel,col,label in [('persistence','baseline','#333','持续性'),('cpca_ls','ER3','#a43d57','CPCA+LS'),('eof','ER3','#287b91','EOF')]:
                q=LEVEL[(LEVEL.season==s)&(LEVEL.algorithm==a)&(LEVEL.selector==sel)&(LEVEL.horizon==h)].sort_values('pressure_hpa');ax.plot(q.weighted_RMSE_K,q.pressure_hpa,'o-',ms=3,color=col,label=label)
            ax.set(title=f'{ZH[s]} · {h}h',xlabel='加权 RMSE（K）');ax.grid(alpha=.15)
    axs[0,0].invert_yaxis();axs[0,0].set_ylabel('气压 hPa');axs[1,0].set_ylabel('气压 hPa');axs[0,0].legend(fontsize=8);save(fig,'08_pressure')
    for h in [6,24]:
        fig,axs=plt.subplots(4,2,figsize=(9,11),layout='constrained');arrays=[]
        for s in SEASONS:
            z=np.load(ROOT/'results'/s/'spatial_errors.npz');b=z[f'persistence__h{h}_sse'];arrays.extend([1-z[a+f'__ER3__h{h}_sse']/b for a in ALGS])
        low=min(-1,float(np.floor(min(v.min() for v in arrays))));norm=TwoSlopeNorm(vmin=low,vcenter=0,vmax=1)
        for i,s in enumerate(SEASONS):
            for j,a in enumerate(ALGS):
                ax=axs[i,j];im=ax.pcolormesh(np.arange(70,140.01,.25),np.arange(15,55.01,.25),arrays[i*2+j],cmap='RdBu',norm=norm,rasterized=True,shading='auto');coast(ax);ax.set_title(f'{ZH[s]} · {AN[a]} · {h}h')
        fig.colorbar(im,ax=axs.ravel().tolist(),shrink=.65,label='局地相对持续性 skill（12层合计）');save(fig,f'09_spatial_skill_{h}h')
    for s in SEASONS:
        z=np.load(ROOT/'results'/s/'snapshot.npz');fig,axs=plt.subplots(2,4,figsize=(13,6.2),layout='constrained');errlim=max(float(np.max(np.abs(z[k]))) for k in z.files if 'error' in k);norm=TwoSlopeNorm(vmin=-errlim,vcenter=0,vmax=errlim)
        for i,level in enumerate([200,500]):
            fields=[z[f'truth_{level}'],z[f'persistence_error_{level}'],z[f'cpca_ls_error_{level}'],z[f'eof_error_{level}']]
            for j,v in enumerate(fields):
                ax=axs[i,j];kwargs=dict(cmap='viridis') if j==0 else dict(cmap='RdBu_r',norm=norm)
                im=ax.pcolormesh(z['longitude'],z['latitude'],v,shading='auto',rasterized=True,**kwargs);coast(ax);ax.set_title(f'{level} hPa · '+['实际温度','持续性误差','ER3 CPCA误差','ER3 EOF误差'][j],fontsize=10);fig.colorbar(im,ax=ax,fraction=.045,pad=.02,label='K')
        save(fig,f'10_snapshot_{s}')

class Report(base.Report):
    def write(self):
        name='ERA5_四季样本外回测_ER3与固定rank'
        (OUT/f'{name}.md').write_text('\n'.join(self.md),encoding='utf8')
        def foot(canvas,doc):
            canvas.setFont('Latin',7);canvas.setFillColor(colors.HexColor('#61727a'));canvas.drawString(15*mm,10*mm,'ERA5 East Asia | chronological backtest | 2026-11-02');canvas.drawRightString(195*mm,10*mm,str(doc.page))
        doc=SimpleDocTemplate(str(OUT/f'{name}.pdf'),pagesize=A4,leftMargin=15*mm,rightMargin=15*mm,topMargin=14*mm,bottomMargin=17*mm,title='ERA5 四季样本外回测 ER3与固定rank',author='ERA5 experiment pipeline');doc.build(self.story,onFirstPage=foot,onLaterPages=foot)
        print(OUT/f'{name}.pdf')

def report():
    d=Report();d.title('ERA5 四季样本外回测\nER3 与固定 rank 8、16、24')
    d.p('实验日期：2026-11-02。四季分别建模；CPCA+联合LS与EOF使用相同的逐因子ridge AR候选家族。全部结果来自本次重新训练及真实测试评分。没有下载新数据，也没有复用整季拟合的背景、rank或空间基。')
    d.h('主要发现')
    d.p('训练+验证期重估后的 ER3 rank 为春21、夏34、秋35、冬32。6h预测中所有32个模型均未超过持续性。24h时，ER3的秋季CPCA/EOF以及冬季EOF的点估计超过持续性；冬季EOF区间跨零，不能据此认定稳定优势。')
    d.p('相对固定r=24，ER3在夏、秋、冬的两种表示及两个跨度均降低RMSE：6h降幅4.16%–8.12%，24h降幅0.55%–2.55%。春季ER3选21阶，与24阶各有胜负。因此本轮支持“部分季节的ER3选阶优于较小的固定rank”，不支持“ER3预测在所有季节都优于持续性”。')
    d.table(['季节','ER3 r','CP 6h','EOF 6h','持续性6h','CP 24h','EOF 24h','持续性24h'],[[s,int(RANKS[(RANKS.season==s)&(RANKS.phase=='final')].iloc[0]['rank'])]+[f'{row(s,a,sel,h).weighted_RMSE_K:.3f}' for h in [6,24] for a,sel in [('cpca_ls','ER3'),('eof','ER3'),('persistence','baseline')]] for s in SEASONS],[.8,.6,1,1,1.1,1,1,1.1])
    d.p('表内单位K，均为纬度面积加权RMSE，越小越好。所有方法使用同一测试起点、目标时刻、空间网格和12个气压层。完整结果及检验文件见本报告末尾。')
    d.p('评价性质：历史季节已用于此前描述性分析，本次属于严格按时间顺序重新训练的回顾性样本外评估；每季只测末两周，四季也不是四个独立年度重复。')
    d.page();d.h('1. 数据、时间切分和滚动规则')
    d.table(['季节','训练','验证','测试'],[[s['season'],s['start']+'—'+s['train_end'],str(pd.Timestamp(s['train_end'])+pd.Timedelta(days=1))[:10]+'—'+s['val_end'],str(pd.Timestamp(s['val_end'])+pd.Timedelta(days=1))[:10]+'—'+s['test_end']] for s in P['seasons']],[.7,2.2,2.2,2.2])
    d.p('日期均为UTC全天。东亚15–55°N、70–140°E，0.25°逐小时温度，161×281×12=542892个空间单元；压力100/125/150/175/200/225/250/300/350/400/450/500 hPa。所有源文件SHA-256与原审计记录匹配，坐标、时间、expver=1与有限值均核验。')
    d.p('每季测试336小时。起点从测试首日00 UTC开始，每6小时一次，同时预测6h和24h；为使两个跨度使用共同起点，最后起点为测试倒数第二日18 UTC，共52个起点。留出表示使用全部336个测试小时。春季验证期7天、24个共同起点；其他季验证期14天、52个共同起点。')
    d.p('春季仅使用连续的2025年4–5月，不使用后来的2026年3月预测2025年5月，因此训练量较少。2026年4月没有纳入本轮。测试开始前用训练+验证重估一次全部参数，随后固定背景、rank、空间基、AR系数；每个起点仅更新已经实现的观测系数历史。')
    d.h('2. 训练期选阶与预处理')
    d.p('逐位置用训练数据拟合截距、实际时间线性项、24h与12h正余弦，共六项背景。测试期直接沿训练时间坐标外推；不在测试期重估均值或趋势。CPCA/EOF拟合均不加权，评分以cos(latitude)加权、气压层等权。')
    d.p('ER3固定alpha=.05、H=24、三比值确认和pairTol=.1。八个有效T各生成99999个GOE校准样本，阈值使用排序后第5000个比值。完整求各lag双侧谱，搜索全部可用于三比值确认的正谱候选；所有分支均在搜索边界前确认。GOE参考校准不提供ERA5相关误差下的整体名义误报保证。')
    d.page();d.h('3. 本轮重新选出的 rank')
    d.fig('01_ranks','图1。训练期选阶用于验证；训练+验证期重新选阶用于最终测试。固定8、16、24始终保持不变。',maxh=90)
    d.table(['季节','阶段','小时 n','有效 T','ER3 r','阈值 xi','停止lag'],[[q.season,'训练' if q.phase=='development' else '训练+验证',q.n,q['T'],q['rank'],f'{q.xi:.8f}',q.stop_lag] for _,q in RANKS.iterrows()],[.8,1.2,1,1,1,1.5,1])
    d.p('同一训练窗内两种表示共用ER3 rank。每种表示先估计所需最大rank的基底，再截取嵌套前缀；CPCA每个rank独立重新求联合LS系数。相同rank并不代表CPCA与EOF具有相同空间参数自由度。')
    d.h('4. 时间预测模型与验证选择')
    d.p('对每个季节、表示方法、rank规则，在p∈{1,24}、ridge∈{0.0001,0.001,0.01}中选择一组参数，最小化6h和24h验证加权MSE的平均值。每个因子单独标准化并拟合AR，标准化参数仅来自训练数据；多步预测递推，未来真实系数不进入递推。')
    d.p('验证期AR根模≥1的候选按预定规则排除。最终重拟合后，夏季EOF的r8、r24与ER3模型最大根模为1.000277，出现轻微不稳定；按冻结协议保留并明确记录，未依据测试成绩换参数或裁剪根。全部24h预测有限。这限制长期外推解释，也提示后续应在独立开发中检验稳定性约束。')
    d.page();d.h('5. 各 rank 的预测误差')
    d.fig('02_rank_rmse','图2。两种表示在四季、两个跨度的加权RMSE；虚线为持续性，点线为训练背景外推。ER3横坐标代表各季自适应rank。',maxh=155)
    d.p('较高rank通常能减少表示损失，但预测效果还受到AR选参和时间动力学影响。这里比较的是采用相同验证规则的完整预测流程；不同rank可能选择不同p/ridge，因此差异并非固定预测器参数下的纯rank效应。春季EOF的r24选AR(1)，ER3选AR(24)，应据此解释其交叉表现。')
    d.page();d.h('6. 是否优于持续性')
    d.fig('03_skill_intervals','图3。skill=1−SSE模型/SSE持续性；正值更好。误差条为72h时间块配对bootstrap的95%描述性区间。',maxh=105)
    d.table(['季节','方法','24h skill','95%块区间'],[[s,AN[a],f'{row(s,a,"ER3",24).skill_vs_persistence:.3f}',f'[{row(s,a,"ER3",24).skill_lo:.3f}, {row(s,a,"ER3",24).skill_hi:.3f}]'] for s in SEASONS for a in ALGS],[1,1.3,1,2])
    d.p('秋季CPCA/EOF的24h MSE分别比持续性低10.50%/10.43%；冬季EOF点估计低9.09%，但区间跨零。秋季CPCA区间下界约0.0004，也十分接近零。这些短窗口区间不应被包装为跨年稳定优势或多重检验校正后的显著性。')
    d.p('采用52个起点的面积加权损失作配对单位；循环移动块长度12个起点=72h、重复2000次、种子20261102。区间条件于已拟合模型，不包含重新选阶和拟合的不确定性。空间网格未被当作独立样本。')
    d.page();d.h('7. ER3 相对固定 rank 的预测差距')
    d.fig('04_rank_gain','图4。正值表示ER3的RMSE低于对应固定rank。误差条采用同一组配对时间块；完整48组对比保存在paired_rank_comparison.csv。',maxh=170)
    d.p('夏、秋、冬在ER3对r24的12个“季节×方法×跨度”比较中点估计均改善。6h改善更大，但所有6h模型仍输给持续性。相对低rank的改善与相对持续性的优势是两个不同结论。')
    d.page();d.h('8. ER3 与 r=24 的详细差距')
    d.table(['季节','方法','跨度','ER3 RMSE','r24 RMSE','RMSE降幅%','95%区间%'],[[q.season,AN[q.algorithm],f'{q.horizon}h',f'{q.ER3_RMSE_K:.3f}',f'{q.fixed_RMSE_K:.3f}',f'{q.RMSE_reduction_pct:.2f}',f'[{q.reduction_lo:.2f}, {q.reduction_hi:.2f}]'] for q in PAIRS[PAIRS.comparator=='r24'].itertuples()],[.7,1.1,.7,1,1,1.1,1.8])
    d.p('降幅定义为100×(1−RMSE_ER3/RMSE_r24)。负值保留。春季ER3 rank=21，较r24更低；其CPCA 6h较差，24h略好；EOF 6h略好，24h较差，后几项区间多跨零。')
    d.page();d.h('9. 留出表示：空间字典能迁移多少')
    d.fig('05_representation','图5。固定训练字典、使用目标温度求系数的336小时留出表示。它是表示成绩，不是未来预测成绩。',maxh=100)
    d.table(['季节','ER3 r','CP R²W','EOF R²W','CP RMSE/K','EOF RMSE/K'],[[s,int(REP[(REP.season==s)&(REP.selector=='ER3')].iloc[0]['rank'])]+[f'{REP[(REP.season==s)&(REP.algorithm==a)&(REP.selector=="ER3")].iloc[0][metric]:.3f}' for metric in ['weighted_R2','weighted_RMSE_K'] for a in ALGS] for s in SEASONS],[.8,.8,1.2,1.2,1.3,1.3])
    d.p('R²W的分母是目标温度减训练背景后的能量，未使用测试期拟合的背景。EOF总体留出表示更好，但同rank的CPCA空间结构更受约束。由于拟合为未加权LS，不能把加权表示误差严格称为所有加权预测误差的下界。')
    d.page();d.h('10. 误差来源：相同预测目标上的分解')
    d.fig('06_error_decomposition','图6。相同52×2个预测目标上，未加权总MSE=空间表示MSE+系数预测MSE。分解只作事后解释，没有改动模型或选择规则。',maxh=110)
    z=DECOMP[(DECOMP.selector=='ER3')&(DECOMP.horizon==6)]
    d.p(f'ER3的6h未加权误差中，空间表示项占比为{100*z.unweighted_representation_fraction.min():.1f}%–{100*z.unweighted_representation_fraction.max():.1f}%。这说明6h的劣势很大程度来自低维空间重建舍弃的部分，而不只是AR没有准确预测系数。持续性保留当前完整温度场，因此短跨度很有竞争力。')
    d.p('分解方式：目标异常y的训练字典LS投影为Vf，预测为Vfhat；y−Vfhat=(y−Vf)+V(f−fhat)。未加权下两项正交，交叉项数值接近零。面积加权下交叉项不一定为零，error_decomposition.csv已完整保留该项，并核验三项之和等于主评分。不能直接相减不同目标集合的表示RMSE和预测RMSE。')
    d.p('后续值得独立研究：在冻结字典预测上加入未表示残差的持续项/衰减项，或用联合ridge VAR预测因子。但本轮没有根据测试结果追加这些模型，当前报告只呈现事先固定的实验。')
    d.page();d.h('11. 逐日误差与气压层差异')
    d.fig('07_daily','图7。按预测起点日聚合的RMSE。覆盖13个起点日，24h目标延伸到测试第14天；某些日子的增益不能替代全窗口评价。',maxh=160)
    d.page();d.h('12. 气压层上的预测误差')
    d.fig('08_pressure','图8。12个气压层单独计分，层内按纬度面积加权。压力轴上小下大；表中总体评分各层等权。',maxh=180)
    for h in [6,24]:
        d.page();d.h(f'13. 空间位置上的 {h}h skill')
        d.fig(f'09_spatial_skill_{h}h',f'图9-{h}h。12层误差平方合计后计算每个经纬度格点的skill；同一图使用统一色标，所有负值均保留。色标零点两侧分别线性缩放。',maxh=220)
    for s in SEASONS:
        d.page();d.h(f'14. {ZH[s]}：完整预测表')
        rows=[]
        for a in ALGS:
            for sel in SELECTORS:
                q6=row(s,a,sel,6);q24=row(s,a,sel,24);rows.append([AN[a],sel,int(q6['rank']),f'{q6.weighted_RMSE_K:.3f}',f'{q24.weighted_RMSE_K:.3f}',f'{q6.skill_vs_persistence:.3f}',f'{q24.skill_vs_persistence:.3f}'])
        for a,label in [('persistence','持续性'),('seasonal24','24h季节朴素'),('background','背景')]:
            q6=row(s,a,'baseline',6);q24=row(s,a,'baseline',24);rows.append([label,'—','—',f'{q6.weighted_RMSE_K:.3f}',f'{q24.weighted_RMSE_K:.3f}',f'{q6.skill_vs_persistence:.3f}',f'{q24.skill_vs_persistence:.3f}'])
        d.table(['方法','rank规则','r','RMSE6h','RMSE24h','skill6h','skill24h'],rows,[1.6,1,.5,1,1,1,1])
        d.p('在24h跨度，24h季节朴素预测X(t+h−24)恰好等于当前温度X(t)，因此它与持续性数值相同。这是定义导致的恒等关系，不是重复运行错误。完整MAE、背景skill、参数和逐起点损失另存CSV。')
        z=np.load(ROOT/'results'/s/'snapshot.npz');timestamp=str(pd.to_datetime(int(z['target_unix']),unit='s',utc=True))
        d.fig(f'10_snapshot_{s}',f'图10-{s}。固定选测试第7天00 UTC起点的24h预测，目标{timestamp}。误差=预测−实际，红色偏暖、蓝色偏冷；示例日期按固定日序选择，未按误差筛选。',maxh=100)
    d.page();d.h('15. 验证选择的全部参数')
    d.table(['季节','方法','rank规则','最终r','AR p','ridge'],[[q.season,AN[q.algorithm],q.selector,q.final_rank,q.ar_order,f'{q.ridge:g}'] for q in PARAMS.itertuples()],[.8,1.1,1,.8,.8,1])
    d.page();d.h('16. 核验、文件入口和复现')
    audit=json.loads((ROOT/'validation/independent_checks.json').read_text());diag=json.loads((ROOT/'validation/error_decomposition.json').read_text())
    d.table(['核验','结果'],[
        ['完整实验','4季、32个最终模型、88行主评分、4576行逐起点损失、192个验证候选、48组ER3配对比较'],
        ['ER3独立重放','NumPy重放8个训练窗、24lag双侧计数与停止规则；GOE第5000顺序统计量核对通过'],
        ['训练背景','独立对原始温度抽样行重新OLS，检查训练截止及背景外推参考'],
        ['AR与因果性','独立增广最小二乘核验ridge系数；逐步递推核验；扰动起点之后观测不改变该起点预测'],
        ['全场评分','全空间直接误差与二次型评分一致；逐起点/气压层/空间图重新汇总一致'],
        ['误差分解','加权三项之和等于主MSE；未加权交叉项接近零'],
        ['结果状态',audit['status']+'；'+diag['status']]
    ],[1.2,4.8])
    d.p('主要文件（相对backtest目录）：protocol.json冻结实验口径；tables/forecast_metrics.csv主评分；tables/paired_rank_comparison.csv全部固定rank差距；tables/representation_metrics.csv留出表示；tables/selected_parameters.csv参数；tables/origin_losses.csv逐起点损失；tables/error_decomposition.csv误差来源。')
    d.p('results/<season>/development与final保存模型及选阶路径；forecast_factors.npz保存所有起点预测系数、历史系数和AR参数；spatial_errors.npz保存误差图所需的平方误差和；sample_predictions.npz保存抽样温度预测。validation/保存独立核验与SHA-256清单；logs/保存运行日志。')
    d.p('复现命令见../README.md。按freeze_protocol.py→prepare_data.py→bt_calibrate/bt_fit→score_backtest.py→collect_validate.py→error_diagnostics.py→build_report.py执行。已有训练缓存只用于相同协议；若改变配置，应新建实验目录，避免覆盖当前测试记录。')
    d.p('研究范围：本轮预测对象是ERA5再分析序列；没有实时数据可用性约束或数值天气预报基线，不能据此宣称业务天气预报优越。未补更长历史、未进行跨年度四季确认。所有局限、负skill和重拟合后轻微不稳定均明确保留。')
    d.md.append('直接下载：[主评分CSV](../tables/forecast_metrics.csv) · [ER3与固定rank配对CSV](../tables/paired_rank_comparison.csv) · [独立核验JSON](../validation/independent_checks.json) · [实验配置](../protocol.json)\n')
    d.write()

if __name__=='__main__':figures();report()
