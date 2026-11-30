"""Visual report for Log-ER alpha sensitivity, early minima, and all lags."""
from pathlib import Path
import json,math,sys
import numpy as np
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages
from scipy.io import loadmat
import build_report as br
from reportlab.platypus import SimpleDocTemplate
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.lib import colors

ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'loger_ratio_alpha';FIG=OUT/'figures';REPORT=OUT/'reports';ATLAS=OUT/'atlas'
for folder in [FIG,REPORT,ATLAS]:folder.mkdir(exist_ok=True)
SEASONS=['DJF','MAM','JJA','SON'];ALPHAS=[.01,.05,.1,.2]
AC=['#4267a5','#25333c','#dd8b28','#ba4663'];SIDES=['upper','lowerMagnitude'];SC=['#277f80','#b44e62']
plt=br.plt
# Use true TrueType fonts for searchable, portable standalone PDFs. The
# system Noto TTC contains CFF outlines which Matplotlib may tag as Type42.
plt.rcParams.update({'font.family':['DejaVu Sans','Droid Sans Fallback'],'pdf.fonttype':42})

def load():
    ranks=pd.read_csv(OUT/'tables/rank_summary.csv');cal=pd.read_csv(OUT/'tables/calibration_summary.csv');diag=pd.read_csv(OUT/'tables/ratio_diagnostics_lag24.csv');paths=pd.read_csv(OUT/'tables/all_lag_paths.csv')
    arrays={s:np.load(OUT/f'results/{s}_ratios.npz') for s in SEASONS}
    return ranks,cal,diag,paths,arrays

def save(fig,name):
    fig.savefig(FIG/f'{name}.png',dpi=190,bbox_inches='tight');fig.savefig(FIG/f'{name}.pdf',bbox_inches='tight');plt.close(fig)

def ratio_figure(s,arr,diag):
    fig,axs=plt.subplots(2,3,figsize=(14,8.3),layout='constrained')
    fig.suptitle(br.ZH[s]+' · lag 24：完整谱 / 前段 / 最小值附近',fontsize=16)
    for i,(edge,key) in enumerate(zip(SIDES,['ratio_plus','ratio_minus'])):
        Q=arr[key][:,23,:];n=Q.shape[1];j=np.arange(1,n+1);d=diag[(diag.season==s)&(diag.edge==edge)&np.isclose(diag.alpha,.05)].iloc[0]
        rg=int(d.rank_global);re=int(d.rank_prefix16);tail=(max(1,rg-24),min(n,rg+10))
        for col,ax in enumerate(axs[i]):
            for a,(alpha,color) in enumerate(zip(ALPHAS,AC)):
                q=Q[a];lw=1.8 if alpha==.05 else 1.2;ls='--' if alpha==.05 else '-'
                ax.plot(j,q,color=color,ls=ls,lw=lw,label=f'α={alpha:.2f}',alpha=.85)
            ax.set_xlabel('候选 rank j');ax.set_ylabel('Log-ER ratio q(j)');ax.grid(alpha=.15)
            if col==0:
                ax.set(xlim=(1,n),ylim=(0,1.045),title=('正侧' if i==0 else '负侧')+' · 完整搜索')
                ax.plot(rg,Q[1,rg-1],'*',ms=12,color=SC[i],zorder=5)
                ax.annotate(f'全局 min：j={rg}\nq={Q[1,rg-1]:.4f}',(rg,Q[1,rg-1]),xytext=(.53,.20),textcoords='axes fraction',arrowprops=dict(arrowstyle='->',color=SC[i]),fontsize=10,color=SC[i])
                ax.axvspan(1,64,color='#e5b754',alpha=.16)
            elif col==1:
                ylo=max(0,float(Q[:,:64].min())-.018);ax.set(xlim=(.5,64.5),ylim=(ylo,1.007),title='前64个候选（显示窗口）',xticks=[1,8,16,32,48,64])
                q=Q[1];loc=np.flatnonzero((q[1:63]<q[:62])&(q[1:63]<q[2:64]))+2
                ax.scatter(loc,q[loc-1],s=23,facecolors='none',edgecolors='#68777b',zorder=4,label='内部局部 min（α=.05）')
                ax.plot(re,q[re-1],'D',color='#db9c2f',ms=7,zorder=6)
                ax.annotate(f'前16 min：{re}\nq={q[re-1]:.4f}',(re,q[re-1]),xytext=(.35,.16),textcoords='axes fraction',arrowprops=dict(arrowstyle='->',color='#956a21'),fontsize=9)
                ax.axvline(16,color='#db9c2f',ls=':',lw=.8)
            else:
                ax.set(xlim=tail,ylim=(0,1.045),title='尾部最小值附近（放大）')
                for a,color in enumerate(AC):
                    r=int(np.argmin(Q[a]))+1;ax.plot(r,Q[a,r-1],'o',color=color,ms=4)
                ax.axvline(int(d.log_edge_crossing),color='#658b55',ls=':',lw=1,label='谱幅度跨过2的位置')
        axs[i,0].legend(fontsize=8,ncol=2,loc='lower left')
    return fig

def make_figures(ranks,cal,diag,paths,arrays):
    for s in SEASONS:save(ratio_figure(s,arrays[s],diag),f'ratio_{s}')
    fig,axs=plt.subplots(2,4,figsize=(14,7),layout='constrained')
    for col,s in enumerate(SEASONS):
        for row,(edge,key) in enumerate(zip(SIDES,['ratio_plus','ratio_minus'])):
            ax=axs[row,col];Q=arrays[s][key][:,23,:16];j=np.arange(1,17)
            for a,color in enumerate(AC):ax.plot(j,Q[a],color=color,lw=1.3,ls='--' if a==1 else '-',marker='.',ms=3,label=f'α={ALPHAS[a]:.2f}')
            q=Q[1];r=int(np.argmin(q))+1;ax.plot(r,q[r-1],'D',color='#db9c2f',ms=7)
            ax.annotate(f'前16 min = {r}',(r,q[r-1]),xytext=(.30,.08),textcoords='axes fraction',arrowprops=dict(arrowstyle='->'),fontsize=9)
            ax.set(title=s+(' 正侧' if row==0 else ' 负侧'),xticks=[1,4,8,12,16],xlim=(.5,16.5),ylim=(Q.min()-.015,1.005),xlabel='候选 j',ylabel='ratio');ax.grid(alpha=.15)
    axs[0,0].legend(fontsize=8,ncol=2,loc='upper left');save(fig,'early_first16')
    fig,axs=plt.subplots(2,2,figsize=(12,8),layout='constrained')
    for ax,s in zip(axs.flat,SEASONS):
        for edge,key,color,label in zip(SIDES,['ratio_plus','ratio_minus'],SC,['正侧','负侧']):
            q=arrays[s][key][1,23];j=np.arange(1,len(q)+1);best=np.minimum.accumulate(q)
            ax.step(j,best,where='post',color=color,label=label,lw=1.8)
            d=diag[(diag.season==s)&(diag.edge==edge)&np.isclose(diag.alpha,.05)].iloc[0];replacement=int(d.first_later_better_than_prefix16)
            ax.plot(replacement,best[replacement-1],'o',color=color,ms=5)
        ax.set(xscale='log',xlim=(1,1100),ylim=(0,1.02),xticks=[1,4,16,64,256,1024],xticklabels=[1,4,16,64,256,1024],title=s,xlabel='已经检查到的候选 rank j（log轴）',ylabel='截至 j 的最小 ratio');ax.legend();ax.grid(alpha=.15)
    save(fig,'running_minimum')
    fig,axs=plt.subplots(1,2,figsize=(12,4.7),layout='constrained')
    for s in SEASONS:
        q=cal[cal.season==s].sort_values('alpha');axs[0].plot(q.alpha,q.cT,'o-',label=s)
    axs[0].set(xticks=ALPHAS,xlabel='α',ylabel='校准 ridge / 门槛 cT',title='α增大，cT降低');axs[0].legend(ncol=2);axs[0].grid(alpha=.2)
    matrix=np.array([[int(ranks[(ranks.season==s)&np.isclose(ranks.alpha,a)].iloc[0]['rank']) for a in ALPHAS] for s in SEASONS]);im=axs[1].imshow(matrix,cmap='Blues',vmin=990,vmax=1040,aspect='auto')
    for i in range(4):
        for j in range(4):axs[1].text(j,i,str(matrix[i,j]),ha='center',va='center',fontsize=14,color='white' if matrix[i,j]>1019 else '#102c44')
    axs[1].set(xticks=np.arange(4),xticklabels=ALPHAS,yticks=np.arange(4),yticklabels=SEASONS,xlabel='α',title='完整谱最终 rank');fig.colorbar(im,ax=axs[1],fraction=.04,label='rank')
    save(fig,'alpha_summary')
    fig,axs=plt.subplots(1,2,figsize=(12,4.8),layout='constrained');Q=arrays['SON']['ratio_plus'][:,23,:];j=np.arange(1,Q.shape[1]+1)
    for a,color in enumerate(AC):axs[0].plot(j,Q[a],'.-',color=color,label=f'α={ALPHAS[a]:.2f}',ms=6,lw=1.4)
    axs[0].set(xlim=(1002,1009),ylim=(.25,1.02),xticks=np.arange(1002,1010),xlabel='候选 j',ylabel='ratio',title='SON正侧：竞争位置1005与1006');axs[0].legend();axs[0].grid(alpha=.15)
    for jj,color in [(1005,'#277f80'),(1006,'#b44e62')]:axs[1].plot(ALPHAS,Q[:,jj-1],'o-',color=color,label=f'j={jj}')
    axs[1].set(xticks=ALPHAS,xlabel='α',ylabel='ratio',title='α=.2 时最小值换到1006');axs[1].legend();axs[1].grid(alpha=.15);save(fig,'son_switch')
    fig,axs=plt.subplots(2,2,figsize=(12,7.8),layout='constrained')
    for ax,s in zip(axs.flat,SEASONS):
        for a,color in zip(ALPHAS,AC):
            p=paths[(paths.season==s)&np.isclose(paths.alpha,a)].sort_values('lag');ax.plot(p.lag,p.rPlus,color=color,lw=1.4,label=f'α={a:.2f} 正');ax.plot(p.lag,p.rMinus,color=color,lw=1.0,ls='--')
        ax.set(title=s,xlabel='lag（小时）',ylabel='分支计数',xticks=[1,6,12,18,24]);ax.grid(alpha=.15)
    axs[0,0].legend(ncol=2,fontsize=8,loc='lower left');save(fig,'alpha_lag_paths')

def make_atlas(arrays):
    """All 24 lags, both edges, alpha=.05, first64 display only."""
    with PdfPages(REPORT/'LogER_四季逐lag前段ratio图册.pdf') as pdf:
        for s in SEASONS:
            for start in [0,6,12,18]:
                fig,axs=plt.subplots(3,2,figsize=(11.7,12.5),layout='constrained');fig.suptitle(f'{br.ZH[s]} · α=0.05 · lag {start+1}–{start+6}\n前64候选显示窗口；圆点为前64最小值；全局位置见各面板文字',fontsize=14)
                for h,ax in zip(range(start,start+6),axs.flat):
                    texts=[]
                    for key,col,label in [('ratio_plus',SC[0],'正'),('ratio_minus',SC[1],'负')]:
                        q=arrays[s][key][1,h];j=np.arange(1,65);r=int(np.argmin(q[:64]))+1;g=int(np.argmin(q))+1
                        ax.plot(j,q[:64],color=col,lw=1.3,label=label+'侧');ax.plot(r,q[r-1],'o',color=col,ms=5);texts.append(f'{label}: 前64 min={r}, 全局 min={g}')
                    low=min(arrays[s][k][1,h,:64].min() for k in ['ratio_plus','ratio_minus']);ax.set(xlim=(.5,64.5),ylim=(max(0,low-.018),1.007),title=f'lag {h+1}',xticks=[1,16,32,48,64],xlabel='候选 j',ylabel='ratio');ax.grid(alpha=.15);ax.legend(fontsize=8,loc='lower right')
                    ax.text(.03,.06,'\n'.join(texts),transform=ax.transAxes,fontsize=8,bbox=dict(facecolor='white',edgecolor='none',alpha=.75))
                name=f'{s}_lags_{start+1:02d}_{start+6:02d}';fig.savefig(ATLAS/f'{name}.png',dpi=150,bbox_inches='tight');pdf.savefig(fig);plt.close(fig)
    lines=['# 四季逐 lag 前段 ratio 图册','α=0.05，显示前64个候选。显示范围不是实际搜索上限；实际rank使用完整谱。圆点为各侧前64范围最小值，面板内另标完整谱全局最小值。','[完整图册 PDF](reports/LogER_四季逐lag前段ratio图册.pdf)']
    for s in SEASONS:
        for start in [0,6,12,18]:lines += [f'## {s}：lag {start+1}–{start+6}',f'![{s} lags {start+1}-{start+6}](atlas/{s}_lags_{start+1:02d}_{start+6:02d}.png)']
    (OUT/'逐lag图册.md').write_text('\n\n'.join(lines)+'\n')

def report(ranks,cal,diag,paths,arrays):
    br.FIG=FIG;d=br.Report();d.title('Log-ER：ratio 曲线与 α 敏感性')
    d.p('对象：ERA5 东亚四季 DJF、MAM、JJA、SON。按前一轮约定，主结果搜索完整谱的全部T−1个相邻比值。数据、背景处理、24个lag、配对阈值0.1及终端max规则均保持不变。本次复用已有完整谱与校准池，没有重算特征值或新增随机模拟。')
    d.h('1. 主要结果')
    d.table(['季节','α=.01','α=.05（原值）','α=.10','α=.20'],[[s]+[int(ranks[(ranks.season==s)&np.isclose(ranks.alpha,a)].iloc[0]['rank']) for a in ALPHAS] for s in SEASONS],[1.2,1,1.6,1,1])
    d.p('α=.01、.05、.10的最终rank一致；α=.20只有秋季SON从1005变为1006。所有16组设置均在lag24终端聚合，没有提前通过双侧配对。调大α没有把当前完整谱Log-ER从约1000的尾部最小值移回前段。')
    d.p('ratio在前段确实存在较小值，但多数只是局部或前缀最小值，远高于尾部全局最小值。原Log-ER定义要求全局argmin，不能在这些位置直接提前返回。若改成“第一个局部最小值”或“长时间不更新就停”，就需要定义并验证新的选择规则；本报告不把描述性前段低点当作新的正式rank。')
    d.fig('alpha_summary','图1。α增大时，校准的cT降低；最终rank几乎不变。右图显示的是完整谱选择结果。',maxh=96)
    d.page();d.h('2. α 怎样进入 Log-ER')
    d.p('原设置确实为α=.05。Log-ER使用 Lⱼ=log(max(1,xⱼ/2))，qⱼ=(Lⱼ₊₁+cT)/(Lⱼ+cT)。若首个L不超过cT则该侧返回0，否则取所有候选qⱼ的最小位置。α通过噪声校准分位数确定cT，不能直接把α当作ratio阈值，也不能使用ER3的GOE比值阈值来替代。')
    d.p('每季原校准文件含698个噪声统计量M：前499个用于校准，后199个是独立检查集。所有α共用前499个样本，k=ceil(500×(1−α))，cT=max(M排序后的第k个值，T^(−2/3)/2)。α=.01/.05/.10/.20的索引分别为495/475/450/400。后199个值未混入阈值选择。')
    d.table(['季节','cT(.01)','cT(.05)','cT(.10)','cT(.20)'],[[s]+[f'{cal[(cal.season==s)&np.isclose(cal.alpha,a)].iloc[0].cT:.8f}' for a in ALPHAS] for s in SEASONS],[1,1.5,1.5,1.5,1.5])
    d.p('16个设置的正下限均未激活。对固定的Lⱼ≥Lⱼ₊₁，有 ∂qⱼ/∂cT=(Lⱼ−Lⱼ₊₁)/(Lⱼ+cT)²≥0。因此增大α使cT下降时，各比值向下移动。前段L远大于cT，曲线几乎重叠；尾部L接近0，曲线变化明显。不同位置下降幅度不同，可使最小值换位，SON就是这种情况。')
    d.h('原有独立噪声检查集：只检查门槛开启')
    d.table(['季节','α=.01','α=.05','α=.10','α=.20'],[[s]+[f'{int(cal[(cal.season==s)&np.isclose(cal.alpha,a)].iloc[0].check_gate_open)}/199' for a in ALPHAS] for s in SEASONS],[1,1,1,1,1])
    d.p('上表是M>cT的次数，即任意lag首谱log门槛开启，不是完整rank选择器的最终误报率。校准分位数的顺序统计量95% Monte Carlo区间及门槛开启率Wilson区间见calibration_summary.csv。α=.01只有约5个校准上尾样本，应结合有限校准量理解。区间端点重放未改变本次各季最终rank，但这不是rank置信区间。')
    d.page();d.h('3. 怎么读“rank点跳出”的ratio图')
    d.p('后面四季图均固定lag24，因为本次所有设置都在这里输出最终rank。每季两行分别为正侧、负侧；三列分别显示全部候选、前64个候选和尾部最小值附近。彩色曲线是四个α；星号标α=.05全局最小值，菱形标前16最小值，空心圆标前64内严格局部最小值。')
    d.p('所有前段范围仅用于放大显示及描述，不是主估计器搜索上限。前段纵轴会缩放以看清差异；全谱与尾部图使用0–1的统一纵轴。很多前段α曲线几乎完全重叠，是数据的实际结果，并非漏画。j=1只能称端点低值，不是有左右邻点的内部局部最小值。')
    d.fig('early_first16','图2。前16个候选的进一步放大（lag24）。冬季正侧的前缀最小值在12；其余季节正侧在1；负侧在2或4。注意不同面板纵轴缩放。',maxh=157)
    for si,s in enumerate(SEASONS,1):
        d.page();d.h(f'4.{si} {br.ZH[s]}：完整谱与两处放大')
        d.fig(f'ratio_{s}',f'{s}的四组α ratio曲线。完整搜索都覆盖全部T−1个候选；前64和尾部窗口只作可视化。每侧的rank是对应ratio最小值位置，最终季节rank还需要双侧配对/终端规则。',maxh=161)
        sub=diag[(diag.season==s)&np.isclose(diag.alpha,.05)];d.table(['侧','前16 min位置','前16 ratio','全局位置','全局ratio','首次被后值超过'],[['正' if x.edge=='upper' else '负',int(x.rank_prefix16),f'{x.q_prefix16:.6f}',int(x.rank_global),f'{x.q_global:.6f}',int(x.first_later_better_than_prefix16)] for _,x in sub.iterrows()],[.7,1.1,1.2,1.1,1.2,1.5])
        if s=='SON':d.p('SON在α=.20时正侧全局最小值从1005换到1006；负侧保持1005。其他α下两侧同为1005，但谱幅度配对差仍远大于0.1，因此也不能在配对规则下接受。')
        else:d.p('四个α下终端两侧计数均不变。正侧和负侧计数不同，所以没有通过双侧配对，最终取两侧最大值。表内“首次被后值超过”表示第一次出现比前16最小ratio更小的候选位置。')
    d.page();d.h('5. 前段低点能否支持提前停止')
    d.fig('running_minimum','图7。α=.05时，截至每个候选j所见的最小ratio。前段最小值可维持很长一段，直到接近谱尾才被替换。横轴为对数轴；圆点是首次打破前16最小值的位置。',maxh=165)
    rows=[]
    for _,x in diag[np.isclose(diag.alpha,.05)].iterrows():rows.append([x.season,'正' if x.edge=='upper' else '负',int(x.first_interior_min64),int(x.rank_prefix16),int(x.first_later_better_than_prefix16),int(x.rank_global)])
    d.table(['季节','侧','首个内部局部min','前16最小值位置','首次后续更小值','全局min位置'],rows,[.8,.5,1.5,1.3,1.3,1.3])
    d.p('首个内部局部最小值并不等于旧rank。例如DJF正侧的首个局部低点在4，但前16最小值在12；SON负侧首个局部低点在2，但前16最小值在4。多数季节正侧在j=1已经很低，也不能用“先看到一个明显谷底”统一定义提前跳出。')
    d.p('前段图还能看到：一组起伏较明显的ratio之后进入接近1的平台，这是值得进一步研究的早停现象。但“平台”需要定义容差、连续长度及双侧/lag聚合规则；本次不事后设定这些参数。图中空心圈采用严格邻点比较，接近1处的极小起伏也会被标为局部min，不代表统计显著的谱间隙。')
    d.page();d.h('6. 秋季α=.20的最小值换位')
    d.fig('son_switch','图8。SON正侧：α=.01/.05/.10时q1005更小；α=.20时q1006更小，最终rank增至1006。',maxh=110)
    rows=[]
    Q=arrays['SON']['ratio_plus'][:,23,:]
    for i,a in enumerate(ALPHAS):rows.append([f'{a:.2f}',f'{Q[i,1004]:.6f}',f'{Q[i,1005]:.6f}',int(np.argmin(Q[i]))+1])
    d.table(['α','q1005','q1006','正侧全局min位置'],rows,[1,1.5,1.5,1.5])
    d.p('该变化发生在log变换的截断过渡附近。增加α降低cT，使Lⱼ₊₁=0处的比值下降更明显，最终超过原相邻位置。它没有产生前段提前退出。其余三季在相同α区间内也一直选择尾部附近的最小比值。')
    d.p('已复核完整谱与保留到首个L=0位置的有效候选域等价；L全部为0之后的比值恒为1。因此约1000的最小值不是把负特征值误取绝对值导致，而是原Log-ER公式在这些数据上的实际全局argmin。仍不应把这些值解释为已经确认的真实CP rank。')
    d.page();d.h('7. 逐lag影响与完整图册')
    d.fig('alpha_lag_paths','图9。全部24个lag：实线为正侧，虚线为负侧。大部分曲线重叠；部分中间lag分支计数变化，但四季所有α的停止位置均为lag24。',maxh=158)
    changes=pd.read_csv(OUT/'tables/path_changes.csv')
    d.table(['季节','α=.01','α=.10','α=.20'],[[s]+[f'{int(changes[(changes.season==s)&np.isclose(changes.alpha,a)].iloc[0].changed_branches_vs_alpha05)}/48' for a in [.01,.1,.2]] for s in SEASONS],[1,1,1,1])
    d.p('上表为相对α=.05发生变化的分支数，每季24lag×2侧共48个。另有16页《四季逐lag前段ratio图册》，覆盖全部96个季节-lag面板，在α=.05下展示每侧前64个候选，并同时标出前缀最小值与全谱最小值位置。所有α、全部lag的完整ratio也保存在NPZ中。')
    d.page();d.h('8. 本次判断与可复现文件')
    d.p('可以从图上观察到前段低点，但当前全局argmin规则没有依据在那里提前返回。尤其前段低值能维持几百个候选而不更新，随后仍被尾部更小值替换，说明简单的“耐心等待若干步”不能保证找到全局最小值。若目标是避免log截断尾部主导，应把新的提前停止规则当作方法修改，明确判断条件，并用独立模拟与时间窗口验证，不能事后凭当前曲线选规则。')
    d.p('在用户指定的α范围内，增大α没有解决当前完整谱Log-ER的尾部选择问题，SON反而增加1。α调节的是校准门槛和ridge，不是直接控制“第几个低点停止”的参数。')
    audit=json.loads((OUT/'validation/independent_validation.json').read_text())
    d.table(['核验','结果'],[['原α=.05','阈值、四季rank及双侧结果精确复现'],['独立NumPy重放',f'{audit["alpha_settings"]}组设置，{audit["lag_paths_checked"]}条lag记录通过'],['完整ratio','1,658,112个比值缓存；768个分支诊断'],['校准池','每季499个校准+199个独立检查；严格分开'],['新增特征值/随机模拟','0 / 0，全部使用已有数据'],['模型拟合','本次只做ratio与rank分析，未新增CP/EOF重建']],[1.5,4.2])
    d.p('主目录：v6_realdata_ERA5/loger_ratio_alpha/。reports/有本报告及逐lag图册PDF；figures/有9组主图PNG/PDF；atlas/有16张图册PNG，逐lag图册.md提供Markdown入口。tables/rank_summary.csv为主要rank，calibration_summary.csv为阈值及校准区间，ratio_diagnostics_lag24.csv与ratio_diagnostics_all_lags.csv记录所有低点位置；local_minima_first64.csv记录局部低点；ratios_lag24.csv.gz保留终端全部ratio；results/<season>_ratios.npz保留四α×24lag×双侧全部ratio。')
    d.p('复现（在v6_realdata_ERA5中）：\nmatlab -batch "addpath(\'scripts\'); run_loger_ratio_alpha"\npython3 scripts/analyze_loger_ratio_alpha.py\npython3 scripts/report_loger_ratio_alpha.py\npython3 scripts/source_manifest.py verify')
    name='LogER_ratio曲线与alpha敏感性_四季东亚报告';md='\n'.join(d.md)
    md+='\n\n[逐lag图册 PDF](LogER_四季逐lag前段ratio图册.pdf) · [逐lag图册 Markdown](../逐lag图册.md)\n'
    (REPORT/f'{name}.md').write_text(md)
    def footer(canvas,doc):
        canvas.setFont('Latin',7);canvas.setFillColor(colors.HexColor('#61727a'));canvas.drawString(15*mm,10*mm,'ERA5 | Log-ER ratio and alpha sensitivity');canvas.drawRightString(195*mm,10*mm,str(doc.page))
    doc=SimpleDocTemplate(str(REPORT/f'{name}.pdf'),pagesize=A4,leftMargin=15*mm,rightMargin=15*mm,topMargin=14*mm,bottomMargin=17*mm,title='Log-ER ratio曲线与alpha敏感性：四季东亚')
    doc.build(d.story,onFirstPage=footer,onLaterPages=footer);print(REPORT/f'{name}.pdf')

def main():
    ranks,cal,diag,paths,arrays=load()
    if '--no-figures' not in sys.argv:make_figures(ranks,cal,diag,paths,arrays);make_atlas(arrays)
    report(ranks,cal,diag,paths,arrays)

if __name__=='__main__':main()
