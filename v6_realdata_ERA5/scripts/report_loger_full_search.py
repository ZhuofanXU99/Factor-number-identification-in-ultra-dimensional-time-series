"""Independent full-spectrum replay and follow-up report; no new fitting."""
from pathlib import Path
import json,subprocess,hashlib
import numpy as np
import pandas as pd
from scipy.io import loadmat
import build_report as br
from validate_results import replay,branch
from reportlab.platypus import SimpleDocTemplate
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.lib import colors

ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'loger_full_search';FIG=OUT/'figures';FIG.mkdir(exist_ok=True)
SEASONS=['DJF','MAM','JJA','SON']

def validate():
    summary=pd.read_csv(OUT/'rank_summary.csv');paths=pd.read_csv(OUT/'all_lag_paths.csv');diag=pd.read_csv(OUT/'branch_diagnostics.csv');ers=[];checked=0
    for s in SEASONS:
        sp=loadmat(OUT/f'{s}/full_spectra.mat',simplify_cells=True)['sp'];T=int(sp['T']);q=summary[summary.season==s]
        assert sp['upper'].shape==(24,T) and np.array_equal(sp['lowerMagnitude'],-sp['upper'][:,::-1])
        for _,row in q.iterrows():
            result,path=replay(sp,'loger',int(row.rbar),np.nan,row.cT)
            for k in ['rank','stop_lag','status','L_star','U_star']:assert result[k]==row[k],(s,k)
            saved=paths[(paths.season==s)&(paths.rbar==row.rbar)].sort_values('lag');assert len(saved)==24
            for p,(_,v) in zip(path,saved.iterrows()):
                for k in ['rPlus','rMinus','pairAccepted']:assert p[k]==v[k]
                assert np.isclose(p['chi'],v.chi)
            checked+=24
        c=float(q.iloc[0].cT)
        for _,row in diag[diag.season==s].iterrows():
            x=sp[row.edge][int(row.lag)-1];r,status=branch(x,'loger',T-1,np.nan,c);L=np.log1p(np.maximum(x/2-1,0));ratios=(L[1:]+c)/(L[:-1]+c)
            assert r==row.rank_full and status=='argmin'
            assert np.isclose(ratios[r-1],row.ratio_full) and np.isclose(x[r-1],row.x_at_winner) and np.isclose(x[r],row.x_after_winner)
            assert branch(x,'loger',min(sum(x>2),T-1),np.nan,c)[0]==r
        old=pd.read_csv(ROOT/'tables/all_lag_paths.csv');old=old[(old.season==s)&(old.method=='er3')&(old.rbar==128)&(old.m==99999)&np.isclose(old.alpha,.05)].sort_values('lag')
        xi=pd.read_csv(ROOT/'tables/calibration_summary.csv').query('T==@T and m==99999 and alpha==.05').iloc[0].xi
        for h in range(24):
            ranks=[]
            for edge,k in [('upper','rPlus'),('lowerMagnitude','rMinus')]:
                x=sp[edge][h];n=int(sum(x>0));cap=n-4;assert cap>=128
                rr,status=branch(x,'er3',cap,xi,np.nan);assert status=='confirmed' and rr==int(old.iloc[h][k]);ranks.append(rr)
                ers.append(dict(season=s,lag=h+1,edge=edge,n_positive=n,natural_max_candidate=cap,rank=rr,status=status,matches_cap128=True))
    pd.DataFrame(ers).to_csv(OUT/'er3_full_positive_edge_check.csv',index=False)
    audit=dict(status='PASS',configurations=len(summary),lag_paths_checked=checked,branch_diagnostics_checked=len(diag),ER3_positive_edge_branches_checked=len(ers),full_LogER_equivalent_to_informative_edge_search=True,previous_cached_132_values_exact=True)
    (OUT/'independent_validation.json').write_text(json.dumps(audit,indent=2)+'\n')
    return summary,paths,diag,audit

def plots(summary,paths,diag):
    plt=br.plt;br.FIG=FIG
    fig,axs=plt.subplots(1,2,figsize=(12,4.8),layout='constrained')
    labels=['16','32','64','128','256','512','1024','完整谱']
    for i,s in enumerate(SEASONS):
        q=summary[summary.season==s].sort_values('rbar');axs[0].plot(np.arange(8),q['rank'],'o-',label=s,color=plt.cm.tab10(i))
    axs[0].set(xticks=np.arange(8),xticklabels=labels,xlabel='候选 rank 的搜索范围',ylabel='最终 Log-ER rank',title='128内稳定，并不代表完整谱稳定');axs[0].legend()
    x=np.arange(4)
    for off,col,label,cap in [(-.18,'#52616b','Log-ER 上限16',16),(.18,'#b44e62','Log-ER 完整谱',None)]:
        vals=[int(summary[(summary.season==s)&((summary.full_search==1) if cap is None else (summary.rbar==cap))].iloc[0]['rank']) for s in SEASONS]
        b=axs[1].bar(x+off,vals,.36,color=col,label=label);axs[1].bar_label(b,padding=3)
    axs[1].set(xticks=x,xticklabels=SEASONS,ylim=(0,1200),ylabel='最终 rank',title='取消人为小上限后，结果约为1000');axs[1].legend(loc='upper center',ncol=2,fontsize=9)
    br.savefig(fig,'01_full_search_ranks')
    fig,axs=plt.subplots(2,2,figsize=(12,8),layout='constrained')
    for ax,s in zip(axs.flat,SEASONS):
        sp=loadmat(OUT/f'{s}/full_spectra.mat',simplify_cells=True)['sp'];c=summary[summary.season==s].iloc[0].cT
        for edge,color,label in [('upper','#2c897f','正侧'),('lowerMagnitude','#b44e62','负侧')]:
            z=sp[edge][23];L=np.log1p(np.maximum(z/2-1,0));rat=(L[1:]+c)/(L[:-1]+c);rr=int(np.argmin(rat))+1
            ax.plot(np.arange(1,len(rat)+1),rat,color=color,lw=.9,label=label)
            ax.plot(rr,rat[rr-1],'o',color=color,ms=5);ax.annotate(str(rr),(rr,rat[rr-1]),textcoords='offset points',xytext=(-18,-20 if edge=='upper' else 13),fontsize=9,color=color)
        ax.axvline(16,color='#e09f3e',ls=':',label='旧上限16');ax.axvline(128,color='gray',ls=':',label='上一轮上限128')
        ax.set(xlim=(0,1150),ylim=(0,1.04),xlabel='候选 rank j',ylabel='(L[j+1]+c)/(L[j]+c)',title=s+' · lag 24');ax.legend(fontsize=8,loc='lower left')
    br.savefig(fig,'02_full_log_ratios')
    fig,axs=plt.subplots(2,2,figsize=(12,8),layout='constrained')
    for ax,s in zip(axs.flat,SEASONS):
        for cap,col,label in [(16,'#52616b','上限16'),(128,'#e09f3e','上限128'),(None,'#2c897f','完整谱')]:
            q=paths[(paths.season==s)&((paths.full_search==1) if cap is None else (paths.rbar==cap))].sort_values('lag')
            ax.plot(q.lag,q.rPlus,color=col,label=label+' +');ax.plot(q.lag,q.rMinus,color=col,ls='--',label=label+' −')
        ax.set(title=s,xlabel='lag（小时）',ylabel='Log-ER 分支计数',xticks=[1,6,12,18,24]);ax.grid(alpha=.15)
    axs[0,0].legend(fontsize=8,ncol=3,loc='lower left');br.savefig(fig,'03_full_lag_paths')

def report(summary,paths,diag,audit):
    br.FIG=FIG;d=br.Report();d.title('补充实验：取消 Log-ER 人为搜索上限')
    d.p('本报告回应：旧 Log-ER 是否设置搜索上限，以及完整谱搜索会得到什么结果。沿用同一份四季东亚数据、预处理、校准阈值、lag 1–24与停止规则，仅改变候选rank搜索范围。')
    d.h('1. 结论需要更新')
    d.p('旧东亚 Log-ER 确实设置 rbar=16。取消这个人为小上限、搜索完整谱所有相邻比值后，四季最终rank由12、2、2、4变为1005、1008、1028、1005。上限128乃至512以内保持不变，不能推出完整谱结果不变。')
    rows=[]
    for s in SEASONS:
        q=summary[summary.season==s];full=q[q.full_search==1].iloc[0]
        rows.append([s,int(q[q.rbar==16].iloc[0]['rank']),int(q[q.rbar==128].iloc[0]['rank']),int(q[q.rbar==512].iloc[0]['rank']),int(full['rank']),f'{int(full.r_plus_stop)}/{int(full.r_minus_stop)}',int(full.rbar)])
    d.table(['季节','上限16','上限128','上限512','完整谱','终端正/负侧','全部候选数'],rows,[1,1,1,1,1,1.6,1.3])
    d.p('四季均为 lag 24 terminal；DJF/MAM/JJA两侧计数不同。SON两侧计数虽同为1005，但配对谱差χ=8826.19，远大于阈值0.1，因此也未配对成功。约1000是原公式在完整谱域上的机械输出，不能直接当作真实独立气象因子数。')
    d.p('上一轮 ER3 与 Log-ER 的重建对照只对“Log-ER上限16”成立。此次结果要求撤回任何“Log-ER在取消上限后仍选择12/2/2/4”的外推，也不能据旧对照断言ER3相对于完整谱Log-ER选择了更多方向。')
    d.h('2. 旧代码的确切设置')
    d.p('v4_realdata_ERA5/+eastasia/config.m 第3行：c.rbar=16。dependencies/+loger/count_branch.m 第10–12行只读取 edgeValues(1:rbar+1)，计算前rbar个相邻比值，再取最小值。v5沿用了这一结果及其逐lag路径；v5的固定r=17不是无上限Log-ER的结果。')
    d.p('这里应区分“人为设16/128”和“有限样本的自然边界”。T×T矩阵只有T个特征值，相邻比值最多T−1个。本次实际搜索DJF的2135、MAM的2159、JJA的2183、SON的2159个候选，不再设人为的小rank上限。')
    d.page();d.h('3. 从小范围搜索到完整谱')
    d.fig('01_full_search_ranks','图1。只改变搜索范围。到512仍返回原低rank；到1024附近开始出现跃迁。JJA上限1024时返回1023，完整搜索后才返回1028。完整逐设置数值见 rank_summary.csv。',maxh=115)
    d.p('Log-ER 与 ER3 的规则不同：Log-ER是所搜索范围内的全局最小相邻比值，更后面可以出现新的更小值；ER3是在从前往后的扫描中找第一个满足连续三比值条件的平台，一旦找到，更后面的候选不会取代它。因此不能对两种规则使用同一种“已稳定”推断。')
    d.p('针对ER3，本次也用完整谱的每侧所有正特征值重新检查全部24个lag：允许的自然候选上限为正特征值数−4。192个分支计数全部与先前上限128一致，且均已找到平台；最终仍为38、37、38、41。这证明本次ER3的结论不依赖128的截断，但不构成真实rank正确性的证明。')
    d.page();d.h('4. 为什么完整谱 Log-ER 跳到约1000')
    d.p('原公式为 L_j=log(max(1,x_j/2))，q_j=(L_{j+1}+c)/(L_j+c)，然后在候选域内取q_j的全局最小值。当谱幅度跨过2时，L_{j+1}被置为0；如果L_j仍明显大于ridge c，就会形成很小的比值 c/(L_j+c)。完整谱搜索会看到这些以前被截断掉的尾部候选。')
    d.fig('02_full_log_ratios','图2。lag24的完整相邻比值；显示前1150个候选。之后进入L=0的尾部，比值恒为1。新全局最小值出现在约1000处，远小于前16个候选的最小值。',maxh=166)
    d.page();d.h('5. 最小值位置的直接核验')
    rows=[]
    for _,q in diag[diag.lag==24].iterrows():
        rows.append([q.season,'+' if q.edge=='upper' else '−',int(q.rank_full),f'{q.ratio_cap16:.4f}',f'{q.ratio_full:.4f}',f'{q.x_at_winner:.4f} → {q.x_after_winner:.4f}','跨过2' if q.winner_at_edge2_crossing else '跨过2前一位'])
    d.table(['季节','侧','全局最小处','前16最小比值','完整最小比值','相邻谱幅度','位置'],rows,[.8,.5,.9,1.1,1.1,2,1.2])
    d.p('8个终端分支中7个恰好在谱幅度跨过2的位置取得最小值；SON正侧在跨过2的前一个比值取得最小值。例：DJF正侧由2.115957降到1.895616，第二个log score为0，得到比值0.197656，比旧前16范围最小值0.936169小得多。')
    d.p('这不是把负特征值错误地取绝对值所造成。负侧仍使用“最小特征值取负后从大到小排列”的原定义；每侧超出正谱边缘的尾部经过L=max(0,log(x/2))后为0，仅产生比值1。核验显示：完整T−1个候选搜索与“所有L>0的边缘加上第一个L=0”搜索，192个分支结果完全一致。')
    d.p('四季终端最小值与第二小值有清楚间隔；最小间隔是SON正侧的0.02317，不是浮点并列或微小数值扰动导致的换位。完整谱的前132个值也与上一轮缓存逐项一致。')
    d.h('真实数据是否应该完全不设上限')
    d.p('对当前任务，取消未经论证的人为小上限是必要的诊断，并且现在已经执行。但“真实数据一律不应设任何候选范围”不是普遍成立的统计原则。候选域可以是方法定义或正则化的一部分；直接扩展全局argmin到整个谱，可能选中谱体、噪声结构或变换边界。关键是候选域是否有依据、是否公开、结论是否对它敏感。当前ERA5结果对搜索范围极其敏感，应明确报告这种不稳定性。')
    d.page();d.h('6. 完整逐 lag 路径')
    d.fig('03_full_lag_paths','图3。完整谱搜索显著改变了中间lag的分支计数，部分小lag仍返回较小计数。尽管后段计数接近1000，四季仍未满足原双侧配对规则，最终取lag24的最大值。',maxh=170)
    d.p('旧v5由受限分支计数得到的综合L*=16、U*=17也随搜索范围变化，不是已验证的真实rank上下界。本次全谱的路径汇总L*/U*分别为DJF 1091/2010、MAM 1098/2041、JJA 1114/2054、SON 1112/2031。它们也不能因为搜索更完整就被当作真实rank界。')
    d.page();d.h('7. 本次完成范围与可复现文件')
    d.table(['项目','结果'],[['全谱重算','4季×24lag；每个矩阵全部2136–2184个特征值'],['独立Python重放',f'{audit["configurations"]}组范围、{audit["lag_paths_checked"]}条lag记录全部通过'],['旧/新MATLAB Log-ER实现','两套计数与停止输出一致'],['完整域/有效log域等价','192个分支全部一致'],['ER3正谱完整范围检查','192个分支均与上限128相同'],['实际重建','本次只回答rank选择；未拟合rank约1000的CP/EOF或声称其重建表现']],[1.5,4])
    d.p('校准阈值沿用原实际噪声α=.05的cT。原校准统计量是各lag首个边缘log score的最大值，不依赖rank搜索上限，因此本次保持cT可隔离候选范围的影响。这里未新增完整候选域下的独立零假设最终rank模拟，也未把旧rbar=16时保存的最终rank误报率当作新结果的验证。')
    d.p('结果目录：v6_realdata_ERA5/loger_full_search/。rank_summary.csv保存所有范围与最终rank；all_lag_paths.csv保存完整路径；branch_diagnostics.csv保存所有最小比值及谱值；各季full_spectra.mat保存完整谱；er3_full_positive_edge_check.csv保存ER3全正谱核验；independent_validation.json与matlab_audit.json保存审计。figures/有3幅PNG及独立PDF。')
    d.p('运行：\nmatlab -batch "addpath(\'scripts\'); run_loger_full_search"\npython3 scripts/report_loger_full_search.py\npython3 scripts/source_manifest.py verify')
    d.p('本次结论是“旧结果受候选域影响很大，原Log-ER全谱argmin在这份真实数据上追踪到了约1000处的log截断过渡”。数据没有真实rank标签，因此既不能称原12/2/2/4已被证明低估，也不能称1005/1008/1028/1005为正确rank。后续若继续比较模型，应先确定统计上合理的选择规则，再用独立时间窗口验证。')
    name='LogER_取消人为上限_完整谱补充报告';md='\n'.join(d.md).replace('../figures/','figures/')
    (OUT/f'{name}.md').write_text(md)
    def foot(canvas,doc):
        canvas.setFont('Latin',7);canvas.setFillColor(colors.HexColor('#61727a'));canvas.drawString(15*mm,10*mm,'ERA5 | Log-ER full-spectrum search');canvas.drawRightString(195*mm,10*mm,str(doc.page))
    doc=SimpleDocTemplate(str(OUT/f'{name}.pdf'),pagesize=A4,leftMargin=15*mm,rightMargin=15*mm,topMargin=14*mm,bottomMargin=17*mm,title='Log-ER 取消人为上限：完整谱补充报告')
    doc.build(d.story,onFirstPage=foot,onLaterPages=foot)
    print(OUT/f'{name}.pdf')

if __name__=='__main__':
    summary,paths,diag,audit=validate();print(json.dumps(audit,indent=2));plots(summary,paths,diag);report(summary,paths,diag,audit)
