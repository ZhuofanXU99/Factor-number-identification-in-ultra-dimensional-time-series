#!/usr/bin/env python3
"""Render the Chinese report from already completed MATLAB CSV/PNG outputs.
No simulation, rank selection, or model fitting is performed in Python.
"""
from pathlib import Path
import pandas as pd
from html import escape
import re, shutil
from reportlab.pdfgen import canvas
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, PageBreak, Image
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib import colors
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.pagesizes import A4
ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT.parents[1]
JOINT=BASE/'v3_combineHanCPandRankestimator/loger_cp_joint'
PAPER=ROOT/'results/paper_max_v3'
FIT=JOINT/'results/uhd_positive_ar_max_v3'

def table(headers,rows):
    return '\n'.join(['| '+' | '.join(headers)+' |','| '+' | '.join(['---']*len(headers))+' |',*['| '+' | '.join(map(str,r))+' |' for r in rows]])
t=pd.read_csv(PAPER/'table2_max_v3.csv')
t2=table(['Case','T','估计秩均值(SD)','停止lag均值(SD)','正确%','低估%','高估%','terminal%'],[
    [int(x['case']),int(x['T']),f"{x.mean_rank:.2f} ({x.sd_rank:.2f})",f"{x.mean_stop_lag:.2f} ({x.sd_stop_lag:.2f})",int(x.correct_pct),int(x.under_pct),int(x.over_pct),int(x.terminal_pct)] for _,x in t.iterrows()])
fs=pd.read_csv(FIT/'fit_summary_max_v3.csv'); fs=fs[(fs.variant=='cal')&(fs.metric=='signalHS')]
fit_table=table(['方法/策略','平均HS','中位数','上四分位','平均log HS','未收敛'],[
    [x.algorithm+' / '+x.rank_aggregation,f'{x.mean_error:.3f}',f'{x.median_error:.3f}',f'{x.q75:.3f}',f'{x.mean_log_error:.3f}',int(x.nonconverged)] for _,x in fs.iterrows() if x.rank_aggregation!='avgceil'])
refs=[]
for rep in [3,51]:
    q=JOINT/f'validation/refit_rep{rep:04d}_max_v3/refit_comparison_max_v3.csv'
    if not q.exists(): raise RuntimeError(f'Refit audit must finish before final report: {q}')
    refs.append(pd.read_csv(q))
ref=pd.concat(refs); assert ref.passed.all()
maxdiff=ref.max_error_difference.max()
regen=pd.read_csv(ROOT/'validation/regeneration_max_v3.csv')
text=f'''# Terminal min → max：MATLAB 实验重算报告

2026-10-19 · loger-2.0.0-max / logercp-2.0.0-max · MATLAB R2026a

## 结论与完成范围

本次已经完成实现迁移、Table 2 全参数网格重算、Figure 4 完整100份样本更新、三聚合成对比较、stress与独立空模型检查，以及原始种子的数值复算。结果支持在本论文主实验中用 max 减少低估；同时观察到高估代价，不能把 max 宣称为普遍最优。

Table 2：T=160时，Case 1恢复率52%→82%，Case 2为84%→97%；Case 3为100%→98%，新增2%高估。其余主表单元格不变。Figure 4校准版本：选秩正确率88%→97%；HOPE平均signal HS误差7.011→6.002，上四分位数14.785→3.736。停止规则、配对状态和原门槛未改变。

全部统计计算与图形生成由MATLAB完成。Python仅用于文档排版及独立CSV验算。本次采用交接文件允许的“完整路径重放＋同样本同秩拟合复用”；并非重新抽取一批更容易的数据。另从原始种子真正重生成31个选秩数据集，以及2个完整三阶张量样本并实际重拟合。

|实验|完整数据集数|本次处理|
|---|---|---|
|paper / Table 2|1,200 = 3 cases × 4 sizes × 100|2个ridge版本共2,400条路径重放|
|stress与iid null|2,000 = 5 cases × 2 sizes × 200|2种校准×2种ridge共8,000条路径重放|
|正AR / Figure 4|100|全部路径和R=1…6真实拟合缓存核验，重建三聚合策略|
|旧负AR联合补充|100|同样处理，结果独立存放|

每个数据集的多个ridge/聚合结果是成对观测，不计作额外独立重复。主文全部保留100次；没有使用旧90份按结果筛选子集。Figure 3、已知秩Han复现图及谱相变图不依赖自动终端聚合，可以保留。

## 精确实现规则

仅在未通过配对、以terminal返回时，取H处两侧合法计数的max。accepted返回共同计数；accepted at H仍标记accepted。相同计数但谱差未达容差仍标记terminal。退化输入和合法零秩保留；不是对全部lag取最大值，也没有提高rbar或修改门槛。

统一入口为 `loger.aggregate_branches(a,b,mode)`；模式为min、avgceil、max，默认max。avgceil对非负整数实现为floor((a+b+1)/2)。例如terminal (1,4)返回1/3/4。新记录含rank_aggregation及estimator_version，源码/配置签名隔离旧min缓存。

<!-- pagebreak -->
## Table 2：正式max替换表

每格N=100，目标分别为强成分数r_s=3、2、1；不能把Case 2、3的结构秩3当成判错真值。所有均值、样本标准差包含terminal样本。

{t2}

主表共有46/1,200份样本改变秩：43份从低估改为正确，1份仍低估但深度减小，2份从正确变为高估。Case 1在T=160的均值2.45→2.79、SD 0.63→0.48；Case 2为1.84→1.97；Case 3为1.00→1.02。

正确率成对差的Monte Carlo标准误分别为4.61、3.38、1.41个百分点。这里的不确定性条件于每个size共享的已固定校准样本，不包含重新抽取校准批次的变化。每个方法各自的重复并非独立，不能用独立两样本标准误替代成对计算。

![Table 2三聚合比较]({PAPER/'table2_accuracy_comparison_max_v3.png'})

Case 2的新正确率为97%、94%、99%、100%，因此不能沿用“随样本量严格增加”的旧文字。旧文“All observed errors are underestimates”也必须更新，因为Case 3新增了高估。

<!-- pagebreak -->
## Figure 4：全100份正AR结果

配置冻结：dims=(80,160,240)，T=320，H=24，n=344，真实秩3；phi=(0.65,0.55,0.45)，a=(2.4,2.2,2.0)，sigma²=1；rbar=8，pairTol=0.10，B=999，alpha=0.05。cPCA/HOPE使用lag1及全部344个观测；HOPE由cPCA初始化，tol=1e-6，maxIter=200，Gram floor=0.1。

![Figure 4 max替换图]({FIT/'figure4_cal_max_v3.png'})

{fit_table}

校准版本min→max：9份样本从秩2改为秩3，正确率88%→97%，低估12%→3%，高估均0；terminal比例仍56%。剩余秩2为rep13、37、100。avgceil与max在这100份上逐次完全一致，拟合结果也一致。

HOPE平均HS成对差(max−min)=-1.009，MCSE=0.345，正态近似95%区间[-1.685,-0.332]；平均log HS差=-0.120，MCSE=0.041，区间[-0.201,-0.040]。cPCA对应平均HS差=-0.408，MCSE=0.168。全部100份均可配对，数值失败0，未按失败/误差删去任何样本。

<!-- pagebreak -->
## 拟合稳定性与avgceil对照

![三聚合的完整样本比较]({FIT/'aggregation_comparison_cal_max_v3.png'})

HOPE在min和max下均有15/100份未达到收敛容差，oracle有16/100份。这些是保留的200次有限迭代输出。误差较大的尾部仍存在，不能把正确选秩等同于HOPE必然稳定收敛。

rep51是直接反例：新秩从2升至正确秩3，但秩2和秩3的HOPE均达到200次上限，signal HS从22.712升至22.827。max降低总体误差并不要求每一份样本都变好。本次对rep3（正常收敛）和rep51（迭代上限）的R=2与3进行完整数据重生成和实际重拟合，结果与旧缓存对齐。

avgceil只在两侧相差至少2时才可能低于max；差1时ceil-average等于max。Table 2的Case 1/T=160正确率为min 52%、avgceil 79%、max 82%；Case 2为84%、97%、97%；Case 3为100%、98%、98%。主文Figure 4中avgceil没有形成不同的实际折中。infl补充版本有差异：正确率min 84%、avgceil 94%、max 96%。

因此可把avgceil保留为补充敏感性对照，但当前证据不足以称其在高估风险与重建误差之间明显更优。max和avgceil的正秩事件完全相同，均等价于至少一侧计数为正；平均聚合不能恢复min“两侧都正”的零秩保护。

Figure 3固定R=1…6的曲线未受改动，已经保留完整100份的原图及fixed-rank逐次记录。它支持特定设计下低估损失较大这一动机，但不能证明max在所有DGP和损失下占优。

<!-- pagebreak -->
## Stress、空模型与未改善的情形

stress全部原网格均已重放，下表列matching actual/cal，N=200每格；GOE-independent另列于CSV，不当作匹配空模型理论保证。

|情形|T|正确率min→max|说明|
|---|---|---|---|
|S1 unequal strengths|80|3.0%→21.5%|低估减少，但仍很困难|
|S1 unequal strengths|160|17.0%→46.0%|低估仍54%|
|S2 near boundary|80|0%→0%|terminal聚合无法消除近边界困难|
|S2 near boundary|160|0%→0.5%|几乎没有改善|
|W1 early pairing|80|78.5%→71.5%|高估21.5%→28.5%|
|W1 early pairing|160|79.0%→72.0%|高估21.0%→28.0%|

W1包含不满足所需识别条件的设计，原有错误早停不因terminal聚合被修复，终端取max还会增加高估。这是应保留的限制证据。

独立iid null样本：T=80和160各200份；三聚合最终正秩均0/200，accepted均200/200，terminal均0。actual/cal的“全H任一gate打开”均为9/200=4.5%；“实际访问的lag上gate打开”分别1/200和0/200。最终正秩与gate事件不同，不能混写。0/200不代表总体误选率为0；单侧95%精确二项上界约1.49%（仍条件于固定校准）。

校准目标是纯噪声双侧、全lag的log-score最大值，不使用最终选秩，故沿用原cT是纯聚合对照的正确做法。本次没有重新调H、pairTol、rbar、噪声分位数或预处理。

旧负AR、CP lag2联合实验也完成了刷新：cal正确率96%→100%，但HOPE平均HS为19.949→19.954，未改善；未收敛88→90次。该设计不应与正AR/lag1的主文图混用。rank改对不能解决该设计的拟合困难，也不保证下游误差降低。

<!-- pagebreak -->
## 正确性证据与可复现边界

1. 新增9组聚合/控制流测试通过；原Log-ER 11组原生自检通过；联合项目12组测试通过，包括显式张量与流式算子、误差公式、零秩、恢复和签名检查。默认max、显式min、avgceil只影响终端返回。
2. 全部10,400条paper/stress记录，逐lag核验gate、保存ratio的最小argmin、计数、完整配对、首次接受、stop标记、bound hit和post-stop诊断；旧min逐条复原。联合实验另核验400条选秩记录。accepted样本三聚合完全一致。
3. 原始seed重新生成{len(regen)}个paper/stress数据集，覆盖所有案例和size及可找到的terminal unequal样本；谱比率最大差{regen.max_ratio_difference.max():.3g}，计数路径/停止/状态完全一致。其余样本利用已保存完整计数/ratio路径精确重放，没有声称全部原始谱都已存档。
4. 正、负AR共200个job核验runToken、配置、seed和MATLAB版本；DGP、cPCA、HOPE、误差及Han依赖源码均与旧运行快照一致。每份旧oracle/min策略与相应fixed_R缓存逐字段一致。全部新秩均落在已实际计算的R=1…6，无缺失模型输出、无插值或截秩。
5. rep3、rep51从原seed生成完整dims=(80,160,240)张量，各实际重拟合R=2和3的cPCA/HOPE，共8个拟合。保留原16线程、rank-six cPCA后截列的初始化规则，误差指标最大差{maxdiff:.3g}，HOPE迭代数和收敛状态一致；保留新模型、Gram、truth和谱。
6. 所有三个概率之和为1；全部样本配对；逐次requested rank=used rank。有限未收敛输出未删去，原数值失败记录字段保留；本次正式选择的策略无数值失败。

原始大张量已由旧运行按既定策略删除，保存的逐秩记录主要是拟合误差/状态而非所有模型参数。因此本次没有伪造全体原始data hash，也未声称新生成了全部模型文件。逐次CSV中的data_hash如实标注not_saved_raw_data；来源MAT的SHA-256、configuration哈希、原seed及完整关联路径另列。两个重新拟合样本保存了模型，可作进一步审阅。

fitSeconds表示旧真实拟合的耗时，不是本次读缓存耗时，且不含共享数据生成/cPCA初始化；共享阶段单独列出。误差均为同样本实际拟合输出，数值统计由MATLAB重新汇总。原文件及主论文不覆盖；新产物均为max_v3目录/命名。

<!-- pagebreak -->
## 文件入口、复跑与论文修改建议

两个v3顶层均放置本报告PDF及Markdown。更详细的文件对应关系见experiment_dependency_audit.md；两个项目的README给出完整入口、依赖与新旧数据区分。

|位置（相对于相应v3顶层）|用途|
|---|---|
|loger_project/results/paper_max_v3/table2_max_v3.csv / .tex|完整Table 2数值和可插入LaTeX|
|loger_project/results/paper_max_v3/table2_results_text_max_v3.tex|更新后的英文结果解读|
|loger_cp_joint/results/uhd_positive_ar_max_v3/figure4_cal_max_v3.pdf / .png / .fig|正式Figure 4，cal、全部100次|
|同目录figure4_caption_and_text_max_v3.tex|图注和英文结果段落|
|同目录joint_trials_max_v3.csv / fit_summary_max_v3.csv|逐次拟合结果及统计|
|同目录rank_transitions_max_v3.csv / fit_paired_differences_max_v3.csv|秩转移和成对误差变化|
|各项目validation/|自检、原始种子复算、日志和hash核验|

在rank项目目录运行：

```matlab
addpath('tests');
Test_Max_Aggregation(); Run_SelfTests();
Run_Max_Replay(); Audit_Max_Regeneration();
Plot_Max_Rank_Results();
```

在联合项目目录运行：

```matlab
deps=Setup_LogER_CP(); Run_Joint_SelfTests(deps);
Run_Max_Joint_Replay(); Plot_Max_Joint_Results();
Audit_Max_Joint_Refit(3); Audit_Max_Joint_Refit(51);
```

建议主文采用新的Table 2及Figure 4，并一并替换旧的“smaller branch count”“全部错误为低估”“正确率严格随T增加”等表述。保留Figure 3的固定秩动机，把结论限定为所研究模型的signal HS误差；在Figure 4图注或正文披露15次HOPE未收敛输出被保留。

min/avgceil/max对照、秩转移、stress和空模型检查适合放补充材料。主表继续原指标，不按事后结果选择不对称损失权重。方法与本文新产物已一致，但用户main.pdf中的旧实验页面没有在本次被改写：交接要求是提供独立替换材料，由后续论文编辑统一插入。

ERA5实证有独立hand-off，本轮只处理用户指定的两个v3模拟目录。把本次模拟结果直接当成实证rank证据是不正确的；后续实证应接入同一聚合入口并另行核验。
'''
for d in [ROOT.parent,JOINT.parent]:
    (d/'MAX_SIMULATION_REPORT_ZH.md').write_text(text)

pdfmetrics.registerFont(TTFont('CJK','/usr/share/fonts/truetype/droid/DroidSansFallbackFull.ttf'))
pdfmetrics.registerFont(TTFont('Latin','/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'))
styles={
'p':ParagraphStyle('p',fontName='CJK',fontSize=10,leading=15.5,spaceAfter=7,wordWrap='CJK'),
'h1':ParagraphStyle('h1',fontName='CJK',fontSize=20,leading=27,spaceAfter=15,textColor=colors.HexColor('#143e63')),
'h2':ParagraphStyle('h2',fontName='CJK',fontSize=14,leading=21,spaceBefore=8,spaceAfter=10,textColor=colors.HexColor('#143e63')),
't':ParagraphStyle('t',fontName='CJK',fontSize=8.3,leading=11.5,wordWrap='CJK'),
'code':ParagraphStyle('code',fontName='Latin',fontSize=8,leading=12,spaceAfter=3,wordWrap='CJK')}
def inline(s):
    s=re.sub(r'`([^`]+)`',r'\1',s)
    return ''.join('<font name="Latin">'+escape(part)+'</font>' if part and ord(part[0])<0x3000 else escape(part) for part in re.split(r'([\u0000-\u2fff]+)',s))
flow=[]; lines=text.splitlines(); i=0
while i<len(lines):
    s=lines[i].strip(); i+=1
    if not s: continue
    if s=='<!-- pagebreak -->': flow.append(PageBreak());continue
    if s.startswith('```'):
        while i<len(lines) and not lines[i].startswith('```'):
            flow.append(Paragraph(inline(lines[i]),styles['code']));i+=1
        i+=1;flow.append(Spacer(1,7));continue
    if s.startswith('!['):
        path=re.search(r'\]\((.*)\)$',s).group(1)
        from PIL import Image as PI
        im=PI.open(path); w=505; h=w*im.height/im.width
        flow.append(Image(path,width=w,height=h));flow.append(Spacer(1,8));continue
    if s.startswith('|'):
        block=[s]
        while i<len(lines) and lines[i].strip().startswith('|'):
            block.append(lines[i].strip());i+=1
        data=[]
        for row in block:
            cells=[c.strip() for c in row.strip('|').split('|')]
            if all(re.fullmatch(r':?-+:?',c) for c in cells): continue
            data.append([Paragraph(inline(c),styles['t']) for c in cells])
        n=len(data[0]);
        if n==8: widths=[31,38,100,103,47,47,47,92]
        elif n==6: widths=[123,66,69,77,92,78]
        elif n==2: widths=[315,190]
        elif n==3: widths=[124,142,239]
        elif n==4: widths=[160,45,140,160]
        else:widths=[505/n]*n
        # Keep within the available A4 text width.
        widths=[x*505/sum(widths) for x in widths]
        tab=Table(data,colWidths=widths,repeatRows=1,hAlign='LEFT')
        tab.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e5eef5')),('VALIGN',(0,0),(-1,-1),'TOP'),('GRID',(0,0),(-1,-1),.35,colors.HexColor('#c3ccd4')),('LEFTPADDING',(0,0),(-1,-1),5),('RIGHTPADDING',(0,0),(-1,-1),5),('TOPPADDING',(0,0),(-1,-1),5),('BOTTOMPADDING',(0,0),(-1,-1),5)]))
        flow.append(tab);flow.append(Spacer(1,10));continue
    if s.startswith('# '): flow.append(Paragraph(inline(s[2:]),styles['h1']));continue
    if s.startswith('## '): flow.append(Paragraph(inline(s[3:]),styles['h2']));continue
    flow.append(Paragraph(inline(s),styles['p']))

def page(c,doc):
    c.setFont('Latin',8); c.setFillColor(colors.HexColor('#5b6875'))
    c.drawString(45,26,'MATLAB · terminal max migration · 2026-10-19')
    c.drawRightString(A4[0]-45,26,str(doc.page))
pdf=ROOT.parent/'MAX_SIMULATION_REPORT_ZH.pdf'
doc=SimpleDocTemplate(str(pdf),pagesize=A4,rightMargin=45,leftMargin=45,topMargin=39,bottomMargin=43,title='Terminal min to max：MATLAB实验重算报告',author='Simulation audit')
doc.build(flow,onFirstPage=page,onLaterPages=page)
shutil.copy2(pdf,JOINT.parent/pdf.name)
print(pdf)
