#!/usr/bin/env python3
from pathlib import Path
import json, math
import pandas as pd
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.pagesizes import A4, landscape
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.cidfonts import UnicodeCIDFont
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, PageBreak
from interpretation_utils import interpretation_markdown, interpretation_pdf

ROOT=Path(__file__).resolve().parent
V4=Path('/home/xuzf/Projects_v1/CP_TimeSeries_Exp/v4_realdata_ERA5')
OUT=ROOT/'reports'; OUT.mkdir(exist_ok=True)
BOUNDS=pd.read_csv(ROOT/'bounds/ERA5_combined_bounds.csv')
def fmt(x,n=3):
    try:
        x=float(x)
        return 'NA' if not math.isfinite(x) else f'{x:.{n}f}'
    except (TypeError,ValueError): return str(x)
def esc(x): return str(x).replace('&','&amp;').replace('<','&lt;').replace('>','&gt;')

rows=[]; method_rows=[]; baseline=[]
for name in ['DJF','MAM','JJA','SON']:
    b=BOUNDS[BOUNDS.dataset==name].iloc[0]
    m=pd.read_csv(ROOT/f'results/{name}/upper_rank/reconstruction_metrics.csv')
    for _,x in m.iterrows():
        method_rows.append(dict(season=name,algorithm=x.algorithm,rank=int(x['rank']),status=x.status,
                                R2=x.R2,weighted_R2=x.weighted_R2,seconds=x.fit_seconds,
                                reason=x.failure_reason if pd.notna(x.failure_reason) else ''))
        rows.append((name,int(b.L_star),int(b.U_star),int(b.loger_rank),x.algorithm,x.status,fmt(x.R2),fmt(x.weighted_R2),fmt(x.fit_seconds,1)))
    v=pd.read_csv(V4/f'results/{name}/reconstruction_metrics.csv')
    for _,x in v.iterrows():
        if str(x.rank_source)=='Log-ER': baseline.append((name,'Log-ER',int(x['rank']),x.algorithm,x.status,fmt(x.R2),fmt(x.weighted_R2)))
    # nearest v4 high-rank comparison (r=15 and 20 bracket U*=17 where available)
    for rr in [15,20]:
        if rr in set(v['rank'].astype(int)):
            vv=v[(v['rank'].astype(int)==rr)&(v.rank_source=='fixed')]
            for _,x in vv.iterrows(): baseline.append((name,'fixed',rr,x.algorithm,x.status,fmt(x.R2),fmt(x.weighted_R2)))

bound_table='| 季节 | lag数 | max L_h | min U_h | max U_h | 综合下界 L* | 综合上界 U* | v4 Log-ER rank |\n|---|---:|---:|---:|---:|---:|---:|---:|\n'
for _,b in BOUNDS.iterrows():
    bound_table+=f"| {b.dataset} | {int(b.n_lag)} | {int(b.max_L_h)} | {int(b.min_U_h)} | {int(b.max_U_h)} | {int(b.L_star)} | {int(b.U_star)} | {int(b.loger_rank)} |\n"
upper_table='| 季节 | rank | 方法 | 状态 | R² | 加权 R² | 拟合秒数 | 备注 |\n|---|---:|---|---|---:|---:|---:|---|\n'
for x in method_rows:
    upper_table+=f"| {x['season']} | {x['rank']} | {x['algorithm']} | {x['status']} | {fmt(x['R2'])} | {fmt(x['weighted_R2'])} | {fmt(x['seconds'],1)} | {x['reason'].replace('|','/')} |\n"
base_table='| 季节 | rank来源 | rank | 方法 | 状态 | R² | 加权 R² |\n|---|---|---:|---|---|---:|---:|\n'
for x in baseline:
    base_table+=f'| {x[0]} | {x[1]} | {x[2]} | {x[3]} | {x[4]} | {x[5]} | {x[6]} |\n'
md=f'''# ERA5 East Asia 四季综合 Rank Bound 与上界秩实验

更新日期：2026-10-26。分析对象仅为 East Asia 的 DJF、MAM、JJA、SON 四季。结果使用 v4 已校验的残差块、逐 lag 路径和数据预处理；所有新增实验写入 v5，未改写 v4。

## 方法与解释

逐 lag 定义为 `L_h=max(rPlus,rMinus)`、`U_h=rPlus+rMinus`。综合界为 `L*=max(max_h L_h, max_h U_h-min_h U_h)` 与 `U*=max_h U_h`。这些是按当前可检测分支数路径得到的综合上下界，不是置信区间，也不等于真实神经/气象信号 rank。每季均完整使用 lag 1–24，包括停止 lag 的诊断记录。

新的 input rank 固定取 `U*`。方法为 cPCA+LS、原始 HOPE 和 EOF。R²为相对已移除日周期背景后的残差能量解释率；加权 R²使用纬度权重。HOPE 保留原实现的每个 mode full-column-rank 限制，不调整模型约束。

## 综合 bounds

{bound_table}

详细逐 lag 计数见 `../bounds/ERA5_per_lag_bounds.csv`，逐季文件位于 `../bounds/`。四季路径均包含连续 1–24 lag；所有季节 `L*=16, U*=17`，但 v4 Log-ER terminal rank 分别为 DJF 12、MAM 2、JJA 2、SON 4。

## 上界 rank 实验

{upper_table}

由于 ERA5 压力维度为 12，rank 17 超过 HOPE 的 full-column-rank mode 约束，故四季 HOPE 均按规则记录为 `INCOMPATIBLE_RANK`；没有通过截断或更改 HOPE 来制造结果。cPCA+LS 与 EOF 均完成。

## 与 v4 结果对照

{base_table}

v4 的 r=15/20 固定 rank 结果作为临近 rank 参照；原 Log-ER terminal 结果作为基线。这里的 v4 对照用于解释 rank 变化，不代表独立验证集。

{interpretation_markdown(ROOT)}

## 文件与运行

启动时预计 ERA5 四季总墙钟时间约 5–10 分钟；日志实测从启动到 SON 完成约 6 分 53 秒。模型拟合计时合计约 53 秒，其余主要为数据块读取、缓存和 MATLAB 启动开销。ERA5 与 HCP7T 任务并行运行。

- `bounds/ERA5_combined_bounds.csv`：四季综合界汇总。
- `bounds/ERA5_per_lag_bounds.csv`：完整逐 lag branch counts 与 L_h/U_h。
- `results/<season>/upper_rank/reconstruction_metrics.csv`：上界 rank 的模型指标。
- 每季目录内另存模型 MAT 文件、rank path、bound 副本和运行 manifest。
- 入口：`run_upper_era5.m`；源数据与 v4 rank path：`{V4}/results/<season>/`。

## 局限

本分析是季节样本内重建，不是未来预测。综合界依赖有限 lag 路径以及现有 branch-count 估计；terminal 状态不意味着找到真实信号秩。EOF 是不加权的样本内基准，不能将其解释为 CP/HOPE 模型。HOPE rank 不适用是模型维度约束导致，不是数值失败。
'''
mdfile=OUT/'ERA5_COMBINED_BOUNDS_UPPER_RANK.md'; mdfile.write_text(md,encoding='utf-8')

pdfmetrics.registerFont(UnicodeCIDFont('STSong-Light'))
styles=getSampleStyleSheet(); styles.add(ParagraphStyle(name='CJKTitle',fontName='STSong-Light',fontSize=18,leading=24,alignment=TA_CENTER,spaceAfter=8)); styles.add(ParagraphStyle(name='CJKH',fontName='STSong-Light',fontSize=12,leading=16,spaceBefore=8,spaceAfter=5)); styles.add(ParagraphStyle(name='CJKBody',fontName='STSong-Light',fontSize=8.5,leading=12,spaceAfter=4)); styles.add(ParagraphStyle(name='CJKSmall',fontName='STSong-Light',fontSize=6.5,leading=8));
story=[Paragraph('ERA5 East Asia 四季综合 Rank Bound 与上界秩实验',styles['CJKTitle']),Paragraph('更新日期：2026-10-26。对象为 DJF、MAM、JJA、SON。计算复用 v4 已验证数据块与完整 lag 路径，新增结果位于 v5。',styles['CJKBody']),Paragraph('方法',styles['CJKH']),Paragraph('逐 lag 定义 L_h=max(rPlus,rMinus)，U_h=rPlus+rMinus；综合界 L*=max(max_h L_h,max_h U_h-min_h U_h)，U*=max_h U_h。该界不是置信区间，也不等同真实信号秩。所有季节逐 lag 路径为完整 lag 1–24。',styles['CJKBody'])]
def make_table(data,widths,fontsize=7):
    t=Table([[Paragraph(esc(v),styles['CJKSmall']) for v in row] for row in data],colWidths=widths,repeatRows=1,hAlign='LEFT')
    t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#d9e8e5')),('TEXTCOLOR',(0,0),(-1,0),colors.HexColor('#153b3b')),('GRID',(0,0),(-1,-1),0.35,colors.HexColor('#9aa8a5')),('VALIGN',(0,0),(-1,-1),'TOP'),('LEFTPADDING',(0,0),(-1,-1),4),('RIGHTPADDING',(0,0),(-1,-1),4),('TOPPADDING',(0,0),(-1,-1),4),('BOTTOMPADDING',(0,0),(-1,-1),4)])); return t
data=[['季节','lag数','max L_h','min U_h','max U_h','L*','U*','Log-ER rank']]
for _,b in BOUNDS.iterrows(): data.append([b.dataset,str(int(b.n_lag)),str(int(b.max_L_h)),str(int(b.min_U_h)),str(int(b.max_U_h)),str(int(b.L_star)),str(int(b.U_star)),str(int(b.loger_rank))])
story += [Paragraph('综合 bounds',styles['CJKH']),make_table(data,[22*mm,17*mm,20*mm,20*mm,20*mm,18*mm,18*mm,27*mm]),Spacer(1,4*mm),Paragraph('upper-rank 结果（input rank=17）',styles['CJKH'])]
data=[['季节','方法','状态','R²','加权 R²','秒数','说明']]
for x in method_rows: data.append([x['season'],x['algorithm'],x['status'],fmt(x['R2']),fmt(x['weighted_R2']),fmt(x['seconds'],1),x['reason'] or ''])
story += [make_table(data,[20*mm,28*mm,27*mm,19*mm,24*mm,18*mm,75*mm]),Spacer(1,4*mm),Paragraph('结果说明',styles['CJKH']),Paragraph('rank 17 超过 ERA5 压力维度 12，原 HOPE 要求所有 mode loading 满列秩，因此 HOPE 记录为 INCOMPATIBLE_RANK。cPCA+LS 与 EOF 完成。R²是在季节样本内、移除确定日周期背景后的残差重建指标；加权 R²使用纬度权重。',styles['CJKBody']),Paragraph('v4 对照',styles['CJKH'])]
data=[['季节','来源','rank','方法','状态','R²','加权 R²']]+[[str(v) for v in r] for r in baseline]
story += interpretation_pdf(ROOT)
story += [make_table(data,[20*mm,21*mm,14*mm,24*mm,28*mm,20*mm,24*mm]),Spacer(1,4*mm),Paragraph('路径和可复现文件',styles['CJKH']),Paragraph('综合界：bounds/ERA5_combined_bounds.csv；逐 lag 界：bounds/ERA5_per_lag_bounds.csv；模型指标：results/&lt;season&gt;/upper_rank/reconstruction_metrics.csv；运行入口：run_upper_era5.m。模型文件、bounds 副本和 manifest 按季节保存在 results/&lt;season&gt;/upper_rank。数据来源为 v4_realdata_ERA5/results/&lt;season&gt; 中已验证的 residual blocks 与 rank_path.csv。',styles['CJKBody']),Paragraph('运行时间：启动时估计约 5–10 分钟；日志实测从启动到 SON 完成约 6 分 53 秒，模型拟合累计约 53 秒，其余为数据读取、缓存与 MATLAB 启动。ERA5 与 HCP7T 并行。',styles['CJKBody']),Paragraph('限制：本分析是样本内重建，不是未来预测。bounds 依赖有限 lag 路径且不是 rank 真值；HOPE 不兼容由维度规则决定。',styles['CJKBody'])]
pdf=OUT/'ERA5_COMBINED_BOUNDS_UPPER_RANK.pdf'; doc=SimpleDocTemplate(str(pdf),pagesize=landscape(A4),rightMargin=12*mm,leftMargin=12*mm,topMargin=11*mm,bottomMargin=11*mm,title='ERA5 combined rank bounds')
doc.build(story)
print(mdfile); print(pdf)
