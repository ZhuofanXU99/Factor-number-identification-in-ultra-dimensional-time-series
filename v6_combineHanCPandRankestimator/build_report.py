"""Build the Chinese reading note (Markdown/PDF) and manuscript caption."""
from pathlib import Path
import json
import itertools
from xml.sax.saxutils import escape
import pandas as pd
from PIL import Image as PILImage
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.enums import TA_CENTER
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, Image, PageBreak

ROOT = Path(__file__).resolve().parent


def main():
    f = pd.read_csv(ROOT/'results/fit_trials.csv')
    ranks = pd.read_csv(ROOT/'results/rank_summary.csv').set_index('method')
    paired = pd.read_csv(ROOT/'results/paired_comparisons.csv')
    validation = json.loads((ROOT/'validation/python_validation.json').read_text())
    calibration = json.loads((ROOT/'results/calibration.json').read_text())
    assert validation['status'] == 'PASS'
    names = {'oracle': '真实 rank', 'loger': '原 Log-ER max', 'er3': 'ER3 max'}
    table = [['Rank 方法', 'cPCA 平均 HS', 'HOPE 平均 HS', 'HOPE 中位 HS', 'HOPE 达上限']]
    for p in ['oracle', 'loger', 'er3']:
        c = f[(f.policy == p) & (f.algorithm == 'cpca')]
        h = f[(f.policy == p) & (f.algorithm == 'hope')]
        table.append([names[p], f'{c.signalHS.mean():.6f}', f'{h.signalHS.mean():.6f}',
                      f'{h.signalHS.median():.6f}', f'{h.iterationLimit.sum()}/100'])
    rt = [['方法', 'rank=2', 'rank=3', 'rank=4', 'rank=5', '低估 / 高估']]
    for p in ['loger', 'er3']:
        r = ranks.loc[p]
        rt.append([names[p], *[str(r[f'rank{k}']) for k in range(2, 6)], f'{r.under} / {r.over}'])
    d = paired[(paired.algorithm == 'hope') & (paired.metric == 'signalHS') &
               (paired.contrast == 'er3-loger')].iloc[0]
    comparison = (f'ER3 + HOPE 的平均信号 HS 误差为 {float(table[3][2]):.3f}，'
                  f'原 Log-ER + HOPE 为 {float(table[2][2]):.3f}，真实 rank 下为 {float(table[1][2]):.3f}。'
                  f'ER3 减 Log-ER 的同样本配对平均差为 {d.meanDifference:.3f}，'
                  f'Monte Carlo 标准误为 {d.mcSE:.3f}，近似 95% 区间为 '
                  f'[{d.ci95Low:.3f}, {d.ci95High:.3f}]。该区间包含 0，不能据此断言重建误差显著改善。'
                  '此处不确定性以共享校准池为条件，未包含重新抽取校准池的变化。')
    angle_note = ('ER3 的 12 次 rank 错误均为高估；原 Log-ER 的 3 次错误均为低估。'
                  '本仿真中 ER3 的 rank 正确率是 88%，原 Log-ER 是 97%。'
                  '按原文误差定义，只要估计 rank 与真实 rank 不同，angle error 就设为 1，取对数后为 0。'
                  '因此左图 ER3 的箱体上端到达 0 有明确的 rank 惩罚含义；'
                  '它与右图的信号重建误差衡量不同目标。真实 rank 的有限样本拟合也可能有较大角度误差。')
    reuse = ('本次从 100 组原观测对应的时间 Gram 矩阵重新计算全部 24 个滞后的双侧谱，'
             '重新运行 ER3，再按“样本 seed + 所选 rank + cPCA/HOPE”提取该样本已有的真实固定 rank 拟合。'
             '原实验已经计算了每个样本在 rank 1–6 下的两种拟合，ER3 本次选中的 rank 3、4、5 全部覆盖。'
             '本次没有重做全部 100 组高维张量拟合；也没有用旧 Log-ER 拟合冒充 ER3 拟合。'
             '为检查较大 rank 的结果，额外重新生成第 5 组原始观测，并重新拟合 rank 3 和 5 下的 cPCA、HOPE。')
    cap = ('保留 Figure 4 仿真的候选上限 rbar=8。全部 100×24×2 个 ER3 分支均在上限之前完成三次连续确认，'
           '没有触顶或因搜索截断返回 rank 的情形。由于 ER3 在首个满足条件的位置停止，'
           '在相同谱和校准下进一步放开上限不会改变本次任何分支结果。'
           '这是原 Figure 4 的仿真设置，与此前 realdata 的完整谱搜索实验区分。')
    verify = (f'输入审计验证了 100 组样本、1200 条原固定 rank 拟合记录逐字段一致。'
              f'MATLAB 从 Gram 重算的谱与缓存谱最大差为 '
              f'{json.loads((ROOT/"validation/matlab_validation.json").read_text())["maxSpectrumDifference"]:.3g}。'
              '独立 Python 实现重放了全部 2400 个双侧滞后路径，并验证 600 条拟合映射及主图全部 400 条数据。'
              '真实 rank 的蓝色箱体数值与原 Figure 4 完全一致，原 Log-ER max 参照值也已复现。'
              f'第 5 组新生成数据的 4 个拟合均通过检查，四类损失的最大绝对差为 '
              f'{validation["freshRefitMaxLossDifference"]:.3g}，HOPE 迭代次数和收敛标志一致。')

    def mdtable(rows):
        return '\n'.join(['| '+' | '.join(rows[0])+' |', '| '+' | '.join(['---']*len(rows[0]))+' |']+
                         ['| '+' | '.join(r)+' |' for r in rows[1:]])

    md = f'''# ER3 + HanCP：Figure 4 替换实验

主图：**[figure4_er3.pdf](figure4_er3.pdf)**；[PNG](figure4_er3.png)；[可编辑 MATLAB FIG](figure4_er3.fig)。
阅读版说明：[experiment_note.pdf](reports/experiment_note.pdf)。日期：2026-11-01。

保持 `v6_rankestimator/main.pdf` 第 33 页 Figure 4 的数据、拟合算法、误差定义和箱线图样式，
将橙色的 Log-ER max 改为 ER3 max。蓝色仍为真实 rank。共 100 次重复，每个箱体均包含全部 100 个有限结果。

![ER3 + HanCP Figure 4](figure4_er3.png)

## 结果与解读

{mdtable(rt)}

下表 HS 为**原尺度**的潜在信号重建误差，图中则绘制逐样本误差的自然对数；表中“平均 HS”不是图中纵坐标均值。

{mdtable(table)}

{comparison}

{angle_note}

HOPE 达到 200 次迭代上限：真实 rank 为 16 次，原 Log-ER 为 15 次，ER3 为 27 次；
本次这些输出均未满足收敛准则，但损失有限，按原图规则全部保留，没有删除失败或较差样本。
ER3 的结果支持评估“减少低估是否有利于重建”的取舍；不能由 realdata 的优势推导出所有仿真指标都更好。

## 保持不变的实验设置

| 项目 | 设置 |
| --- | --- |
| 模型 | 三阶 CP 因子序列，维度 80 × 160 × 240，真实 rank=3 |
| 时间 | T=320，H=24，观测总长 n=344；cPCA/HOPE 使用全部 344 个时点 |
| 因子 | 单位平稳方差 Gaussian AR(1)，phi=(0.65, 0.55, 0.45) |
| 载荷、噪声 | 各模态列正交；独立 Gaussian 噪声，sigma²=1 |
| 信号强度 | a=(2.4, 2.2, 2.0)，权重 w_i=sqrt(sqrt(2)×a_i)×(d/T)^(1/4) |
| 重复与种子 | 100；seed=720261009+rep；数据块行数 32768，保留原 RNG 消耗顺序 |
| ER3 | alpha=0.05；双侧扫描；pairTol=0.1；未配对时在 H=24 取 max |
| HanCP | 拟合滞后 h=1；共享 rank-six cPCA 初值，按所需 rank 截取前 R 列 |
| HOPE | tol=1e-6，maxIter=200，gramFloor=0.1 |
| 系数恢复 | Han 原始各模态 dual 的乘积收缩，不改成联合最小二乘 |

ER3 对每个分支的降序边缘特征值幅值 x 定义 theta_j=x_(j+1)/x_j，
选择最小的 k>=0，使 theta_(k+1)、theta_(k+2)、theta_(k+3) 均严格大于校准阈值 xi。
本次使用 T=320 的既有 99999 个 GOE 校准样本，取排序后的第 5000 个值：
**xi={calibration['xi']:.12f}**。还验证了历史 500 个校准样本的 xi={calibration['xiHistorical']:.12f}：
100 次的最终 rank 和全部双侧路径均相同。未按结果调节 alpha。

{cap}

在每个滞后，只有两侧 rank 相同且前 r 个双侧特征值的最大绝对差不超过 0.1，才接受配对；
采用第一个接受的滞后。若全部 24 个滞后都未接受，则输出最后一个滞后双侧 rank 的最大值。
ER3 有 43 次提前接受、57 次使用末端；原 Log-ER 分别为 44 次和 56 次。
这里“提前接受”是沿滞后的配对停止，与单个分支沿特征值的 ER3 三次确认不同。

## 两个误差与箱线图定义

- **Angle error**：rank 正确时，在一个跨模态共用的排列下，最小化所有成分及模态的最大 rank-one 投影距离；rank 不同则直接设为 1。
- **Signal HS error**：sqrt((1/n) × sum_t ||S_hat_t − S_t||_F²)，其中 S_t 是真实潜在信号；不与含噪观测比较，不除以环境维度 d。
- **图中纵轴**：ln(max(error, 1e-12))。先逐样本取对数，再计算箱线图。
- **箱线图**：四分位数使用位置 1+(n−1)p 的线性插值；须线为 1.5 IQR 内的最远观测，超出者显示为散点。
- **绘图保留规则**：每个箱体 100 个样本，保留达到迭代上限的有限输出。PDF 沿用原图的 220 dpi 图像封装导出方式；FIG 保留可编辑绘图对象。

## 实际计算与核验

{reuse}

{verify}

所有输入及数值依赖已复制进本目录并保留 SHA-256 清单。计算和出图使用本地副本，原项目目录未修改。
原 Log-ER 参照使用原 Figure 4 的历史校准和 **max** 末端聚合；未混入旧版 min 聚合结果。
原论文 `main.pdf` 没有直接改动；[figure4_caption.tex](figure4_caption.tex) 提供替换图注和客观结果描述。

## 文件与复现

| 文件 | 用途 |
| --- | --- |
| `Run_ER3_HanCP.m` | 从本地 Gram 重新计算谱、运行 ER3、选择对应真实拟合并生成主图数据 |
| `Audit_ER3_HanCP_Refit.m` | 从原随机种子生成观测、重新拟合并核验；默认第 5 组，rank 3 和 5 |
| `Plot_Figure4_ER3.m` | 生成本目录 PDF / PNG / FIG 主图 |
| `verify_and_summarize.py` | 独立路径重放、源文件校验、逐样本拟合核验、统计汇总 |
| `build_report.py` | 生成此 Markdown、中文阅读 PDF 和 LaTeX 图注 |
| `prepare_inputs.py` | 从原目录准备冻结输入；已有完整 inputs 和 dependencies 时无需运行 |
| `protocol.json` | 固定实验设计、误差定义及校准规则 |
| `results/figure4_data.csv` | 主图 400 条逐样本结果；oracle/er3 × cpca/hope × 100 |
| `results/fit_trials.csv` | 600 条结果，额外包含原 Log-ER 比较 |
| `results/rank_trials.csv`、`rank_paths.csv` | 200 条 rank 结果、4800 条双侧滞后路径 |
| `results/loss_summary.csv`、`paired_comparisons.csv` | 均值、中位数、线性四分位数、须线及配对差的 Monte Carlo 标准误 |
| `validation/` | 源文件哈希、MATLAB/Python 检查、第 5 组重生成与重拟合记录 |

在本目录运行（实测 MATLAB R2026a，Python 3.10）：

```bash
/home/xuzf/Matlab/bin/matlab -batch "Run_ER3_HanCP; Audit_ER3_HanCP_Refit; Plot_Figure4_ER3"
python3 verify_and_summarize.py
python3 build_report.py
```

仅重绘主图：`/home/xuzf/Matlab/bin/matlab -batch "Plot_Figure4_ER3"`。
Python 依赖为 numpy、scipy、pandas、Pillow、reportlab；阅读 PDF 使用本机 Droid Sans Fallback 中文字体和 DejaVu Sans 西文字体。
完整重拟合核验沿用原配置 memoryMiB=49152，临时观测块约 8.45 GB（十进制）；
成功后只清理本次核验生成的临时块，保留 Gram、真值、模型及对照表。
'''
    (ROOT/'README.md').write_text(md)

    caption = r'''% Replacement for main.pdf Figure 4. Keep the manuscript's original label.
\begin{figure}[tbp]
\centering
\includegraphics[width=\textwidth]{figure4_er3.pdf}
\caption{Boxplots of logarithmic estimation losses over all 100 replications
for the three-mode CP factor sequence described in the text. The left and
right panels show $\log\operatorname{error}_{\mathrm{angle}}$ and
$\log\operatorname{error}_{HS}$ for cPCA and HOPE. Blue denotes fitting at
the true rank and orange fitting at the rank selected by ER3 with
$\alpha=0.05$ and maximum terminal aggregation. Each ER3 branch requires
three consecutive eigenvalue ratios above its calibrated threshold.
The angle error is set to one when the fitted rank differs from the true
rank. The signal HS error is the root mean squared reconstruction error of
the latent signal over the $n=344$ observed time points. Boxes span the
interquartile range; whiskers extend to the most extreme observations
within 1.5 interquartile ranges. Finite outputs at the 200-iteration limit
are retained.}
\label{fig uhd oracle plugin combined}
\end{figure}

ER3 selects rank three in 88 replications, rank four in 11, and rank five
in one; hence all 12 selection errors are overestimates. For HOPE, the mean
signal HS loss is 5.844 under ER3 and 5.765 under the true rank, with medians
3.615 and 3.592, respectively. The corresponding historical Log-ER maximum
aggregation benchmark has mean loss 6.002 and selects the correct rank in
97 replications. The paired ER3-minus-Log-ER mean signal-loss difference is
$-0.158$ with Monte Carlo standard error $0.171$, conditional on the shared
calibration pool. Thus this experiment does not establish a significant
improvement in mean reconstruction loss. ER3-selected and true-rank HOPE
fits reach the iteration limit in 27 and 16 replications, respectively;
all finite outputs are retained.
'''
    (ROOT/'figure4_caption.tex').write_text(caption)

    pdfmetrics.registerFont(TTFont('CJK', '/usr/share/fonts/truetype/droid/DroidSansFallbackFull.ttf'))
    pdfmetrics.registerFont(TTFont('Latin', '/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'))
    def rich(txt):
        # Droid Sans Fallback has CJK glyphs but omits Latin letters/digits.
        # Explicitly select the Latin face so every embedded glyph is present.
        return ''.join('<font name="'+font+'">'+escape(''.join(chars))+'</font>'
                       for font, chars in itertools.groupby(str(txt),
                           key=lambda c: 'Latin' if ord(c)<0x2e80 else 'CJK'))
    body = ParagraphStyle('body', fontName='CJK', fontSize=10, leading=16, spaceAfter=8, wordWrap='CJK')
    title = ParagraphStyle('title', parent=body, fontSize=18, leading=25, spaceAfter=14)
    sub = ParagraphStyle('sub', parent=body, fontSize=13, leading=20, spaceBefore=7, spaceAfter=8)
    small = ParagraphStyle('small', parent=body, fontSize=8.5, leading=13)
    cell = ParagraphStyle('cell', parent=small, alignment=TA_CENTER, spaceAfter=0)
    story = []
    def para(txt, style=body):
        story.append(Paragraph(rich(txt), style))
    def tbl(rows, widths):
        tab = Table([[Paragraph(rich(x), cell) for x in row] for row in rows], colWidths=widths, repeatRows=1)
        tab.setStyle(TableStyle([('BACKGROUND', (0,0), (-1,0), colors.HexColor('#e8eef6')),
                                ('GRID', (0,0), (-1,-1), .4, colors.HexColor('#b7c3d0')),
                                ('VALIGN', (0,0), (-1,-1), 'MIDDLE'),
                                ('TOPPADDING', (0,0), (-1,-1), 6), ('BOTTOMPADDING', (0,0), (-1,-1), 6)]))
        story.extend([tab, Spacer(1, 10)])
    para('ER3 + HanCP：Figure 4 替换实验', title)
    para('2026-11-01  |  100 次重复  |  alpha=0.05  |  保留原图模型与误差定义', small)
    w,h = PILImage.open(ROOT/'figure4_er3.png').size
    story.append(Image(str(ROOT/'figure4_er3.png'), width=510, height=510*h/w))
    story.append(Spacer(1, 12))
    para('主图对应 main.pdf 第 33 页 Figure 4：蓝色为真实 rank，橙色为 ER3 max；左为 log angle error，右为 log signal HS error。每个箱体均保留 100 个有限输出。单页图片另存 figure4_er3.pdf，可直接作为替换素材。')
    tbl(rt, [110,65,65,65,65,140])
    para(angle_note)
    story.append(PageBreak())
    para('数值结果及适用结论', title)
    para('以下为原尺度信号 HS 误差。主图绘制逐样本误差的自然对数，两者不能混读。')
    tbl(table, [110,100,100,100,100])
    para(comparison)
    para('HOPE 达到 200 次迭代上限：真实 rank 16 次、原 Log-ER 15 次、ER3 27 次。这些输出均未满足收敛准则，但损失有限，全部保留。ER3 在本仿真中消除了低估，但出现 12 次高估；rank 正确率和角度误差没有全面改善。')
    para('固定的模型与拟合设置', sub)
    para('维度 80×160×240，真实 rank=3；T=320、H=24、n=344；各模态载荷列正交；独立单位方差 Gaussian 噪声。因子为单位平稳方差 Gaussian AR(1)，phi=(0.65,0.55,0.45)，强度 a=(2.4,2.2,2.0)。100 组样本种子为 720261009+rep。')
    para('HanCP 的拟合滞后为 1，使用全部 344 个时点；沿用共享 rank-six cPCA 初始化并截取前 R 列。HOPE 设置 tol=1e-6、maxIter=200、gramFloor=0.1；系数恢复沿用原始各模态 dual 的乘积收缩。')
    para('ER3 选取最小的 k>=0，使随后的三个相邻特征值比值都严格大于 xi。'
         f'本次 xi={calibration["xi"]:.12f}，由 T=320、m=99999 的 GOE 校准池在 alpha=0.05 下得到。'
         '历史 m=500 校准也产生完全相同的 100 个 rank 和全部双侧路径。')
    para(cap)
    para('沿滞后扫描时，双侧 rank 相同且前 r 个双侧特征值最大绝对差不超过 0.1，则接受第一个这样的滞后；否则在 H=24 取两侧 rank 的最大值。ER3 有 43 次接受配对，57 次使用末端。')
    story.append(PageBreak())
    para('计算来源、核验与复现', title)
    para(reuse)
    para(verify)
    para('误差与绘图规则', sub)
    para('Angle：rank 正确时用共用排列下的最大模态投影距离，rank 不同直接设为 1。Signal HS：潜在信号逐时点 Frobenius 误差平方的均值再开方，不除以维度 d。先逐样本取 ln(max(error,1e-12))，再按线性插值四分位数和 1.5 IQR 须线绘图。')
    para('主要文件', sub)
    para('figure4_er3.pdf / .png / .fig：主图。README.md：详细中文说明。figure4_caption.tex：可替换论文图注。results/figure4_data.csv：主图 400 条记录。results/fit_trials.csv：含 Log-ER 的 600 条记录。results/paired_comparisons.csv：配对差与 Monte Carlo 标准误。validation/：哈希、双重路径核验及重拟合结果。')
    para('复现命令（在实验目录运行）', sub)
    para('/home/xuzf/Matlab/bin/matlab -batch "Run_ER3_HanCP; Audit_ER3_HanCP_Refit; Plot_Figure4_ER3"', small)
    para('python3 verify_and_summarize.py', small)
    para('python3 build_report.py', small)
    para('仅重绘：MATLAB 中运行 Plot_Figure4_ER3。数值依赖和输入均已冻结在本目录。重拟合核验需较大内存，沿用原 memoryMiB=49152 设置，临时块约 8.45 GB，成功后自动清理。原 main.pdf 和原实验目录均未修改。')
    def footer(canvas, doc):
        canvas.setFont('Latin', 8)
        canvas.drawString(42, 24, 'ER3 + HanCP  |  v6_combineHanCPandRankestimator')
        canvas.drawRightString(553, 24, str(doc.page))
    SimpleDocTemplate(str(ROOT/'reports/experiment_note.pdf'), pagesize=(595.28,841.89),
                      leftMargin=42, rightMargin=42, topMargin=38, bottomMargin=42,
                      title='ER3 + HanCP: Figure 4 replacement experiment', author='CP TimeSeries Experiment').build(
                          story, onFirstPage=footer, onLaterPages=footer)
    print('Wrote README.md, figure4_caption.tex, reports/experiment_note.pdf')


if __name__ == '__main__':
    main()
