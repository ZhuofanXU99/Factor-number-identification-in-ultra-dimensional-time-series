"""Build two Chinese reviews from verified ER3 figures and tables."""
from pathlib import Path
import json,html,itertools,hashlib
import numpy as np
import pandas as pd
from PIL import Image as PILImage
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.pagesizes import A4,landscape
from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,Image,Table,TableStyle,PageBreak

ROOT=Path(__file__).resolve().parents[1];V6=ROOT.parent;P=V6.parent
SEASONS=['MAM','JJA','SON','DJF'];ZH={'MAM':'春季 MAM','JJA':'夏季 JJA','SON':'秋季 SON','DJF':'冬季 DJF'}
RANK={'MAM':37,'JJA':38,'SON':41,'DJF':38}
M=pd.read_csv(ROOT/'tables/r2.csv');R=pd.read_csv(ROOT/'tables/rank.csv');C=pd.read_csv(ROOT/'tables/components.csv');MATCH=pd.read_csv(ROOT/'tables/matches.csv');ST=json.loads((ROOT/'check/seasons.json').read_text());INV=json.loads((ROOT/'check/inventory.json').read_text())
H=pd.read_csv(V6/'tables/reconstruction_comparison.csv');FULL=pd.read_csv(V6/'loger_full_search/rank_summary.csv');AUDIT=json.loads((ROOT/'check/checks.json').read_text())

def metric(s,a):return M[(M.season==s)&(M.algorithm==a)].iloc[0]
def table_main():
 rows=[['季节','ER3 rank','cPCA+LS R²','cPCA+LS R²W','EOF R²','EOF R²W']]
 for s in SEASONS:
  a,b=metric(s,'cpca_ls'),metric(s,'eof');rows.append([ZH[s],str(RANK[s]),f'{a.R2:.4f}',f'{a.weighted_R2:.4f}',f'{b.R2:.4f}',f'{b.weighted_R2:.4f}'])
 return rows

def table_metrics():
 rows=[['季节','cPCA+LS RMSEW/K','EOF RMSEW/K','EOF−CP R²W/百分点','CP空间数值','EOF空间数值']]
 for s in SEASONS:
  a,b=metric(s,'cpca_ls'),metric(s,'eof');r=RANK[s];rows.append([ZH[s],f'{a.weighted_RMSE_K:.4f}',f'{b.weighted_RMSE_K:.4f}',f'{100*(b.weighted_R2-a.weighted_R2):.2f}',f'{454*r:,}',f'{542892*r:,}'])
 return rows

def forecast_plan():
 rows=[['季节回测','训练（只用过去）','验证','测试','说明']]
 rows += [
 ['春季 MAM','2025-04-01—2025-05-10','05-11—05-17','05-18—05-31','连续春季子窗；不用后来的2026年3月训练预测2025年5月'],
 ['夏季 JJA','2025-06-01—2025-08-03','08-04—08-17','08-18—08-31','同季按时间划分'],
 ['秋季 SON','2025-09-01—2025-11-02','11-03—11-16','11-17—11-30','同季按时间划分'],
 ['冬季 DJF','2025-12-01—2026-01-31','02-01—02-14','02-15—02-28','同季按时间划分']]
 return rows

FORECAST_PARA=[
 '建议补充一项小规模、严格按时间顺序的样本外实验。论文若主要讨论秩选择和低维表示，固定字典留出表示是直接证据；若正文要说“能预测未来温度”，必须另做不读取目标时刻温度的预测。当前四季 ER3 的高样本内 R²不能代替这两项证据。',
 '第一步不需要额外下载：本地24个NetCDF文件经时间坐标、维度和expver核验，连续覆盖2025-04-01 00 UTC—2026-04-30 23 UTC，共9480小时；主年度8760小时、4月720小时，无缺小时。',
 '但2026年4月不是从未看过的测试月：v5/Interpretation_val 已用冻结 MAM r=17 字典及背景评估该月，CP/EOF 的 R²W 为0.6281/0.7028；测试系数来自目标观测，所以那是表示迁移，不是预测，也不是ER3的成绩。目标侧局部背景诊断为0.4793/0.5474，同样不能改称无泄漏预测。',
 '当前全季ER3模型已使用整个季节估计背景、rank与空间方向。不能把这些模型直接用于本季最后两周，再宣称是未见数据测试；必须从原始温度重新切训练集并重估整个流程。历史测试窗口已经参与过全季分析，因此新回测应称回顾性评估，不称完全未经查看的确认性测试。',
 '若要新增独立时间段，最低成本可先下载2026年5月整月，使用截至2026年3月的训练信息、已查看的4月做开发/验证，冻结方案后仅一次评价5月。它只补春季证据，不能支持四季都验证了。也可用4—5月组成连续春季回测，但需预先固定背景和训练策略，不能按5月成绩调整。',
 '若要求四季各有完整下一年检验，当前缓存还需覆盖2026-05—2027-02；截至2026-11-01，后面的冬季尚未发生，不可能现在下载完整未来四季。已过去月份是否发布须下载前查询CDS；本次未联网确认服务端可用日期。另一可立即规划的方案是补下载2024-03—2025-03，按较早年度训练、现有年度顺序回测；现有年度已看过，仍须如实标为回顾性验证。',
 '下载配置必须匹配当前数据：ERA5气压层temperature，15–55°N、70–140°E、0.25°、逐小时、相同12层（100/125/150/175/200/225/250/300/350/400/450/500 hPa），核对UTC、expver、单位与坐标顺序。不要把ERA5-Land、单层2米温度或更粗网格混进来。当前24文件共8.115 GB，按小时量级估算一月约0.6–0.7 GB处理后文件、再一年约7.5 GB；下载格式压缩、原始GRIB、残差缓存和临时内存另计。'
]
PRED_RULES=[
 '预先固定alpha=.05、H=24和pairTol=.1；ER3在训练窗口完整正谱上确认三比值平台。新训练长度T不同，必须按训练有效T重新取GOE校准阈值，不能直接复用全季T≈2160的阈值，也不能把全季rank 37/38/41当作独立选阶。若固定这些rank，只能另列“全季已知rank的条件实验”。',
 '训练六项背景、空间基及系数标准化参数只用训练数据。用验证期选择AR阶数、ridge或背景替代方案；例如AR(1)与AR(24)、ridge∈{1e−4,1e−3,1e−2}是可预先冻结的小网格，不用测试成绩挑参数。全季线性项远距离外推可能失配，需将训练背景的外推误差单列；若引入年周期或气候态，要有足够训练年份并仅在开发期确定。',
 '建议从独立单因子ridge AR开始，cPCA+LS和EOF使用相同的预测器家族和验证流程。每个预测起点只读取当时及此前的温度并投影为历史系数，再递推到6小时、24小时；不要使用目标时刻的LS系数作为预测。若滚动更新，明确是只更新当前状态还是也重估模型，各方法使用同一更新规则。',
 '固定训练字典后的目标系数 Ftest=V†Ytest 给出“留出表示上限”，不是预测。真正预测应先得 Fhat(t+h|t)，再用冻结空间字典和训练侧外推背景合成温度。两类指标必须分表，不得把留出表示R²标成forecast R²。',
 '至少比较原温度持续性、24小时季节朴素、背景-only、EOF+同一AR以及cPCA+LS+同一AR。较大rank可能引入难预测或噪声方向，重建更好不保证预测更好。可加原Log-ER rbar=16的历史规则作对照，但必须注明搜索域，并在同一训练窗重新选阶；不能把它简称无上限Log-ER。',
 '对每个预测跨度报告面积加权RMSE/MAE，以及明确分母的skill=1−SSE_model/SSE_baseline（持续性或背景基线分别命名）。异常forecast R²以训练背景定义的目标异常能量为分母；不得用测试期拟合均值或趋势构造对模型有利的预测背景。优先看是否超过持续性，而不是原温度总R²。',
 '建议每6小时或每日固定起点滚动预测，覆盖整个14天测试期，按相同起点配对比较模型。24小时预测窗口会重叠，需按连续时间块（如48–72小时）重采样并说明区间条件于已拟合模型；样本短时以逐日配对损失和描述性区间为主，不把数百万网格点当独立样本。选择与验证用的训练样本要保证预测目标在相应训练/验证截止时间之前。'
]

class BookmarkedDoc(SimpleDocTemplate):
 def afterFlowable(self, flowable):
  if isinstance(flowable, Paragraph) and flowable.style.name=='title':
   title=flowable.getPlainText();key='page_'+str(self.page)
   self.canv.bookmarkPage(key);self.canv.addOutlineEntry(title,key,level=0,closed=False)


class Report:
 def __init__(self,title,subtitle):self.title=title;self.subtitle=subtitle;self.pages=[]
 def add(self,title,paras=None,rows=None,fig=None,caption='',widths=None,links=None):
  self.pages.append(dict(title=title,paras=paras or [],rows=rows,fig=fig,caption=caption,widths=widths,links=links or []))
 def write(self,stem):
  lines=['# '+self.title,'',self.subtitle,'','2026-11-01｜范围：ERA5 东亚四季｜由已保存 ER3 模型与原始评分记录核验、重绘。','', '## 内容索引','']
  lines += [f'{i}. {p["title"]}' for i,p in enumerate(self.pages,1)];lines+=['']
  for p in self.pages:
   lines+=['## '+p['title'],'']
   for para in p['paras']:lines += [para,'']
   if p['rows']:
    rows=p['rows'];lines += ['| '+' | '.join(rows[0])+' |','| '+' | '.join(['---']*len(rows[0]))+' |']+['| '+' | '.join(map(str,r))+' |' for r in rows[1:]]+['']
   if p['fig']:lines += [f'![{p["caption"]}](figs/{p["fig"]}.png)','',p['caption'],'']
   for label,target in p['links']:lines += [f'[{label}]({target})','']
  (ROOT/(stem+'.md')).write_text('\n'.join(lines)+'\n')
  self.pdf(stem)
 def pdf(self,stem):
  for name,file in [('Latin','/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'),('CJK','/usr/share/fonts/truetype/droid/DroidSansFallbackFull.ttf')]:pdfmetrics.registerFont(TTFont(name,file))
  def rich(t):return ''.join('<font name="'+font+'">'+html.escape(''.join(chars))+'</font>' for font,chars in itertools.groupby(str(t),key=lambda c:'CJK' if ord(c)>=0x2e80 else 'Latin'))
  W,H=landscape(A4);margin=32;CW=W-2*margin
  body=ParagraphStyle('body',fontName='CJK',fontSize=10,leading=15,spaceAfter=7,wordWrap='CJK')
  title=ParagraphStyle('title',parent=body,fontSize=17,leading=23,spaceAfter=10)
  small=ParagraphStyle('small',parent=body,fontSize=8.5,leading=12,spaceAfter=5)
  cell=ParagraphStyle('cell',parent=body,fontSize=8.4,leading=12,spaceAfter=0)
  story=[]
  for i,p in enumerate(self.pages):
   if i:story.append(PageBreak())
   story.append(Paragraph(rich(p['title']),title))
   if i==0:story.append(Paragraph(rich(self.title+'｜'+self.subtitle+'｜2026-11-01'),small))
   for para in p['paras']:story.append(Paragraph(rich(para),body))
   if p['rows']:
    n=len(p['rows'][0]);widths=[CW*x/sum(p['widths']) for x in p['widths']] if p['widths'] else [CW/n]*n
    tab=Table([[Paragraph(rich(x),cell) for x in row] for row in p['rows']],colWidths=widths,repeatRows=1)
    tab.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e6eef5')),('GRID',(0,0),(-1,-1),.35,colors.HexColor('#bac7d1')),('VALIGN',(0,0),(-1,-1),'MIDDLE'),('TOPPADDING',(0,0),(-1,-1),5),('BOTTOMPADDING',(0,0),(-1,-1),5)]));story.extend([tab,Spacer(1,8)])
   if p['fig']:
    path=ROOT/'figs'/(p['fig']+'.png');w,h=PILImage.open(path).size
    # Keep maps large on landscape A4, leaving space for measured interpretation.
    used=34+sum(Paragraph(rich(x),body).wrap(CW,1000)[1]+7 for x in p['paras'])
    if p['rows']:used+=tab.wrap(CW,1000)[1]+8
    if i==0:used+=32
    available=max(180,H-76-used-42)
    scale=min(CW/w,available/h);story.append(Image(str(path),width=w*scale,height=h*scale))
    story.append(Spacer(1,4));story.append(Paragraph(rich(p['caption']),small))
   for label,target in p['links']:
    story.append(Paragraph(rich(label+'：'+target),small))
  def footer(c,d):
   c.setFont('Latin',8);c.drawString(margin,18,'ERA5 East Asia | ER3 | '+stem);c.drawRightString(W-margin,18,str(d.page))
  BookmarkedDoc(str(ROOT/(stem+'.pdf')),pagesize=(W,H),leftMargin=margin,rightMargin=margin,topMargin=26,bottomMargin=32,title=self.title,author='CP TimeSeries Experiment').build(story,onFirstPage=footer,onLaterPages=footer)


def make_master():
 d=Report('ERA5 东亚 ER3 实证实验总汇','四季模型、cPCA+LS / EOF 重建与完整图集')
 d.add('1. 主要结果：四季 ER3 工作秩及异常解释率',[
  '本报告对应原 REALDATA_EXPERIMENTS_MASTER_REVIEW_ZH.md 的 ERA5 部分，现以 ER3 为主算法，依据本地 MAT/CSV 重新核验并生成图像。四季使用完整正谱范围的 ER3，主alpha=.05，MAM/JJA/SON/DJF 的工作秩为37/38/41/38；不是旧r=17，也不是触顶的ER3 r=16。',
  '下表每季有两种空间表示，共8个成功重建模型。R²是已去六项背景的样本内异常能量解释率；R²W使用cos(latitude)面积权重、各压力层等权。全部四季最终采用lag 24的terminal max，未通过双侧配对。',
  '核心判断：ER3给出不依赖原小搜索上限的较丰富工作字典；cPCA+LS保留约68%–72%的加权异常能量，同阶EOF约89%–91%。它们是表示能力证据，不证明真实气象因子数等于该rank，也不构成预测成绩。'],table_main(),links=[('完整精度指标','tables/r2.csv'),('ER3 rank与alpha检查','tables/rank.csv')])
 rows=[['项目','已核验内容'],['数据','ERA5 pressure-level temperature；expver=1；逐小时；0.25°'],['空间','15–55°N，70–140°E；161×281×12；d=542892'],['压力/hPa','100,125,150,175,200,225,250,300,350,400,450,500'],['本地范围','2025-04-01 00 UTC—2026-04-30 23 UTC；9480小时；24个NetCDF文件'],['主分析','2025-04—2026-03；8760小时，按四季拟合'],['预处理','每季每位置独立估计：常数、实际时间线性项、24h正余弦、12h正余弦'],['时间缺口','MAM=2025年4–5月 + 2026年3月；不跨缺口构造任何lag pair'],['后续4月','720小时已在v5/r=17的表示留出检验中查看，不能再称从未使用']]
 d.add('2. 数据和预处理：完整核对本地时间轴',[
  '此处核对了文件真实time坐标、温度数组形状、经纬度、压力层、expver和连续小时索引；未下载新数据。再分析场是观测与模式同化的产品，网格点并非独立传感器样本。',
  '空间字典和系数均按未加权残差拟合，纬度权重只用于评分；“EOF的面积加权最优性”不能从当前未加权拟合推出。背景使用整个季节，因此当前结果定位为描述性重建。'],rows,widths=[1,4],links=[('实际文件清单','tables/data_inventory.csv'),('逐月覆盖与使用状态','tables/months.csv')])
 rows=[['季节','实际时间集合','n','共同有效T','d/T','背景加权解释率']]
 for s in SEASONS:
  st=next(x for x in ST if x['season']==s);a=metric(s,'cpca_ls');desc='2025-04/05 + 2026-03' if s=='MAM' else st['segments'][0]['start'][:10]+'—'+st['segments'][0]['end'][:10]
  rows.append([ZH[s],desc,str(st['n']),str(st['T']),f'{542892/st["T"]:.2f}',f'{a.backgroundWeightedR2:.4f}'])
 d.add('3. 四季不是四个独立重复；背景与异常须分开',[
  'n为该季观测数，T是分段感知的共同有效lag配对窗口。连续季扣除H=24，MAM两段分别扣除24；它不是扣除自相关后的独立样本量。MAM不能伪装成一个连续的2025年3–5月。',
  '秋季背景解释原始中心化加权能量约60.29%，因此加回背景后的总R²会显著高于异常R²。下表仅把背景贡献列清楚，不把它归给ER3或CP。'],rows,widths=[1,2.8,.6,.9,.8,1.2])
 rows=[['季节','rank(.05/.005/.001)','终端 + / − (.05)','xi(.05)','L* / U*','最终状态']]
 for s in SEASONS:
  q=R[(R.season==s)&np.isclose(R.alpha,.05)].iloc[0];rows.append([ZH[s],f'{RANK[s]} / {RANK[s]} / {RANK[s]}',f'{q.positive} / {q.negative}',f'{q.xi:.8f}',f'{q.Lstar} / {q.Ustar}','terminal, h=24'])
 d.add('4. ER3定义、完整正谱搜索和alpha敏感性',[
  '每侧使用降序正边缘幅值x，theta_j=x_(j+1)/x_j。ER3选最小k≥0，使随后三个theta都严格大于xi。三次确认沿特征值索引，不是三个滞后。两侧分开估计，计数相等且前r个边缘最大差≤0.1才在首个lag接受；否则在H=24取两侧rank最大值。',
  'xi来自按实际T=2136/2160/2184生成的99999个GOE第一特征值比值的下尾顺序统计量；三个alpha共用池，取ceil(m alpha)，不插值。先前小上限16均截顶；本次独立重放全部正谱上允许的候选，三组alpha共576个分支均确认平台，且最终rank与128缓存相同。',
  '表中L*/U*只是全lag分支计数的经验汇总，不是置信区间或已验证真实rank界。本次不据它们继续扩大模型。全谱检查解决候选截断问题，不证明ERA5的相关噪声满足GOE假设。'],rows)
 d.add('5. 四季逐lag双侧路径',[
  '完整保留lag 1–24。短lag时两侧高度不对称；四季最终都未通过双侧配对，故不能省略terminal状态，也不能把终端rank称为跨lag始终稳定的计数。'],fig='paths',caption='alpha=.05，正实线、负虚线；虚水平线为终端工作rank。使用每侧全部正谱确认平台，非人为rank=128截断。')
 d.add('6. ER3在什么位置确认连续平台',[
  '曲线是候选k之后三个相邻比值的最小值；首次严格超过xi才返回k。图仅放大前80个候选，实际核验使用完整正谱。终端平台起点谱幅度约22，而理想GOE边缘约2；比值缩放不变性不能据此证明已经进入真实噪声谱。'],fig='plateau',caption='lag24的正负侧平台；最终取两侧最大值。ERA5真实rank未知，平台位置是算法输出和工作预算。')
 d.add('7. cPCA+LS 与 EOF：四季 R² 柱状图',[
  '左为未加权异常R²，右为面积加权异常R²；同季、同rank、同残差及同评分支持。EOF未施加CP可分离约束，因此拥有更多空间自由度。高R²仅描述重建。'],fig='r2',caption='全部8个模型均成功。图中没有混入总温度R²、HOPE失败输出或旧r=17模型。')
 d.add('8. 重建误差与空间存储规模',[
  'cPCA+LS的固定字典由r个纬度×经度×压力向量外积组成；EOF的每一列可以是任意三维图案。同rank不等于同参数数目。下表空间数值数为直接存储r(161+281+12)与rd，均另有rn个时间系数；不是扣除可辨识性冗余后的统计自由度。',
  'EOF−CP的面积加权R²差为约18.70–22.31个百分点。它提示当前可分离字典的表示限制，不能独立证明所有CP拟合都达不到EOF，更不能用空间压缩比宣称预测或计算速度优越。'],table_metrics())
 rows=[['季节','受限Log-ER rank','CP R²W→ER3','EOF R²W→ER3','旧v5 r=17 CP/EOF','全谱Log-ER rank']]
 for s in SEASONS:
  old=H[(H.season==s)&(H.selector=='Log-ER')].set_index('algorithm');v5=H[(H.season==s)&(H.selector=='v5 rank17')].set_index('algorithm');fl=FULL[(FULL.season==s)&(FULL.full_search==1)].iloc[0]
  rows.append([ZH[s],str(int(old.iloc[0]['rank'])),f'{old.loc["cpca_ls","weighted_R2"]:.4f} → {metric(s,"cpca_ls").weighted_R2:.4f}',f'{old.loc["eof","weighted_R2"]:.4f} → {metric(s,"eof").weighted_R2:.4f}',f'{v5.loc["cpca_ls","weighted_R2"]:.4f} / {v5.loc["eof","weighted_R2"]:.4f}',str(int(fl['rank']))])
 d.add('9. 对旧Log-ER结论的必要修正',[
  '旧Log-ER选阶有rbar=16。后来的完整谱补充实验得到MAM/JJA/SON/DJF=1008/1028/1005/1005，最小比值主要出现在log截断归零附近。不能再写“Log-ER取消上限仍给2/2/4/12”，也不能把ER3对旧受限结果的重建改善外推为对完整谱Log-ER的胜利。',
  '下表的重建提升只与旧受限Log-ER比较。约1000的全谱Log-ER仅有选阶诊断，没有对应CP/EOF重建成绩；不填造缺失R²。旧v5 r=17来自旧分支上端点，当前ER3模型用终端rank，并非把旧“上界17”改名。'],rows,widths=[1,1.1,1.7,1.7,1.5,1.1])
 d.add('10. 各气压层重建表现',[
  '每层用本层加权异常能量作分母，各层R²不能直接算术平均成全域R²。当前压力层等权，并非按层厚或气柱质量加权。'],fig='levels',caption='ER3工作rank下的分层异常R²；完整12层×4季×2方法的96行数值见tables/levels.csv。')
 for alg,label in [('cpca_ls','cPCA+LS'),('eof','EOF')]:
  d.add(('11a. 东亚局部重建：' if alg=='cpca_ls' else '11b. 东亚局部重建：')+label,[
   '每个经纬格点先汇总12层的SSE与异常能量，再取1−SSE/energy；不是先算各层R²再平均。四季共用同一色标并保留负值。全域改善不保证所有格点改善。'],fig='spatial_'+alg,caption='面积权重在同一纬度格点的分子分母中抵消。这里展示的是局地样本内异常表示，而非温度均值地图或预测。')
 d.add('12. 图集阅读规则与HOPE适用性',[
  '下面四季每季6幅图：cPCA+LS空间图与时间系数、EOF空间图与时间系数、同数据跨rank对应、固定中间时刻重建与误差。所有图从ER3的r=37/38/41模型及其实际LS系数生成；未把旧r=17图重新贴标签。',
  '代表分量按“空间载荷×该系数样本标准差”的面积加权RMS取前3，保留原C编号。地图单位K/系数SD，系数图除以同一SD；两者乘积才是一项温度贡献。CP分量不正交，不应把各成分幅度平方相加成解释率。全部308个空间列的诊断另存CSV，主图展示24列。',
  '每个分量200与500hPa共用色标，但不同分量可有不同色限；整体符号任意。CP跨层水平形态只能缩放/翻号，所以±1的跨层相关是模型结构而非新发现。EOF允许随高度改变水平形态；相同C编号不表示跨季同一物理过程。',
  'HOPE原实现要求每个mode loading满列秩。压力维只有12，四季ER3 rank均大于12，因此原HOPE结构不适用。联合CP字典可满列秩，故CP+LS仍可计算；二者并不矛盾。本报告不截断rank到12，也不以伪逆修改HOPE后仍称为原算法。'])
 for s in SEASONS:
  r=RANK[s];st=next(x for x in ST if x['season']==s)
  for alg,label in [('cpca_ls','cPCA+LS'),('eof','EOF')]:
   selected=C[(C.season==s)&(C.algorithm==alg)&C.displayed].sort_values('mapRmsK',ascending=False)
   detail='；'.join(f'C{int(q.component)}在{int(q.strongestPressure)} hPa幅度最强（RMS {q.strongestRmsK:.3f} K/SD），该层绝对峰值{q.peakLat:.2f}°N、{q.peakLon:.2f}°E' for q in selected.itertuples())+'。'
   extra='CP地图的跨层形态一致性由可分离外积结构决定；联合LS随工作rank改变，保留同一空间列不代表系数幅度不变。' if alg=='cpca_ls' else 'EOF空间列是在未加权残差上得到的正交方向；同rank下空间自由度高于CP，不将编号直接与CP对应。'
   d.add(f'{ZH[s]}：{label}，ER3 r={r} 的空间与垂直结构',[detail,extra],fig=f'{s}_{alg}_maps',caption='代表列按整体加权地图RMS选取，未依据单帧拟合优劣挑分量。空间形态仅作描述，不命名未经外部变量支持的气象机制。')
   d.add(f'{ZH[s]}：{label} 对应时间系数',[
    f'对应上一页的相同分量，24小时段内滞后相关范围为{selected.acf24.min():.3f}–{selected.acf24.max():.3f}。持续性不等于24小时周期；这些系数由整段样本内观测估计，不是预报曲线。',
    'MAM按2025年4–5月与2026年3月分轴，不跨缺口连线；其余季节连续。横轴UTC，纵轴各分量标准化系数，幅度须与上一页K/SD地图结合。'],fig=f'{s}_{alg}_time',caption='cPCA+LS的系数为联合最小二乘解；EOF系数为对应正交投影。各分量符号可连同载荷一起翻转。')
  match=MATCH[MATCH.season==s].groupby('algorithm').absoluteCosine.mean()
  d.add(f'{ZH[s]}：与旧受限Log-ER工作rank的空间对应',[
   f'一对一绝对面积加权余弦匹配均值：cPCA+LS={match["cpca_ls"]:.6f}，EOF={match["eof"]:.6f}。所有新旧字典来自同一残差，采用同一最大rank嵌套基底。',
   '因此接近1主要是已有前导空间方向被保留的构造结果，不是新成分跨期稳定的独立证据。联合LS会改变时间系数，不应从空间匹配推出逐项温度贡献完全相同。'],fig=f'{s}_match',caption='纵轴旧低rank列，横轴ER3工作rank列；完整匹配表保留列编号，不做跨季身份假定。')
  d.add(f'{ZH[s]}：观测异常、ER3重建与误差',[
   f'选取预先固定的窗口中间帧，第{st["snapshotIndex"]}/{st["n"]}帧，{st["snapshot"]} UTC。观测从实际残差块读取，并与已存观测抽样行逐值核验；不是模型生成的“真值”。',
   '每个压力层一整行共用色标。误差为重建减观测，红色偏暖、蓝色偏冷。单帧提供局部形态示例，不能替代该季总体指标，也不构成样本外预测。'],fig=f'{s}_recon',caption=f'全部模型为ER3 r={r}；显示200/500hPa去背景异常，不含确定性背景。')
 d.add('13. 是否需要补样本外和下载数据',FORECAST_PARA[:4],links=[('详细预测与下载建议','advice.md'),('本地数据清单','tables/data_inventory.csv'),('原v5表示检验（历史，不是ER3）','tables/old_holdout.csv')])
 d.add('14. 计算状态、核验与写作文件',[
  '本次新完成的是：从全正谱独立重放三组alpha、核对校准顺序统计量、按保存的每格SSE/能量重新计算8个模型R²、验证CP/EOF投影能量恒等式、重绘30幅ER3图、计算308个空间列诊断，并审计24个NetCDF的实际覆盖。没有重做全季拟合，没有新增ER3留出或预测成绩。',
  '图集的24幅逐季图和6幅概览均提供PNG与单独PDF；主报告完整收录。逐次输入文件的SHA-256和数值核验在check/中。旧原始目录和旧Log-ER报告保留。',
  '本地找到了用户指定的两份原始综述Markdown；同名原综述PDF不在本工作区检索结果中。因此本次以两份原Markdown的结构、已存在的ERA5专项PDF及实际MAT/CSV为依据，不声称已逐页审阅缺失的原综述PDF。'],links=[('四季完整评分','tables/r2.csv'),('全部空间列诊断','tables/components.csv'),('数值检查','check/checks.json'),('来源文件SHA-256','check/sources.json'),('可复现图像脚本','scripts/make_assets.py'),('文档生成脚本','scripts/write_reviews.py')])
 d.write('master')
 return d


def make_advice():
 d=Report('ERA5 东亚 ER3：结果判断与论文建议','围绕四季低维表示、样本外检验和数据增补')
 d.add('1. 先给判断：ER3可以作为主方法，但证据要分层',[
  '现有证据足以把ER3作为本文在ERA5上的主要工作秩选择器：完整正谱搜索给出MAM/JJA/SON/DJF=37/38/41/38，且本次检查alpha=.05/.005/.001结果相同。它消除了原rbar=16对ER3的截断，得到可用于重建和解释的较丰富字典。',
  '可写“ER3支持紧凑的季节异常表示”，不宜写“已准确识别真实气象因子数”或“解决了所有低估”。全季拟合、全谱内部稳定、独立跨期稳定、未知未来预测是四层不同证据。目前前两层已有结果，ER3的后两层尚无评分。'],table_main(),links=[('完整图集与核验','master.md')])
 d.add('2. 为什么同阶EOF更高，却不否定CP的价值',[
  '对同一个异常矩阵Y，CP固定空间字典V由纬度、经度、压力向量的外积组成；联合LS仅求F=(VᵀV)⁻¹VᵀY，不选rank、不更新空间载荷，也不是CP-ALS。预测还需要另一个时间动力学模型来预测未来F。',
  'EOF为未加权截断SVD，在未加权Frobenius误差下是rank≤r矩阵重建的最优基准。当前CP空间限制更强，且不保证找到全局最优CP解，因而EOF更高的样本内R²是合理现象。面积加权评分未用于当前EOF拟合，不可直接引用加权最优性。',
  '每个CP空间列只需454个数，EOF每列542892个数，直接空间存储比约1195.8；该比不含时间系数、辅助缓存或计算，也不是自由度或泛化优势。正文可强调可分离结构与紧凑表示，再客观报告解释率差距。'],table_metrics())
 d.add('3. 哪些旧结论需要随ER3一起更新',[
  '原Log-ER的rbar=16与完整谱搜索得到完全不同的输出：约2–12与约1000。旧低rank的R²仍是有效历史对照，但比较时必须写清“受限Log-ER”；目前没有完整谱Log-ER的重建成绩。不能借旧表宣称ER3战胜无上限Log-ER。',
  'ER3的全lag经验L*为59/63/67/61，明显高于终端rank；它提醒跨lag计数与理论目标存在张力，不能把这几个数当已成立真实rank界，更不能把旧r=17上端点的解释直接搬来。四季仍是terminal，GOE校准对ERA5相关噪声没有严格整体错误率保证。',
  'HOPE原始结构在压力mode=12而rank>12时不适用；正文成功方法为cPCA+联合LS和EOF。不要把CP+LS称为已完成ER3+原HOPE，也不要将未实现的修改HOPE补成成功结果。'],fig='r2',caption='同样本异常R²直接支持表示比较；预测、跨年泛化和物理因子身份仍需额外证据。')
 d.add('4. 图像interpretation怎么写：先描述，再验证',[
  '建议正文采用四季rank/R²总表、全lag路径，以及一季完整的“载荷—时间系数—重建”链条；其余三季完整图放补充材料。master.pdf已经提供四季全部链条。',
  '以MAM为例，cPCA+LS代表列C1/C6/C7的最强层为350/400/200hPa，对应面积加权幅度约2.509/1.506/1.433 K/系数SD；它们描述空间异常变化，不独立识别季风、急流或天气系统的因果机制。',
  'CP的跨层同形或反号由模型约束强加；24h系数自相关反映持续性，不是周期性证明。同数据跨rank余弦≈1主要源于嵌套基底，不是跨时间验证。'],fig='MAM_cpca_ls_maps',caption='本图为ER3 r=37，按新LS系数SD缩放；不是旧r=17图。')
 d.add('5. 样本外分两件事：表示迁移与真正预测',[
  '固定训练字典后，用目标观测求Ftest并重建，回答“这组空间方向在新时期还能表示多少变化”。它不检验未知未来时间系数能否预测，可作为预测的表示上限。',
  '真正预测要求在起点t只用≤t的观测，先预测F(t+h)，再加训练侧背景得到Xhat(t+h|t)。若用Y(t+h)求LS系数再报告预测R²，目标信息已经泄漏。',
  '若文章主旨是秩与表示，建议优先补ER3的时间块/跨月份固定字典检验；若要在摘要或结论中写预测优势，则必须加入独立预测实验。一个简单、透明的AR预测对照就能回答初步问题，不必立即换成复杂深度天气模型。'],rows=[['证据','目标温度用于什么','当前ER3状态'],['样本内重建','用于背景、rank、空间基与系数拟合','四季已完成'],['留出表示','只允许求测试系数，不重估冻结空间基','尚无ER3评分；旧r=17结果不可冒名'],['未来预测','目标温度只能最后用于评分','尚无ER3评分；需训练端动力学']])
 d.add('6. 不下载即可做：具体时间回测方案',[
  FORECAST_PARA[1],FORECAST_PARA[3],
  '下表是建议方案，尚未运行。日期按UTC全天。可在验证完成后用训练+验证重新估计参数一次，再冻结空间字典与背景，在测试期滚动更新已观测历史系数并预测；必须对所有方法一致。MAM不能让2026年3月进入预测2025年5月的训练。'],forecast_plan(),widths=[.9,2,1.4,1.4,2.6])
 d.add('7. 无泄漏预测：训练、选参和滚动起点',PRED_RULES[:4])
 d.add('8. 预测评分：必须赢过什么，怎么解释R²',PRED_RULES[4:]+[
  '已有Log-ER pilot只给很有限的参考：rank=7的cPCA+LS在6小时RMSE=2.628K而持续性=1.417K，24小时为2.442K对持续性2.927K；EOF对应2.007K和2.374K。这只是旧pilot的单次小范围结果，不是ER3证据，也不支持所有跨度都优于持续性。'],rows=[['推荐输出','含义'],['每季、每跨度RMSEW/MAEW','物理单位K，使用同一测试起点和12层支持'],['持续性skill、背景skill','明确分别为1−SSE_model/SSE_baseline'],['固定字典留出R²','表示上限，单列而不叫预测'],['按日配对损失、分层/空间误差','显示季内波动和局部退化，保留负skill'],['数据量与更新规则','列训练T、训练选rank、起点数、跨度及模型是否重估']])
 d.add('9. 是否需要额外下载：分目标回答',[FORECAST_PARA[2],FORECAST_PARA[4],FORECAST_PARA[5]],rows=[['目标','是否先下载','建议'],['先检验预测流程可行性','不需要','已有四季时间块回测，重新训练完整流程'],['ER3对4月的迁移比较','不需要','明确该月旧方法已查看；属于开发/探索性验证'],['新增未在此前工作中使用的春季测试','建议','冻结方案后补2026年5月；先查发布状态'],['四季跨年泛化','需要更多年份','补早期完整年做回顾性检验，或等待后续完整四季']])
 d.add('10. 下载规格、成本与研究主张边界',[FORECAST_PARA[6],
  '先保留同一变量、空间网格、压力层和小时频率，使改进能归因于模型而非数据口径变化。若只下载部分高度、区域或6小时采样，可另作低成本pilot，但不能与当前全域逐小时R²直接混在一张主表。',
  'ERA5未来时间段留出检验评估的是再分析序列上的回顾性时间预测，并不自动等于实时业务预报：再分析的同化信息、发布延迟和产品版本与实时可获得信息不同。若要声称业务天气预报性能，还须另定义实时信息集及NWP基线。',
  '当前最有价值的最小补充：同一训练流程同时输出固定字典留出表示R²与6h/24h预测skill，cPCA+LS和EOF采用同类AR，配持续性/季节朴素/背景基线。先用已有数据调通，再决定是否为确认性证据补一个未用月份；不必在看到结果前下载大量年份。'])
 d.add('11. 可直接改写进论文的结果段',[
  '在东亚15–55°N、70–140°E的逐小时ERA5气压层温度上，我们分别对四季移除位置相关的六项确定性背景，并在分段有效滞后窗口上应用ER3。使用GOE第一特征值比值的下尾校准（alpha=.05），完整正谱搜索分别给出春、夏、秋、冬的工作秩37、38、41、38；alpha=.005和.001下最终工作秩相同。四季均未满足双侧配对条件，最终结果取lag24两侧计数的最大值。',
  '在上述工作秩下，cPCA空间字典经联合最小二乘恢复时间系数后，面积加权季内异常R²分别为0.723、0.685、0.694、0.684；同阶EOF为0.910、0.896、0.891、0.907。该差异体现当前可分离字典相对于自由空间基的表示代价，同时CP空间载荷具有显著更低的直接存储规模。',
  '这些结果是同样本表示诊断；工作秩不被解释为已知真实气象因子数，GOE参考校准也不提供相关再分析误差下的整体名义误报保证。空间与时间图像用于描述可表示的异常形态；对跨期稳定性和未来预测的主张需由另行的训练端选阶、背景估计和样本外评测支持。',
  '以上段落只使用已完成ER3结果。不得把建议的预测方案或旧r=17的4月表示R²写入“ER3已完成预测验证”。'],links=[('完整精度及图集','master.md'),('可引用主表CSV','tables/r2.csv'),('rank敏感性CSV','tables/rank.csv')])
 d.add('12. 执行优先级与交付索引',[
  '优先级1：用本次四季ER3表格和图替换正文旧Log-ER/r=17的主展示；保留明确标注搜索域的历史对照，修改“真实rank”“全流程5%错误率”等超出证据的表述。',
  '优先级2：按第6–8页方案做训练端重估的时间回测，同时报告留出表示与预测，检验rank增加是否改善可预测信号，而不只是多解释样本内能量。',
  '优先级3：流程冻结后再补未用的新月份；若要求四季跨年结论则规划完整年度。4月已有数据可以做开发比较，但不能重新宣称其从未用于模型判断。',
  '本次实际完成综述、图像和核验，以及具体样本外实验设计；没有执行新预测或下载。所有图像均有单独PDF/PNG，文字为Markdown/PDF；目录名er3_review和主文件master/advice保持简短便于携带。'],links=[('实验总汇PDF','master.pdf'),('实验总汇Markdown','master.md'),('本地数据覆盖','tables/months.csv'),('来源记录','check/sources.json'),('数值核验','check/checks.json')])
 d.write('advice');return d


def main():
 a=make_master();b=make_advice()
 definitions=forecast_plan();pd.DataFrame(definitions[1:],columns=definitions[0]).to_csv(ROOT/'tables/proposed_splits.csv',index=False)
 old=pd.read_csv(P/'v5_realdata_ERA5/Interpretation_val/tables/representation_metrics.csv');old[old.season=='APR2026'].to_csv(ROOT/'tables/old_holdout.csv',index=False)
 pd.DataFrame(table_main()[1:],columns=table_main()[0]).to_csv(ROOT/'tables/main_table.csv',index=False)
 (ROOT/'README.md').write_text('''# ERA5 东亚 ER3 汇总

- [实验总汇 PDF](master.pdf) · [Markdown](master.md)：四季 ER3 主表与完整图集。
- [结果判断及论文建议 PDF](advice.pdf) · [Markdown](advice.md)：低维表示、样本外预测设计、是否下载数据。
- `figs/`：30幅新绘ER3图，PNG与单独PDF。
- `tables/`：R²、rank、全部组件诊断、NetCDF覆盖、建议时间划分。
- `check/`：数据与图像来源、数值检查；`scripts/`：复现代码。

重绘：`python3 scripts/make_assets.py`；重建报告：`python3 scripts/write_reviews.py`。

阅读Markdown/PDF和图表可离线完成；重新执行脚本需原项目的v4/v6数据缓存。沿用上一级已保存ER3模型，仅新增核验和可视化。未运行新预测、未下载数据。2026年4月已被旧v5/r=17表示检验使用，不是从未看过的新测试集。
''')
 print('REPORTS_COMPLETE',len(a.pages),'master sections;',len(b.pages),'advice sections')
if __name__=='__main__':main()
