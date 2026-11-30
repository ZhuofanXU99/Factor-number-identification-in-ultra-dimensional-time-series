"""Comprehensive updated master and evidence-based advice, all values from tables."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from report_style import Report,ROOT
TAB=ROOT/'tables';V6=ROOT.parent;S=['MAM','JJA','SON','DJF'];ZH={'MAM':'春季','JJA':'夏季','SON':'秋季','DJF':'冬季'};A=['cpca_ls','eof'];AN={'cpca_ls':'cPCA+LS','eof':'EOF'}
M=pd.read_csv(TAB/'r2.csv');R=pd.read_csv(TAB/'rank.csv');L=pd.read_csv(TAB/'loger.csv');F=pd.read_csv(TAB/'forecast_24h.csv');REP=pd.read_csv(TAB/'representation_metrics.csv');C=pd.read_csv(TAB/'components.csv');WIN=pd.read_csv(TAB/'window_24h.csv');EARLY=pd.read_csv(TAB/'early_late_forecast.csv');DE=pd.read_csv(TAB/'forecast_decomposition.csv');TR=pd.read_csv(TAB/'temporal_representation.csv');P=json.loads((ROOT/'protocol.json').read_text())
RK={s:int(R[(R.season==s)&np.isclose(R.alpha,.05)].iloc[0]['rank']) for s in S}
def metric(s,a):return M[(M.season==s)&(M.algorithm==a)].iloc[0]
def forecast(s,a,sel='ER3'):return F[(F.season==s)&(F.algorithm==a)&(F.selector==sel)].iloc[0]
def baseline(s):return F[(F.season==s)&(F.algorithm=='persistence')].iloc[0].weighted_RMSE_K
def fmt(x,d=3):return f'{x:.{d}f}'
def main_table():
 return [['季节','全季ER3 rank','CP R²W','EOF R²W','CP重建RMSE/K','EOF重建RMSE/K']]+[[ZH[s],RK[s],fmt(metric(s,'cpca_ls').weighted_R2,4),fmt(metric(s,'eof').weighted_R2,4),fmt(metric(s,'cpca_ls').weighted_RMSE_K),fmt(metric(s,'eof').weighted_RMSE_K)] for s in S]
def forecast_table():
 return [['季节','预测rank','Persistence/K','CP RMSE/K','CP skill','EOF RMSE/K','EOF skill']]+[[ZH[s],int(forecast(s,'eof')['rank']),fmt(baseline(s)),fmt(forecast(s,'cpca_ls').weighted_RMSE_K),f'{forecast(s,"cpca_ls").skill_vs_persistence:+.3f}',fmt(forecast(s,'eof').weighted_RMSE_K),f'{forecast(s,"eof").skill_vs_persistence:+.3f}'] for s in S]
def add_train_test_summary(d):
 agg=pd.read_csv(TAB/'daily_aggregation_check.csv');tt=pd.read_csv(TAB/'train_test_metrics.csv')
 rows=[['季节','EOF前6日/K','EOF后7日/K','EOF全窗/K','Persistence全窗/K','EOF胜出日/13日']]
 for s in S:
  q=agg[(agg.season==s)&(agg.algorithm=='eof')].iloc[0]
  rows.append([ZH[s],fmt(q.first6_RMSE),fmt(q.last7_RMSE),fmt(q.pooled_RMSE),fmt(baseline(s)),int(q.days_better_than_persistence)])
 d.add('21b. Section 21与27、28：全窗、逐日和相对误差',[
  'Section 21每个数汇总整个测试窗的52次起报；Section 27把同一批误差按13个起报日拆开，每日4次。若第d日的RMSE为R_d，则全窗RMSE=sqrt[(R_1²+…+R_13²)/13]，不是某天的值，也不是每日RMSE的算术平均。',
  '按前6日/后7日汇总，则全窗RMSE=sqrt[(6×RMSE前²+7×RMSE后²)/13]。较大的误差以平方进入，因此头几天胜出并不保证全窗胜出。Section 28是同日skill=1−MSE模型/MSE持续性；全窗skill须汇总分子分母，也不能直接平均每日skill。',
  '夏季EOF前6日合并为2.107 K，persistence为2.093 K，仍略差；某些早期单日可以胜出。下表保留全部日期，统计口径与Section 21完全一致。'],rows,links=[('逐日与全窗核对','tables/daily_aggregation_check.csv')])
 rows=[['季节/窗','方法/r','训练重建','测试表示','训练24h拟合','测试24h预测','持续性训练/测试']]
 for s in S:
  q=tt[tt.season==s]
  def value(task,part,a):return float(q[(q.task==task)&(q.split==part)&(q.algorithm==a)].iloc[0].weighted_RMSE_K)
  for a in A:
   rows.append([f'{ZH[s]}/{int(q.iloc[0].train_days)}天',f'{AN[a]}/{int(forecast(s,a)["rank"])}',
    fmt(value('representation','train',a)),fmt(value('representation','test',a)),fmt(value('24h','train',a)),fmt(value('24h','test',a)),
    fmt(value('24h','train','persistence'))+'/'+fmt(value('24h','test','persistence'))])
 d.add('21c. 完整训练窗与测试窗：RMSE并列核对',[
  '单位均为K，采用相同面积和压力层权重。最终训练窗含开发训练与验证数据：春夏78天、秋77天、冬76天，由验证成绩选定；预测rank为34/34/35/32，不使用全季rank或全季模型。',
  '训练重建及测试表示覆盖各窗全部逐小时数据；两者系数由当时温度投影得到，测试表示读取目标观测。训练24h拟合与测试24h预测均每6h起报、评价+24h；训练起点从第2日开始，所有目标落在训练内，四季分别304/304/300/296次；测试各52次。',
  '训练24h使用整个训练窗估计的背景、字典、rank和AR，因此是样本内拟合诊断，不能当成无泄漏历史回测。测试24h沿用原来的因果预测。表示与预测两列的时间支持不同，不能直接相减当动态误差；同目标精确分解见Section 30。'],rows,widths=[1,1.3,1,1,1.1,1.1,1.5],links=[('完整精度训练/测试指标','tables/train_test_metrics.csv'),('新增计算核验','check/train_test.json')])
 d.add('21d. 类比Section 10：训练与测试的异常解释率',[
  '同一最终训练字典和冻结训练背景，分别在训练和测试观测上求系数。图左为训练重建，图右为测试表示；两者分母分别为本窗口减去训练背景后的异常能量。该图用于比较表示适应性，预测成绩另见下一页。'],fig='train_test_r2',caption='ER3完整训练窗；全部逐小时观测。测试表示使用目标信息，不是24h预测。')
 d.add('21e. 训练／测试RMSE柱状图：表示与24h分别比较',[
  '左图比较训练重建与测试表示；右图比较训练24h样本内拟合与测试24h样本外预测，并加入同一时间支持的persistence。浅色斜线为训练，深色为测试。不同窗口的天气组成不同，差距不能完全归因于过拟合。'],fig='train_test_rmse',caption='全部数值来自同一最终训练模型；训练24h为拟合诊断，测试24h与Section 21精确一致。')
def add_train_test_maps(d):
 snapshots=pd.read_csv(TAB/'train_test_snapshots.csv')
 percentages=pd.read_csv(TAB/'snapshot_percentages.csv')
 d.add('32p. 阅读温度图：K、气压与高度',[
  'K是开尔文，绝对温度越大越暖。摄氏温度=T(K)−273.15；273.15 K=0°C，250 K=−23.15°C，220 K=−53.15°C。温差1 K等于温差1°C，故RMSE=2 K与RMSE=2°C表示同样大小的温差；误差不减273.15。',
  'hPa是百帕，1 hPa=100 Pa；气压主要对应上方空气柱的重量，通常越高气压越低。500 hPa层通常低于200 hPa层。气压面不是固定海拔平面，其实际高度随地点、季节和天气变化，下表只给标准大气近似值。',
  '对流层温度通常随高度升高而降低，标准大气参考递减率约6.5 K/km，但实际会有逆温。200 hPa可接近对流层顶或下平流层；平流层中温度可随高度升高而升高，因此不能把“更低气压”等同于“始终更低温度”。',
  '气压、密度和温度共同满足气体状态关系；只知道气压不能确定温度。同一对气压面之间，较暖空气柱一般更厚、两层间距更大。本报告画的是固定气压层上的温度，不是地面温度或同一固定高度的温度。'],[
  ['气压层','标准大气近似高度（海拔）','在本图中的含义'],['500 hPa','约5.6 km','相对较低，常位于对流层中部'],['300 hPa','约9.2 km','常位于对流层上部'],['200 hPa','约11.8 km','较高，位置可能接近对流层顶'],['100 hPa','约16.2 km','更高，与对流层顶/平流层位置依纬度而异']])
 d.add('32q. 百分比图定义：绝对温度比值与有符号误差',[
  '每张训练重建或测试预测的K图后，紧接同一时刻、同一模型的百分比图。左半部分：重建/预测比值=100×估计温度(K)/真实温度(K)，100%为准确，超过100%偏暖、低于100%偏冷。右半部分：有符号误差=100×[估计温度(K)−真实温度(K)]/真实温度(K)，0%为准确，红正蓝负。',
  '例如真实250 K、估计252 K：比值100.8%，误差+0.8%，实际温差+2 K；估计248 K则为99.2%、−0.8%、−2 K。两个百分比相差100个百分点，表达同一相对偏差；真实值自身的比值恒为100%，因此不重复画一列常数图。',
  '分母统一用原始开尔文温度，不用摄氏温度或去背景异常。摄氏零点是人为基准，跨0°C会使比例失真；异常也可能接近零或为负。本图相对的是绝对温度，百分比小不代表天气变化预测得好；它不是R²、方差解释比例或预测正确率，仍应结合K误差与persistence比较。',
  '同季同层的训练、测试第1/7/13日及全部方法共用对称色标，无截断。左边以100%为中心、右边以0%为中心；红色高估、蓝色低估。图示200/500hPa，页脚的MAPE为全部12层逐格点绝对百分比误差的面积加权平均，不能与带符号平均误差混用。'],links=[('百分比完整指标','tables/snapshot_percentages.csv'),('共享色标范围','tables/percentage_color_scales.csv'),('百分比数值核验','check/percentages.json')])
 for s in S:
  q=next(v for v in P['seasons'] if v['season']==s);rank=int(forecast(s,'eof')['rank'])
  d.add(f'32a. {ZH[s]}：完整窗口的温度RMSE空间分布',[
   f'最终训练{q["final_n"]//24}天、ER3 r={rank}。前两列汇总训练窗全部小时的重建误差；后三列汇总测试全部52个24h目标。每格点先平均平方误差再开方；200/500hPa、所有方法使用共同色标，未截去高误差。',
   '训练与测试列评价任务不同；此图展示误差在哪里。全域RMSE需把局地RMSE平方后按面积与12层汇总再开方，不能直接平均图上的RMSE或只平均这两层。'],fig=f'{s}_train_test_rmse_maps',caption='温度误差单位K；训练重建与测试预测并列，完整12层指标见Section 21c。')
  d.add(f'32b. {ZH[s]}：训练窗口真实温度、重建与误差',[
   '固定取训练中间日12 UTC，不按重建好坏挑帧。前3列是原温度、CPCA+LS及EOF重建（均已加回训练背景），后2列是重建减真实温度。各压力层的温度图共用色标，误差图共用以0为中心的独立色标。'],fig=f'{s}_train_window_snapshot',caption='200/500hPa；原温度单位K，误差正值表示偏暖。使用最终训练模型，不是Section 15的全季描述性模型。')
  ps=percentages[(percentages.season==s)&(percentages.split=='train')&(percentages.pressure_hpa=='all12')].set_index('algorithm')
  pct_values='、'.join(AN[a]+' '+fmt(ps.loc[a,'weighted_MAPE_pct'])+'%' for a in A)
  d.add(f'32b%. {ZH[s]}：训练重建比值与误差百分比',[
   '与上一页完全相同的训练中间时刻。左2列=100×重建温度/真实温度；右2列=100×(重建−真实)/真实，分母均用K。左侧100%、右侧0%表示准确；红色高估偏暖、蓝色低估偏冷。',
   '同季同层所有训练与测试百分比页共用色标。比值反映相对于绝对温度的偏差，不是异常解释率或准确率；原始温差大小请与上一页K图一起看。'],fig=f'{s}_train_window_percent',caption='图示200/500hPa；此帧全12层面积加权MAPE：'+pct_values+'。')
  for day in [1,7,13]:
   origin=pd.Timestamp(q['start'])+pd.Timedelta(hours=q['final_n']+(day-1)*24+12);target=origin+pd.Timedelta(hours=24)
   ss=snapshots[(snapshots.season==s)&(snapshots.split=='test')&(snapshots.day==day)].set_index('algorithm')
   values='、'.join(AN.get(a,'persistence')+' '+fmt(ss.loc[a,'weighted_RMSE_K']) for a in A+['persistence'])
   d.add(f'32c. {ZH[s]}：测试第{day}日起报的24h温度与误差',[
    f'固定起点{origin:%Y-%m-%d %H}:00 UTC → 目标{target:%Y-%m-%d %H}:00 UTC。前4列为真实温度与CPCA+LS、EOF、persistence预测；后3列为各自预测减真实温度。真实温度图与预测图共用各层色标，误差使用独立的对称色标。',
    '第1、7、13日均固定取12 UTC；同季同层的三个日期共用温度／误差色标，未按效果挑帧。这一帧仅为当天4次起报之一，不等于Section 27当日汇总或Section 21全窗值。'],fig=f'{s}_test_window_day{day:02d}',caption='图示200/500hPa，正误差偏暖。此次起报的全12层加权RMSE/K：'+values+'。')
   ps=percentages[(percentages.season==s)&(percentages.split=='test')&(percentages.day==day)&(percentages.pressure_hpa=='all12')].set_index('algorithm')
   pct_values='、'.join(AN.get(a,'persistence')+' '+fmt(ps.loc[a,'weighted_MAPE_pct'])+'%' for a in A+['persistence'])
   d.add(f'32c%. {ZH[s]}：测试第{day}日预测比值与误差百分比',[
    f'与上一页同一起点{origin:%Y-%m-%d %H}:00 UTC → 目标{target:%Y-%m-%d %H}:00 UTC。左3列为CPCA+LS、EOF和persistence的100×预测/真实；右3列为100×(预测−真实)/真实，均用开尔文温度。',
    '比值以100%为中心，误差以0%为中心；红色高估、蓝色低估。与本季其他训练/测试百分比页共用各层色标，完整保留极值。该图对应一次24h起报；百分比不是R²或准确率，仍需结合K图与persistence。'],fig=f'{s}_test_window_day{day:02d}_percent',caption='图示200/500hPa；此次起报全12层面积加权MAPE：'+pct_values+'。')
def chronology_table():return [['季节','训练','验证（14天）','测试（14天）','最终窗']]+[[ZH[s['season']],s['start']+'—'+s['train_end'],str(pd.Timestamp(s['train_end'])+pd.Timedelta(days=1))[:10]+'—'+s['val_end'],str(pd.Timestamp(s['val_end'])+pd.Timedelta(days=1))[:10]+'—'+s['test_end'],str(s['final_n']//24)+'天'] for s in P['seasons']]
def early_table():
 rows=[['季节','方法','前6日起点 RMSE/K','后7日起点 RMSE/K','前6日 skill','后7日 skill']]
 for s in S:
  for a in A:
   q=EARLY[(EARLY.season==s)&(EARLY.algorithm==a)].set_index('part');rows.append([ZH[s],AN[a],fmt(q.loc['first6','RMSE']),fmt(q.loc['last7','RMSE']),f'{q.loc["first6","skill"]:+.3f}',f'{q.loc["last7","skill"]:+.3f}'])
 return rows
def daily_findings():
 increased=[];relative=[]
 for s in S:
  for a in A:
   q=EARLY[(EARLY.season==s)&(EARLY.algorithm==a)].set_index('part')
   if q.loc['last7','RMSE']>q.loc['first6','RMSE']:increased.append(ZH[s]+AN[a])
   if q.loc['last7','skill']<q.loc['first6','skill']:relative.append(ZH[s]+AN[a])
 if len(increased)==8 and len(relative)==8:
  return '全部8个季节×方法配置的后7日RMSE都高于前6日，相对persistence的skill也全部下降；因此本次数据支持“后半段较差”的观察。但逐日并非严格单调，这不等于时距变长或已经识别退化原因。'
 return f'后7日起报的绝对RMSE高于前6日的配置有{len(increased)}/8个：'+('、'.join(increased) or '无')+'。相对persistence的skill下降有'+str(len(relative))+'/8个：'+('、'.join(relative) or '无')+'。变化须按季节和方法分别解释。'
def make_master():
 d=Report('ERA5 东亚实证实验总汇：完整春季更新版','四季选阶、空间表示、跨期诊断与24h样本外预测')
 d.add('1. 总结：表示能力与预测成绩分别判断',[
  '本报告更新此前er3_review/master。主年度改为连续2025-03-01—2026-02-28；春季使用2025年3—5月，替换旧2025年4—5月加2026年3月的拼接春季。四季全季背景、谱、ER3/LogER、CP/EOF及固定rank重建均重新计算。预测单独使用训练端拟合，未使用全季字典。',
  f'全季ER3工作秩按春夏秋冬为{RK["MAM"]}/{RK["JJA"]}/{RK["SON"]}/{RK["DJF"]}。它是算法输出的表示预算，不能解释为已知真实气象因子数。下表是样本内异常表示，不是预测。',
  '本轮完整数据的24h回测：ER3+EOF在春、秋、冬的点估计优于persistence，夏季仍落后；ER3+cPCA+LS仅秋季胜出。没有得到四季全部胜出的配置。固定r=8/16/24、五档窗口及全部负结果都在后文报告。'],main_table(),links=[('重建指标','tables/reconstruction.csv'),('24h指标','tables/forecast_24h.csv'),('论文判断','advice.md')])
 d.add('2. 实验更新范围与版本关系',[
  '范围沿用此前这份master的ERA5东亚实验。新增3月只改变ERA5数据；HCP等其他数据集没有变化。本报告把旧实证问题逐项更新，同时保留旧报告作为可追溯的历史记录。'],[
  ['实验块','本次处理','当前证据'],['v4/v5/v6四季全季选阶与重建','四季重新拟合；更新LogER cap16/full、alpha、r17与ER3','全季描述性表示'],['旧ER3空间/时间解释图集','由新模型重绘四季24幅图','分量形态，非物理机制识别'],['r17早晚28天表示与稳定性','四季重算；春季早段现为2025年3月','双向迁移，反向不叫预测'],['2026年春季跨期表示','MAM2025字典迁移到2026年3/4月','这些月份此前已查看'],['ER3与r8/16/24预测','完整数据、统一14天验证、只按24h调参重算','32个预测配置'],['完整数据五档训练窗','复核并汇入已完成的20窗口/40模型','探索性敏感性'],['旧pilot、47/61天春季','作为历史版本记录，主结论使用完整数据','不冒充当前成绩']],widths=[2,3,2])
 d.add('3. 数据归档：10224小时与完整主年度',[
  'v4_realdata_ERA5现有26个NetCDF文件，连续覆盖2025-03-01 00 UTC—2026-04-30 23 UTC，共10224小时。新增2025年3月744小时已完成GRIB语义、NetCDF、时间坐标和SHA-256核验；旧9480小时保持一致。',
  '变量是ERA5气压层temperature，单位K；不是2米温度。区域15–55°N、70–140°E，0.25°逐小时，共161×281×12=542892个空间层单元；expver=1。层间等权，不是按气柱质量加权。'],[
  ['时间范围','小时数','本报告用途'],['2025-03—2026-02',8760,'连续完整四季主年度；描述性重建和时间回测'],['2026-03',744,'先前拼接春季使用过；本版仅作跨年表示诊断'],['2026-04',720,'先前r17留出表示使用过；本版更新迁移诊断'],['2025-03新增数据',744,'3月1—17日新下载408小时；18—31日归档336小时']],links=[('完整文件清单','tables/data_inventory.csv'),('月度角色','tables/months.csv')])
 old=pd.read_csv(V6/'er3_review/tables/r2.csv');rows=[['季节','旧→新rank','旧→新 CP R²W','旧→新 EOF R²W']]
 for s in S:
  q=old[old.season==s].set_index('algorithm');rows.append([ZH[s],f'{int(q.loc["eof","rank"])} → {RK[s]}',f'{q.loc["cpca_ls","weighted_R2"]:.4f} → {metric(s,"cpca_ls").weighted_R2:.4f}',f'{q.loc["eof","weighted_R2"]:.4f} → {metric(s,"eof").weighted_R2:.4f}'])
 d.add('3a. 与旧master的实际变化',[
  '春季是把旧2026年3月替换为新下载的2025年3月，形成连续春季；两个版本春季都含2208小时，但数据时段、六项背景和滞后配对不同。总档案增加744小时，主分析年度仍为8760小时。',
  '因此春季样本内R²下降不能被解释为“补数据导致模型变差”的纯因果效应；新模型面对不同的连续天气序列。夏秋冬时段未变，本轮重算复现旧指标。预测则用更长的2025年春季训练历史，在独立的时间切分下评价。'],rows)
 rows=[['季节','完整季节','n','有效T=n−24','背景加权解释率']]
 for s in S:
  q=next(z for z in P['seasons'] if z['season']==s);rows.append([ZH[s],q['start']+'—'+q['test_end'],q['total_n'],q['total_n']-24,fmt(metric(s,'eof').backgroundWeightedR2,4)])
 d.add('4. 时间划分与六项背景的边界',[
  '每季各位置拟合截距、真实时间线性项、24h与12h正余弦。全季描述性结果使用全季背景；预测背景仅在训练端估计，并沿用训练时间原点/中心/尺度外推。不能把全季去趋势残差用于本季测试。',
  'T是滞后共同窗口长度，不是扣除自相关后的独立样本量。四季是同一地区不同季节，不能当四个独立总体重复；数百万网格点也不是独立样本。异常R²的分母为去背景能量，与原温度总R²不同。'],rows)
 rows=[['季节','rank α=.05/.005/.001','终端正/负侧','停止lag','状态','ξ(.05)']]
 for s in S:
  q=R[(R.season==s)&np.isclose(R.alpha,.05)].iloc[0];rr=[int(R[(R.season==s)&np.isclose(R.alpha,alpha)].iloc[0]['rank']) for alpha in [.05,.005,.001]];rows.append([ZH[s],'/'.join(map(str,rr)),f'{q.positive}/{q.negative}',q.stopLag,q.status,fmt(q.xi,8)])
 d.add('5. ER3定义、完整谱搜索与α核验',[
  '每侧将边缘幅值降序排列，寻找最小k，使随后三个相邻特征值比值均严格大于ξ；三次确认沿特征值索引。两侧rank相同且前r个边缘差不超过0.1时接受，否则到H=24取两侧rank最大值。',
  'ξ取99999次GOE第一谱比值的下尾顺序统计量ceil(mα)，不插值。完整春季T由旧2160变为2184；按正确T复用原已验证校准池。全部可用正谱搜索已独立重放，不能把小rbar截顶当成稳定选阶。GOE参考不构成ERA5相关噪声下全流程名义误报保证。'],rows,links=[('选阶精确值','tables/rank.csv')])
 d.add('6. 四季逐lag双侧路径',['四季每个lag的两侧计数完整保留。终端rank和低lag路径不是同一个概念；L*/U*只作分支汇总，不是可识别真实rank的置信界。'],fig='paths',caption='全季描述性ER3 α=.05。完整正谱核验，未根据拟合成绩选择rank。')
 d.add('7. ER3三比值平台的位置',['图展示lag24前80个候选的放大，但计算搜索完整正谱。平台起点及边缘幅值只描述当前算法，不能证明噪声已满足理想GOE。'],fig='plateau',caption='横线为T对应ξ；曲线是随后三个比值中的最小值。')
 rows=[['季节','LogER cap16','LogER full α=.05','full α=.01/.10/.20','ER3 α=.05']]
 for s in S:
  q=L[L.season==s];small=q[(q.alpha==.05)&(q.rbar==16)].iloc[0]['rank'];full=q[(q.alpha==.05)&(q.rbar>16)].iloc[0]['rank'];sens=[int(q[np.isclose(q.alpha,a)&(q.rbar>16)].iloc[0]['rank']) for a in [.01,.1,.2]];rows.append([ZH[s],int(small),int(full),'/'.join(map(str,sens)),RK[s]])
 d.add('8. LogER完整谱与受限结果必须分开',[
  '旧“LogER只选很小rank”的结论依赖rbar=16。完整谱最小比值可能落在log(max(1,x/2))截断归零附近，得到约1000的工作数；这也不等于真实维数。本次同时更新小搜索域与完整域，并报告α=.01/.05/.10/.20。',
  '连续92天春季与夏季的六列设计和滞后索引数值一致，iid高斯投影零假设几何相同；代码确认后复用夏季LogER校准样本。没有把旧不连续春季阈值搬到新春季。全谱约1000秩未拟合CP/EOF重建，不为其虚构R²。'],rows,links=[('LogER结果及校准来源','tables/loger.csv')])
 d.add('9. LogER全谱ratio图',['各侧标出完整谱最小ratio的位置。受限前16候选的结论不能推广到整个谱；α只影响校准常数，不能靠测试误差挑α。'],fig='loger_ratios',caption='所有四季均由本轮原始数据重算谱；横轴覆盖完整候选。')
 d.add('10. 全季CP与EOF异常解释率',['相同数据、相同rank、相同六项背景与评分支持。EOF是未加权矩阵截断SVD基准；CP空间列受纬度×经度×压力可分离约束，联合LS只求系数，不更新空间因子。未加权EOF的最优性不能直接扩展为面积加权最优性。'],fig='r2',caption='样本内异常R²与加权异常R²；不是预测R²。')
 rows=[['季节','rank','CP空间数值','EOF空间数值','EOF−CP R²W/百分点','HOPE']]
 for s in S:rows.append([ZH[s],RK[s],f'{454*RK[s]:,}',f'{542892*RK[s]:,}',fmt(100*(metric(s,'eof').weighted_R2-metric(s,'cpca_ls').weighted_R2),2),'rank>12，原算法不适用'])
 d.add('11. 表示误差、存储与HOPE边界',[
  'CP每个空间列454个数，EOF每列542892个数，直接存储比约1195.8；两者均另有rn个时间系数。这不是有效统计自由度、计算加速或预测优势的证明。',
  '原HOPE要求每个mode loading满列秩，压力维只有12；ER3主rank均大于12，原结构不适用。联合CP字典仍可满列秩，所以CP+LS可以求解。不能通过截断rank或伪逆修改后把结果称为原HOPE。'],rows)
 rec=pd.read_csv(TAB/'reconstruction.csv')
 for a in A:
  rows=[['季节','r8 R²W','r16 R²W','r17 R²W','r24 R²W','ER3 R²W']]
  for s in S:
   q=rec[(rec.season==s)&(rec.algorithm==a)].set_index('rank');rows.append([ZH[s]]+[fmt(q.loc[r,'weighted_R2'],4) for r in [8,16,17,24,RK[s]]])
  d.add('12. '+AN[a]+'：固定rank与ER3的重建对照',['固定r17作为历史工作预算，r8/16/24为预先给定比较。这里rank更大通常能解释更多训练异常；是否提高预测需要另看后文相同测试起点。'],rows)
 rows=[['季节','受限LogER rank','CP R²W：受限→ER3','EOF R²W：受限→ER3']]
 for s in S:
  r=int(L[(L.season==s)&(L.alpha==.05)&(L.rbar==16)].iloc[0]['rank']);q=rec[(rec.season==s)&(rec['rank']==r)].set_index('algorithm');rows.append([ZH[s],r,f'{q.loc["cpca_ls","weighted_R2"]:.4f} → {metric(s,"cpca_ls").weighted_R2:.4f}',f'{q.loc["eof","weighted_R2"]:.4f} → {metric(s,"eof").weighted_R2:.4f}'])
 d.add('12a. 与同数据受限LogER的重建差距',['两类rank均由本轮数据得出。该对照只针对cap16的LogER，完整谱约1000秩没有重建成绩；不能把本表写成ER3对完整LogER的胜利。'],rows)
 d.add('13. 各气压层重建表现',['各层R²以本层异常能量为分母，不能直接算术平均得到总域R²。'],fig='levels',caption='12个气压层，纬度面积权重；全季描述性重建。')
 for a in A:d.add('14. '+AN[a]+'局地异常表示',['每格点先汇总12层SSE和异常能量，再求R²；保留负值，四季共用色标。'],fig='spatial_'+a,caption='空间权重在同纬度位置分子分母抵消；全域改善不保证所有位置改善。')
 d.add('15. 四季空间—时间图集阅读规则',[
  '每季展示CP与EOF各3个代表分量、对应时间系数、同数据小rank匹配及固定中间时刻重建。代表列按“空间载荷×系数标准差”的面积加权RMS排序，不按某一帧效果挑选。保留原分量编号。',
  '地图单位K/系数SD，时间曲线除以同一SD；两者乘积才是一项温度贡献。CP分量不正交，分量幅度平方不能相加当解释率。符号可同时翻转；相同编号不表示跨季同一过程。',
  '200/500hPa在同一分量内共用色标，不同分量可不同。CP跨层图案只能缩放或翻号，是结构约束；EOF允许跨层形态改变。仅描述形态，不命名尚无外部变量验证的气象机制。春季现为连续2025年3—5月。'])
 for s in S:
  for a in A:
   cs=C[(C.season==s)&(C.algorithm==a)&C.displayed];desc='；'.join(f'C{int(q.component)}在{int(q.strongestPressure)}hPa最强（RMS {q.strongestRmsK:.3f} K/SD），峰值{q.peakLat:.2f}°N、{q.peakLon:.2f}°E' for q in cs.itertuples())+'。'
   d.add(f'{ZH[s]} {s}：{AN[a]}，ER3 r={RK[s]} 的空间与垂直结构',[desc],fig=f'{s}_{a}_maps',caption='本轮重新拟合模型；代表分量按加权地图RMS选取。')
   d.add(f'{ZH[s]} {s}：{AN[a]} 对应时间系数',[f'与上一页相同分量。其24h系数相关范围{cs.acf24.min():.3f}—{cs.acf24.max():.3f}。高相关不等于周期或可预测性；这些是读取观测得到的样本内系数。'],fig=f'{s}_{a}_time',caption='连续实际UTC日期；纵轴为各自标准差单位。')
  d.add(f'{ZH[s]} {s}：同数据跨rank字典对应',['小rank来自本轮LogER cap16；空间基采用同次拟合的嵌套列，因此高对应属于构造性质，不是独立跨期稳定性。CP系数仍会随联合LS的rank变化。'],fig=f'{s}_match',caption='面积加权绝对余弦；完整匹配CSV已保存。')
  d.add(f'{ZH[s]} {s}：观测异常、重建和误差',['取该季固定中间时刻，不按重建效果挑帧。同一压力层所有面板共用色标。'],fig=f'{s}_recon',caption='原温度减全季六项背景后的异常；样本内示例。')
 d.add('16. 时间稳定性：早28天与晚28天独立拟合',['每段独立估计背景与空间字典，固定r17以衔接旧稳定性实验。春季早段已改为2025年3月，晚段为5月；四季均重新计算。匹配余弦与子空间主角度衡量不同层面，不能只靠分量编号比较。'],fig='temporal_stability',caption='同季早晚28天；固定rank17，不声称ER3 rank的重复发现。')
 d.add('17. 早段到晚段的留出表示',['冻结早段字典，用晚段观测求联合LS系数，属于表示迁移。冻结背景保留训练趋势外推；目标侧局部背景使用了晚段数据，只作背景失配诊断，绝不能称无泄漏预测。反向晚→早结果也完整保存，只作稳定性诊断。'],fig='temporal_transfer',caption='r17留出表示R²W；两类背景分别标注，所有负值保留。')
 d.add('18. 2025春季字典迁移至2026年3/4月',['2026年3月曾用于旧拼接春季，4月曾用于v5/r17表示留出；二者不是全新未查看测试。本版训练字典仅来自2025年3—5月，分别报告ER3和r17。长期线性背景外推可能主导误差；目标局部背景是有目标数据的诊断。'],fig='calendar_transfer',caption='表示迁移，非未来温度预测；详细r17/ER3和冻结/局部背景见CSV。',links=[('时间迁移完整表','tables/temporal_representation.csv')])
 rows=[['月份','方法','背景处理','R²W','RMSEW / K']]
 for q in TR[(TR.train_phase=='MAM2025_fullseason')&(TR['rank']==RK['MAM'])].itertuples():rows.append([q.target,AN[q.algorithm],'冻结训练背景' if q.background=='frozen_background' else '目标局部背景',fmt(q.weighted_R2,4),fmt(q.weighted_RMSE_K)])
 d.add('18a. 高迁移R²可能掩盖很大的绝对误差',[
  '冻结2025春季线性背景外推到次年后，ER3迁移R²W仍约0.80—0.82，但温度重建RMSE达14—15 K。原因是去掉失配的冻结背景后，目标异常能量分母也变得很大；高解释比例不等于小物理误差。',
  '目标期局部背景下RMSE约1.5—1.8 K，但该背景使用目标观测。它说明背景处理值得优先检查，不能作为一个已实现的因果预测改进。两种背景的R²分母不同，不能只比较R²大小。'],rows)
 d.add('19. 预测实验：从原始温度按时间重新切分',[
  '两种方法分别从训练端重估六项背景、谱、ER3 rank、空间基和系数尺度。独立标准化ridge AR候选p=1/24、λ=10⁻⁴/10⁻³/10⁻²，只按24h验证MSE选参；验证后在训练+验证重拟合一次。测试冻结参数，每6h更新已观测历史。',
  '本轮固定r8/16/24与ER3均使用完整数据和统一14天验证。春季同时增加历史并延长验证，不能把跨版本改善全部解释为样本长度。测试日期此前已查看，所有结论是探索性回顾评估。'],chronology_table(),widths=[.7,2.2,2.2,2.2,.7])
 d.add('20. 加权RMSE与“后面几天”的准确含义',[
  '对每个预测起点o，只评价目标o+24h的温度场。空间权重w(i,j,k)=cos(纬度i)/[12×经度数×Σi cos(纬度i)]；经度和12层等权。52个预测起点等权。',
  'RMSEW(24h)=sqrt{ (1/52) Σo Σi,j,k w(i,j,k) [预测温度(o+24h|o)−真实温度(o+24h)]² }。权重不随“第几天”改变，24h也不是未来24个小时误差的平均。',
  '逐日图横轴是起报日，同一天4个起点先平均MSE再开方。第1日与第13日都是提前24h预测；后者不是从第1日连续递推13天。模型参数冻结，但每个起点读入当时观测状态。',
  '例如5月18日00时预测5月19日00时；5月30日18时预测5月31日18时。后者已经使用截至5月30日18时的真实历史，两个目标的时距同为24h。总体RMSE也不是13个每日RMSE的直接平均。'])
 d.add('21. 完整数据ER3：24h主要结果',[
  '下表为完整季节内测试前窗口：春夏78天、秋77天、冬76天；验证期选择窗口时两种方法四季均选到完整窗。skill=1−MSE模型/MSE持续性，正值表示点估计更好；它不是RMSE降低百分比。',
  '每个RMSE汇总整个测试窗52次起报，先平均面积加权平方误差再开方；不是某一天，也不是每日RMSE的算术平均。与Section 27、28逐日图的精确关系见Section 21b；训练／测试对照见21c—21e，空间成像见32a—32c。',
  'persistence使用起点当前温度；24h季节朴素X[o+24−24]在此时距与persistence完全相同，不能把两者当两个独立基线。背景-only另列在CSV。'],forecast_table(),links=[('全部固定rank及基线成绩','tables/forecast_24h.csv')])
 rows=[['季节','方法','AR阶数','ridge','MAEW/K','skill 95%描述区间','最大AR根模']]
 for s in S:
  for a in A:
   q=forecast(s,a);rows.append([ZH[s],AN[a],int(q.ar_order),f'{q.ridge:g}',fmt(q.weighted_MAE_K),f'[{q.skill_lo:+.3f}, {q.skill_hi:+.3f}]',fmt(q.max_spectral_radius,6)])
 d.add('21a. 最终动态参数、不稳定根及不确定性',[
  '验证阶段剔除根模≥1的AR候选；训练+验证重拟合后不按测试表现换参。夏季EOF四种rank的最终最大根模均为1.000277，略大于1；本次24h预测仍为有限值，但不能据此保证更长时距稳定。其余最终配置未出现该问题，全部情况保存在指标表中。',
  '下表是ER3主配置。72h循环块bootstrap、2000次；区间条件于已拟合模型，未覆盖窗口选择或跨年不确定性。背景-only的四季24h RMSE依次为3.453、3.954、3.159、4.439 K，单纯超过背景不等于超过更强的persistence。'],rows)
 add_train_test_summary(d)
 comparisons=pd.read_csv(TAB/'rank_forecast_differences.csv');better=int((comparisons[comparisons.comparator!='ER3'].delta_ER3_minus_fixed_RMSE<0).sum())
 d.add('22. 固定r8/16/24与ER3：预测差距',[f'同一算法、同一起点、同一验证流程。本轮ER3在{better}/24个与固定rank的配对点估计中RMSE更低；这仍不保证它超过persistence，也不证明其他未考察rank会更差。',
  'ER3并不因为训练重建较好就保证预测更好；图保留全部固定rank结果。6h只为辅助兼容输出，本报告主判断聚焦24h。'],fig='forecast_rank',caption='最终训练窗重新选rank；未使用全季描述性rank。')
 diff=pd.read_csv(TAB/'rank_forecast_differences.csv')
 for a in A:
  rows=[['季节','比较','ER3−固定rank RMSE/K','95%描述区间']]
  for q in diff[(diff.algorithm==a)&(diff.comparator!='ER3')].itertuples():rows.append([ZH[q.season],q.comparator,f'{q.delta_ER3_minus_fixed_RMSE:+.3f}',f'[{q.lo:+.3f}, {q.hi:+.3f}]'])
  d.add('23. '+AN[a]+'：ER3与固定rank的配对差距',['负值表示ER3误差更小。72h循环块bootstrap，2000次，条件于已拟合模型；区间不包含训练重估、选窗及多重比较的不确定性。'],rows)
 d.add('24. 留出表示与预测：两种不同目标',['同一最终字典，在测试温度上求LS系数得到留出表示；预测则用当时历史AR递推未来系数。前者读取目标观测，不能作为后者的成绩。'],fig='heldout_representation',caption='测试全336个小时的表示R²W；预测仅52个共同24h目标。')
 d.add('25. 五档训练窗：缩短和增大都报告',['最终训练+验证长度为28/42/56/70天及完整季节窗；验证统一14天。五档在查看新结果前固定，全部40模型保留；验证选窗为主，按测试最小值挑窗仅作乐观诊断。'],fig='windows',caption='短窗通常更差；CP与EOF的变化并不相同。长度改变同时影响背景、rank、空间基和动态参数。')
 for s in S:
  rows=[['天数','方法','rank','p','ridge','验证RMSE/K','测试RMSE/K','skill']]
  for q in WIN[WIN.season==s].sort_values(['final_days','algorithm']).itertuples():rows.append([q.final_days,AN[q.algorithm],q.rank,q.ar_order,f'{q.ridge:g}',fmt(q.validation_RMSE_24h),fmt(q.weighted_RMSE_K),f'{q.skill_vs_persistence:+.3f}'])
  d.add('26. '+ZH[s]+'：全部训练窗与预测参数',['原测试日期保持一致；窗口选择只使用验证RMSE。不要从测试最优表反向声称预先选出了该窗口。'],rows)
 d.add('27. 逐日图：不同起报日的固定24h预测',['横轴明确写为起报日期。模型参数固定，最新观测状态每6h更新。模型误差和persistence误差都随天气演变；须看同日相对优势，不能仅从曲线向上推断时距越来越长。'],fig='daily_RMSE',caption='每天四个起点MSE平均后开方，13个起报日覆盖14天测试目标。')
 d.add('28. 同日起报的相对skill',['正值代表该起报日的模型均方误差低于persistence。相对曲线帮助区分天气整体难度变化与模型特有退化，但短测试期不能给出跨年结论。'],fig='daily_skill',caption='每一天的时距都是24h；不丢弃不利天气日。')
 d.add('29. 是否后半段更差：定量分段检查',['将13个起报日固定分为前6日与后7日，保留全部起点。这个切分是在看到逐日问题后做的描述性诊断，不是新的调参依据。',daily_findings()],early_table())
 d.add('30. 误差分解：表示、系数预测及交叉项',['在同一24h目标，把预测误差写为“字典对目标异常的表示残差＋字典乘以系数预测差”。面积加权MSE精确等于表示项、动态项和交叉项之和。',
  '当前LS按未加权拟合，面积加权内积下两项不保证正交，因此必须保留交叉项；不能把两项平方单独相加。分解只用于诊断，目标LS系数未用于实际预测。'],fig='forecast_decomposition',caption='三项精确加总复现已保存场误差；横轴仍为固定24h的起报日。')
 de=DE.assign(part=np.where(DE.day<=6,'first6','last7')).groupby(['season','algorithm','part']).mean(numeric_only=True);rows=[['季节','方法','Δ表示MSE','Δ动态MSE','Δ交叉项','Δ总MSE / K²']]
 for s in S:
  for a in A:
   v=de.loc[(s,a,'last7')]-de.loc[(s,a,'first6')];rows.append([ZH[s],AN[a]]+[f'{v[k]:+.3f}' for k in ['representation_MSE','factor_MSE','weighted_cross_term','total_MSE']])
 d.add('30a. 后半段退化来自哪里：本轮分解结果',[
  '后7日减前6日的MSE差。全部8个配置的表示项均上升；夏季两种方法的因子动态项反而下降，因此不能把退化全部归于时间AR。春季CP的表示项增加明显，冬季则表示和动态项都增加。',
  '表示项仍受冻结背景外推及空间基共同影响；本分解不能把二者进一步作因果分离。改背景或滚动重估需在新的预先固定实验中比较。'],rows)
 d.add('31. 24h预测的压力层差异',['按相同52个起点分别汇总每一层误差，温度单位K。全域平均优于持续性不代表所有层均优于。'],fig='forecast_levels',caption='ER3完整窗与persistence，12层各自归一化空间权重。')
 for a in A:d.add('32. '+AN[a]+'：局地24h skill',['每个经纬格点汇总12层及全部52个起点的SSE；以同位置persistence为分母。四季共用色标并保留全部负值。'],fig='forecast_spatial_'+a,caption='局地skill与全域面积加权skill不同，不能直接平均。')
 add_train_test_maps(d)
 history=pd.read_csv(TAB/'spring_history.csv');rows=[['历史版本','CP RMSE/K','EOF RMSE/K']]
 for label in history.stage.unique():q=history[history.stage==label].set_index('algorithm');rows.append([label]+[fmt(q.loc[a,'weighted_RMSE_K']) for a in A])
 d.add('33. 春季补齐前后：历史结果如何使用',['旧47/61天与当前78天的测试目标相同，但当前春季验证由7天改为14天。EOF改善支持完整训练数据值得保留，不能把它视作纯样本长度的因果消融。旧全季拼接春季rank也不能与预测rank混比。'],rows)
 d.add('34. 数值核验、证据边界及交付索引',[
  '重新核验10224小时索引与文件哈希、ER3/LogER全谱分支与顺序统计量；从原温度抽样位置独立OLS核验背景；增广最小二乘核验AR系数，独立24步递推核验预测；场误差与二次型一致。新ER3预测精确复现完整春季回测。',
  '全季重建与投影能量恒等式、面积加权误差、逐起点汇总及三项分解通过检查。阴性结果完整保留；不根据测试成绩扩张rank/窗口网格。本报告是再分析序列的回顾性预测，不是实时业务天气预报。',
  '现有结果可支持ER3工作秩与紧凑季节异常表示，以及特定回测窗内的24h性能比较。尚不能支持真实rank恢复、四季稳定胜出、跨年预测泛化或无条件5%误报率。下一步建议及可用论文措辞见advice。'],links=[('独立核验','check/independent.json'),('完整协议','protocol.json'),('结果判断','advice.pdf'),('阅读说明','README.md')])
 d.write('master')
def make_advice():
 d=Report('ERA5 东亚：更新后的证据判断与论文建议','完整春季、固定秩比较、24h预测与下一步实验')
 d.add('1. 现在能够支持什么结论',[
  f'完整春季已补齐，主年度连续。全季ER3工作秩为春{RK["MAM"]}、夏{RK["JJA"]}、秋{RK["SON"]}、冬{RK["DJF"]}。CP+LS与EOF表示、固定rank、时间稳定性、跨年表示和24h预测已形成分层证据。',
  '建议论文主线仍围绕“rank选择与季节异常低维表示”，预测作为重要的样本外补充。当前EOF在3季点估计优于持续性，CP只有1季；不能将稿件主结论改写成四季预测均有优势。',
  '新的数据解决了春季不完整问题；它没有自动解决所有季节的动态建模问题。真实气象因子数未知，工作rank稳定与真实rank正确是不同主张。'],main_table())
 d.add('2. 如何解释24h加权RMSE',[
  '权重用于空间：纬度cos权重，经度等权，12压力层等权；各预测起点等权。先平均平方误差，再开方，单位K。它不是按第几天加权，也不是未来24个小时的平均误差。',
  '逐日图每一点对应一个起报日，汇总当天00/06/12/18 UTC四个起点的24h目标。第13日起报也是预测下一天。每日RMSE变化说明不同日期的难度或适应性变化，不是预报跨度变长。',
  'skill=1−MSE模型/MSE持续性，与RMSE降低比例1−RMSE模型/RMSE持续性不同。例如春季EOF skill约0.066，RMSE降低约3.34%。不要把skill的6.6%写成RMSE降低6.6%。'])
 d.add('3. 当前预测结果应如何写',[
  '所有窗口使用相同测试日期，每季52个起点；完整数据、14天验证，24h单独调参。下表的预测rank来自测试前训练窗口，不是全季rank。',
  '正skill只是当前窗口点估计。春季和冬季EOF的72h块bootstrap描述区间仍跨0；秋季EOF在该条件区间下更稳，但仍不是跨年确认性证据。查看旧测试后开展的新网格属于探索性跟进。',
  '夏季EOF在最终重拟合后的最大AR根模为1.000277，略大于1；24h输出有限，但更长递推的稳定性未获保证。该现象已公开记录，未根据测试成绩重新挑参数。'],forecast_table())
 d.add('4. “前几天好、后几天差”有多少证据',['前6日/后7日切分同时看绝对误差与相对持续性skill。不要只从局部曲线挑选有利天数。预测参数在测试期冻结，而历史状态更新。',daily_findings()],early_table())
 d.add('5. 退化原因：哪些已检查，哪些仍是假设',[
  '精确分解发现：全部8个配置后半段的表示MSE均增加；夏季两种方法的动态MSE反而下降。春季CP表示MSE由3.560增至6.148 K²，EOF由3.143增至3.909 K²。当前退化不能全部归于AR，空间字典或背景失配也应优先检查。加权交叉项已保留。',
  '同日起报persistence也会变差，因此天气场自身24h变化幅度是重要对照。训练端线性背景外推、参数陈旧与天气状态变化都是候选解释，目前不能只凭两周图证明某一种机制。',
  '训练末期到测试后期的距离增加，可导致冻结模型适应性下降；这与“单次连续预测13天导致递推误差累积”不同。本实验每个起点都用真实历史重置状态。'],fig='forecast_decomposition',caption='所有52个起点的分解加总与原始场MSE一致。')
 d.add('6. 训练窗口：目前不应继续靠测试成绩找全胜',[
  '本轮完整数据五档窗口为28/42/56/70天及完整季节内窗口。验证为全部四季、两种方法选中完整窗。EOF通常随窗口扩大改善；CP不单调，说明rank增加和数据增加未必带来更好的动态预测。',
  '即便事后按测试最优窗口挑选，也没有四季全部胜出的结果。继续围绕这些已看过的两周寻找“全胜”，会提高选择偏差。下一轮若改模型，应冻结规则并用新时间块检验。'],fig='windows',caption='完整负结果作为论文局限和后续设计依据。')
 d.add('7. CP与EOF的公平比较和可发表价值',[
  'CP每列空间参数454个，EOF为542892个；这是直接存储规模，不是同参数预算或同计算成本的比较。EOF未加CP可分离约束，因此同rank的训练表示更好是合理结果。',
  'CP仍有紧凑可分离空间结构与解释便利，但本次预测成绩不足以支持其优于EOF。当前空间因子估计不保证全局最优CP，因此不能把单一实现差距推成所有CP模型的理论上限。',
  '建议并排展示同rank表示差距、空间存储和24h预测差距，诚实说明三个目标的取舍。若未来做同参数预算比较，需另行设计，不能直接把现在EOF的rank缩小后宣称公平。'])
 d.add('8. 固定rank比较能回答什么',['固定r8/16/24已按完整数据与24h验证规则重算。它检验增加工作维数是否提升可预测信息，而不仅仅增加训练拟合度。每个rank都单独选AR参数，测试阶段冻结。',
  '报告所有固定rank和ER3的配对误差及区间。不要将每个季节的测试最优rank混合成预先确定的自动方法；若要数据驱动预测rank，应在验证期定义选择器并独立检验。'],fig='forecast_rank',caption='完整数据32个预测配置，未用测试结果挑rank。')
 d.add('9. 表示迁移不能替代未来预测',[
  '早晚28天r17实验与2026年3/4月迁移都用目标温度求LS系数，评估的是固定字典能否表示目标。局部背景还直接在目标期拟合，因此只用作表示/背景敏感性诊断。',
  '本轮跨年冻结背景的ER3表示R²约0.80—0.82，但RMSE高达14—15 K；失配背景使分母异常能量也变大，高比例掩盖大绝对误差。目标局部背景下RMSE约1.5—1.8 K，却使用了目标数据，不能改称因果预测成绩。',
  '2026年3月曾用于旧全季模型，4月曾用于旧r17验证，已不是未使用月份。应如实标为已查看的探索性迁移。'],fig='calendar_transfer',caption='冻结训练背景与目标局部背景并列，避免把目标信息当预报优势。')
 d.add('10. 下一轮优先级：先诊断与更新规则，再扩数据',[
  '优先级1：在开发期比较“固定参数、更新状态”与“每7天重估参数”的预先固定方案。重估时背景、rank、空间基、AR都只能使用当前起点之前的数据；重新选超参数须有更内层过去验证。',
  '优先级2：明确考察背景趋势外推。可在验证期比较六项线性背景与更保守的训练均值/日周期背景，或预测相对当前温度的24h增量。所有方法必须使用一致信息集和同一基线。',
  '优先级3：若因子动态项占主要误差，再比较受正则约束的多因子动态或直接24h回归；维数和超参数网格保持小且预先固定。不保证改模型就能四季胜出。',
  '这些是建议，未混入本轮已完成成绩。若采用，应单独冻结方案，在新的时间块或年度评价。'])
 d.add('11. 需要额外下载哪些数据',[
  '完成当前更新无需再下载：2025年3月已补齐，现有10224小时足够完成本报告。更多四季泛化证据仍需要额外年份，而不是继续切同一年已看过的测试。',
  '可优先补早一完整年度2024-03—2025-02，用于训练/开发或跨年回顾性比较；现有年度已查看，不能重新声称确认性。也可冻结方案后引入2026年5月及之后尚未用于本项目的月份，先检查CDS实际可用性。',
  '截至2026年11月3日，完整2026-12—2027-02冬季尚未发生，无法现在获取。下一年完整四季前瞻验证需等待；单补一个春季月也不能证明四季泛化。保持同变量、区域、0.25°、12层和逐小时口径。'])
 ranks='/'.join(str(RK[s]) for s in S);cp='/'.join(fmt(metric(s,'cpca_ls').weighted_R2,3) for s in S);eof='/'.join(fmt(metric(s,'eof').weighted_R2,3) for s in S)
 d.add('12. 可直接改写入论文的结果段',[
  f'在东亚逐小时ERA5气压层温度上，我们对连续2025年3月至2026年2月的四季分别移除六项确定性背景，并在完整正谱范围应用ER3。α=.05、H=24下，春夏秋冬的工作秩为{ranks}。四季CP+LS面积加权季内异常R²为{cp}，同阶EOF为{eof}。这些结果描述季节异常表示能力，不解释为真实因子数恢复。',
  '进一步采用训练端估计背景与空间基、验证期选择ridge AR参数、测试期每6h更新观测状态的24h回测。在完整季节内训练窗口下，EOF春、夏、秋、冬加权RMSE分别为'+ '/'.join(fmt(forecast(s,'eof').weighted_RMSE_K) for s in S)+' K，persistence为'+'/'.join(fmt(baseline(s)) for s in S)+' K。EOF在春秋冬具有点估计优势，CP+LS仅秋季优于持续性。固定rank与训练窗结果全部报告。',
  '本实验在此前查看历史测试后的探索性设置下开展，区间条件于已拟合模型，尚不构成跨年稳定预测、实时业务预报或GOE参考下全流程误报控制的证据。'])
 d.add('13. 写作中应避免的混淆与交付入口',[
  '不要混用全季rank与预测训练rank、总温度R²与异常R²、目标LS表示与因子预测、skill比例与RMSE降低比例、起报日与预报时距、空间存储与统计自由度。',
  '不要把小上限LogER结果称为全谱结果；不要把目标局部去趋势写成训练端无泄漏处理；不要把旧拼接MAM图换标题当完整春季新模型。',
  'master提供完整实验与四季空间时间图集；advice集中判断、局限、论文措辞和后续方案。所有数值来自本轮表格；旧报告保留为历史版本。'],links=[('总汇PDF','master.pdf'),('总汇Markdown','master.md'),('当前24h表','tables/forecast_24h.csv'),('独立核验','check/independent.json')])
 d.write('advice')
if __name__=='__main__':make_master();make_advice()
