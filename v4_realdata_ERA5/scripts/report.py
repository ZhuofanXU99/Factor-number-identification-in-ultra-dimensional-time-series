"""Render only measured results; pending steps remain explicitly pending."""
from pathlib import Path
import json,csv,subprocess,sys
from datetime import datetime,timezone
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from scipy.io import loadmat
import netCDF4 as nc
ROOT=Path(__file__).resolve().parents[1];FIG=ROOT/'figures';REPORT=ROOT/'reports'
NAMES=['PILOT720','MAM','JJA','SON','DJF']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
def js(p):return json.loads(p.read_text()) if p.exists() else {}
def table(frame):
 if frame.empty:return '尚无真实数据模型结果。\n'
 def fmt(v):
  if pd.isna(v):return '—'
  if isinstance(v,(float,np.floating)):return f'{v:.5f}'
  return str(v).replace('|','/')
 return '\n'.join(['| '+' | '.join(map(str,frame.columns))+' |','| '+' | '.join(['---']*len(frame.columns))+' |']+['| '+' | '.join(fmt(v) for v in row)+' |' for row in frame.itertuples(index=False,name=None)])+'\n'
def land(ax,fill=True):
 for f in js(ROOT/'data/ne_110m_land.geojson').get('features',[]):
  geom=f['geometry'];polys=geom['coordinates'] if geom['type']=='MultiPolygon' else [geom['coordinates']]
  for poly in polys:
   v=np.asarray(poly[0]);
   if fill:ax.fill(v[:,0],v[:,1],color='#e7e9eb',ec='#6f787f',lw=.35,zorder=0)
   else:ax.plot(v[:,0],v[:,1],color='#263846',lw=.45)
def data_figures():
 out=FIG/'east_asia_domain_sample.png'
 if out.exists():return
 f=ROOT/'data/processed/era5_t_20250401_01.nc'
 if not f.exists():return
 with nc.Dataset(f) as ds:
  lat=np.asarray(ds['latitude'][:]);lon=np.asarray(ds['longitude'][:]);pres=np.asarray(ds['pressure'][:]);x=np.asarray(ds['temperature'][:]);times=nc.num2date(ds['time'][:],ds['time'].units)
 fig=plt.figure(figsize=(13,8));gs=fig.add_gridspec(2,2);ax=fig.add_subplot(gs[0,:]);land(ax);ax.set(xlim=(-180,180),ylim=(-65,85),title='ERA5 East Asia: 15-55 N, 70-140 E | 0.25 degree grid');ax.add_patch(Rectangle((70,15),70,40,fill=False,ec='#ce3d31',lw=2));ax.set_xlabel('Longitude');ax.set_ylabel('Latitude');ax.grid(alpha=.2)
 for k,p in enumerate([200,500]):
  ax=fig.add_subplot(gs[1,k]);im=ax.pcolormesh(lon,lat,x[:,:,np.where(pres==p)[0][0],0],shading='auto',cmap='turbo');land(ax,False);ax.set(xlim=(70,140),ylim=(15,55),title=f'Temperature, {p} hPa | 2025-04-01 00 UTC');ax.set_xlabel('Longitude E');ax.set_ylabel('Latitude N');fig.colorbar(im,ax=ax,label='K',shrink=.85)
 fig.tight_layout();fig.savefig(out,dpi=170);fig.savefig(out.with_suffix('.pdf'));plt.close(fig)
 points={'Beijing':(40,116.5),'Shanghai':(31.25,121.5),'Chengdu':(30.75,104),'Tokyo':(35.75,139.75),'NW_Pacific':(25,135)};rows=[]
 for city,(la,lo) in points.items():
  a=np.argmin(abs(lat-la));b=np.argmin(abs(lon-lo))
  for p in [200,500]:
   k=np.where(pres==p)[0][0]
   for t,stamp in enumerate(times):rows.append({'location':city,'latitude':lat[a],'longitude':lon[b],'pressure_hpa':p,'time_utc':stamp.isoformat(),'temperature_K':float(x[a,b,k,t])})
 pd.DataFrame(rows).to_csv(ROOT/'data/sample_first24h.csv',index=False)
 fig,ax=plt.subplots(figsize=(11,4));a=np.argmin(abs(lat-40));b=np.argmin(abs(lon-116.5))
 for p in [200,500]:ax.plot(np.arange(24),x[a,b,np.where(pres==p)[0][0],:],marker='.',label=f'{p} hPa')
 ax.set(xlabel='UTC hour, 2025-04-01',ylabel='Temperature (K)',title='Beijing grid point: 40 N, 116.5 E | actual first 24 hourly observations');ax.legend();ax.grid(alpha=.2);fig.tight_layout();fig.savefig(FIG/'sample_beijing_24h.png',dpi=160);plt.close(fig)
def result_figures(name,metrics):
 out=FIG/f'{name}_reconstruction.png'
 if not out.exists():
  fig,ax=plt.subplots(figsize=(9,4.5))
  for method,g in metrics.groupby('algorithm'):
   g=g[g['weighted_R2'].notna()];ax.plot(g['rank'],g['weighted_R2'],marker='o',label=method)
  ax.set(xlabel='Working rank',ylabel='Weighted reconstruction R2',title=name+' | anomalies after deterministic background');ax.legend();ax.grid(alpha=.2);fig.tight_layout();fig.savefig(out,dpi=160);plt.close(fig)
 auto=metrics[metrics.rank_source=='Log-ER'];ranks=sorted(set(auto['rank']) | ({25} if 25 in set(metrics['rank']) else set()))
 for r in ranks:
  for method in ['cpca_ls','eof','hope']:
   f=ROOT/'results'/name/f'r{r:02d}'/f'{method}_diagnostics.mat';out=FIG/f'{name}_{method}_r{r:02d}_components.png'
   if not f.exists() or out.exists() or r==0:continue
   d=loadmat(f,simplify_cells=True)['detail']
   if not isinstance(d,dict) or 'component_maps_K' not in d:continue
   maps=np.asarray(d['component_maps_K']);lat=d['latitude'];lon=d['longitude'];pres=d['pressure'];R=min(3,r)
   if maps.ndim==3:maps=maps[:,:,:,None]
   fig,axes=plt.subplots(R,2,figsize=(11,3.1*R),squeeze=False)
   for i in range(R):
    for j,p in enumerate([200,500]):
     ax=axes[i,j];v=maps[:,:,np.where(pres==p)[0][0],i];lim=max(.01,np.nanpercentile(abs(v),99));im=ax.pcolormesh(lon,lat,v,cmap='RdBu_r',vmin=-lim,vmax=lim,shading='auto');land(ax,False);ax.set(xlim=(70,140),ylim=(15,55),title=f'C{i+1}, {p} hPa');fig.colorbar(im,ax=ax,label='K per factor SD',shrink=.8)
   stat=metrics[(metrics['algorithm']==method)&(metrics['rank']==r)]['status'].iloc[0]
   fig.suptitle(f'{name} | {method}, rank={r} | {stat}');fig.tight_layout();fig.savefig(out,dpi=150);plt.close(fig)
def main():
 data_figures();manifest=js(ROOT/'data/DATA_MANIFEST.json');pipeline=js(ROOT/'logs/pipeline_status.json');now=datetime.now(timezone.utc).isoformat(timespec='seconds')
 completed=[n for n in NAMES if js(ROOT/'results'/n/'run_manifest.json').get('status')=='COMPLETE'];complete=len(completed)==5 and manifest.get('status')=='VERIFIED';status='全部计划实验已完成' if complete else '执行中：下列未完成项目不代表已有结果'
 lines=['# ERA5 东亚实验：进度、方法与结果','',f'更新时间：{now}。状态：**{status}**。','',f'数据已核验 {manifest.get("hours",0)} / 9480 小时；已完成模型窗口：'+('、'.join(completed) if completed else '尚无')+'。真实数据模型结果只从 results 目录读取；validation 下的合成数据测试不进入结果表。','', '## 1. 已确认的实验口径','',
 '区域为 15°N–55°N、70°E–140°E，0.25° 网格；每个小时是 161 × 281 × 12 的温度张量，总空间维数 d = 542892。压力层为 100、125、150、175、200、225、250、300、350、400、450、500 hPa，单位 K。此处没有地表 2 米温度或海平面气压变量，不能据此直接分析“地面气压越高、地面温度应越低”。', '',
 '下载时间为 2025-04-01 00 UTC 至 2026-04-30 23 UTC。主年度为 2025-04-01 至 2026-03-31；2026 年 4 月完整保留为额外留出期，本轮模型拟合、rank 选择及结果比较均不使用该月。','',
 '| 窗口 | 拟合时间 | 样本数 | Log-ER 每个 lag 的合法配对数 |','| --- | --- | --- | --- |','| PILOT720 | 2025-04-01 至 2025-04-30 | 720 | 696 |','| MAM | 2025 年 4–5 月，加 2026 年 3 月 | 2208 | 2160 |','| JJA | 2025 年 6–8 月 | 2208 | 2184 |','| SON | 2025 年 9–11 月 | 2184 | 2160 |','| DJF | 2025 年 12 月–2026 年 2 月 | 2160 | 2136 |','',
 'Pilot 的预测起点是 2025-04-30 23 UTC，目标为 2025-05-01 05 UTC（+6h）和 2025-05-01 23 UTC（+24h）。这里“720h pilot”指 720 小时训练窗口，不是向未来预测 720 小时。两个 horizon 共享一个预测起点，因此属于小规模诊断，不能支持跨月份的普遍预测优劣结论。','',
 '## 2. 下载与数据样本','',
 '原始 GRIB 按块下载，审计变量、单位、最终版 expver=1、全部时间和气压层、0.25° 坐标、无缺失值及 SHA256。转换后保存 NetCDF、GRIB 对照 sentinel、时间索引与输出哈希。CDS 若排队，脚本记录并恢复 request ID；现使用可恢复的并发获取服务：保留已有请求，未提交日期合并为月块，优先补齐春季所缺的 2026 年 3 月；CDS 队列达到限额时等待并重试。远端 accepted 仅代表排队，只有落盘并通过审计的小时才计入数据进度。','']
 if (FIG/'east_asia_domain_sample.png').exists():lines+=['![全球位置与两个气压层的首小时温度；底图为 Natural Earth 陆地轮廓。](../figures/east_asia_domain_sample.png)','', '![北京附近网格的真实首日小时温度样本。两条曲线对应不同高度层，不是气压与温度的因果回归。](../figures/sample_beijing_24h.png)','']
 if (ROOT/'data/sample_first24h.csv').exists():
  sample=pd.read_csv(ROOT/'data/sample_first24h.csv');lines+=['完整 sample 在 data/sample_first24h.csv，共 5 个位置 × 2 个气压层 × 24 小时。以下展示北京附近 500 hPa 的前 8 个小时：','',table(sample[(sample.location=='Beijing')&(sample.pressure_hpa==500)].head(8)[['time_utc','latitude','longitude','temperature_K']])]
 lines+=['## 3. 确定性背景与三种模型','',
 '在每个网格和气压层拟合六项确定性背景：常数、按真实时间缩放的线性趋势、cos(2πh/24)、sin(2πh/24)、cos(4πh/24)、sin(4πh/24)。h 为真实 UTC 小时；每个空间位置拥有自己的系数，正余弦组合允许地区之间的日周期相位不同。这个模型表达平均的 24h 和 12h 周期，不预设每天每个天气过程都完全相同。','',
 '令 X = B Dᵀ + Y。对设计矩阵 D 做 QR 分解后，残差为 Y = X(I − QQᵀ)。Pilot 的 B、rank、载荷、AR 参数均仅从 720 个训练小时得到；目标时间的背景由同一个训练 B 外推。四季背景拟合使用各季全部样本，属于样本内描述性重建。MAM 的线性项保留实际 9 个月缺口，不压缩时间；所有 lag pair 都限制在各连续片段内。','',
 '| 方法 | 空间结构/载荷 | 时间系数与用途 |','| --- | --- | --- |','| Log-ER + cPCA + HOPE | cPCA 初始化，原始逐 mode HOPE 更新 | 使用各 mode dual 的乘积恢复原始系数，再进行重建或 AR 预测 |','| Log-ER + cPCA + LS | cPCA 得到可分离的 CP 空间字典 V | 联合条件最小二乘 F=(VᵀV)⁻¹VᵀY；此处 LS 没有重新优化 CP 载荷 |','| Log-ER + EOF | Y 的前 r 个左奇异向量；时间 Gram 计算等价 EOF | 正交投影 F=UᵀY；作为无空间可分离约束的低维对照 |','',
 'cPCA 仍保留纬度 × 经度 × 气压的张量可分离结构；LS 是在该 CP 字典内估计每小时系数。因此 cPCA+LS 不等于完全放弃张量结构。EOF 是向量化后的无约束子空间，可在相同 r 下获得更高的样本内拟合自由度；其重建优势本身不是张量模型错误的证明。三种方法使用相同残差输入；EOF 和 LS 均按未加权残差拟合，评分同时报告未加权与 cos(latitude) 面积加权指标，气压层等权。','',
 '仅当 Log-ER 输出 r<6 时，额外运行固定 r=10、15、20、25 的 cPCA+LS 和 EOF。固定 rank 是预先规定的工作维数，不写成 Log-ER 的估计结果。固定 rank 的 HOPE 按用户要求跳过；自动 rank 超过 12 时，HOPE 标记 INCOMPATIBLE_RANK，不用截断或伪逆替换原算法。NONCONVERGED 行仅作为未收敛诊断，不冒充成功拟合。','',
 '所有系数预测采用预先固定的逐分量 AR(24)，训练系数标准化后做 slope ridge=0.001，截距不惩罚；记录 AR 根的稳定性，不根据目标值调参。比较 persistence、24h seasonal naive 及仅确定性背景三个基线。','',
 '## 4. Log-ER 校准与状态','',
 'H=24、rbar=16、pairTol=0.1、名义 alpha=0.05。每个窗口使用东亚 d 和自己的 N、背景投影、合法 lag pair map 重新生成 Gaussian Bartlett Wishart 零假设，不复用旧区域校准。pilot 初始校准 99 次；每季校准 499 次；各自使用另外 199 次检查。校准保证的是指定 iid Gaussian 噪声实验下的数值对照；真实 ERA5 的空间/时间相关噪声不自动满足该假设，不能把模拟诊断当作真实误选概率的严格保证。','']
 calrows=[];rankrows=[]
 for name in NAMES:
  caches=list((ROOT/'cache').glob(name+'_*'));cache=caches[0] if len(caches)==1 else None;cal=js(cache/'calibration.json') if cache else {};draws=len(list(cache.glob('draw_*.mat'))) if cache else 0
  calrows.append({'窗口':name,'已生成draw':draws,'校准状态':cal.get('status','运行中'),'cT':cal.get('cT',np.nan),'任意gate打开/199':cal.get('any_gate_open_count','待定'),'最终正rank/199':cal.get('final_positive_count','待定')})
  rr=js(ROOT/'results'/name/'rank_diagnostics.json').get('rank',{})
  if rr:rankrows.append({'窗口':name,'rank':rr['rs'],'状态':rr['status'],'停止lag':rr['stopLag'],'正/负分支':f"{rr['count_plus']}/{rr['count_minus']}",'触边':rr['boundHit']})
 lines+=[table(pd.DataFrame(calrows))]
 for row in calrows:
  if isinstance(row['任意gate打开/199'],int) and row['任意gate打开/199']>20:
   lines+=[f"{row['窗口']} 的独立检查中任意 gate 打开率为 {row['任意gate打开/199']}/199，高于名义 5%；最终扫描得到正 rank 的次数为 {row['最终正rank/199']}/199。这两个事件不同，报告同时保留。不能称该 gate 的经验误开率已经达到 5% 校准目标；pilot 的 99 次校准也具有较大 Monte Carlo 不确定性。",'']
 lines+=['自动 rank 的真实数据诊断：','',table(pd.DataFrame(rankrows)), '## 5. 720h pilot 的预测结果','']
 p=ROOT/'results/PILOT720/forecast_metrics.csv'
 if p.exists():
  ft=pd.read_csv(p);lines+=[table(ft[['algorithm','rank','horizon','status','RMSE_K','ratio_persistence']]),'RMSE_K 为面积加权 RMSE；ratio_persistence<1 表示优于持久性基线。其余基线、MAE 与 AR 稳定性记录于 forecast_metrics.csv。','']
  b=ft.iloc[0];lines+=[table(ft[['horizon','persistence_RMSE_K','seasonal_naive24_RMSE_K','background_only_RMSE_K']].drop_duplicates()),'']
 else:lines+=['**待运行/待评分：尚未产生东亚真实数据预测结果。** 不用合成测试或旧区域数值替代。','']
 lines+=['## 6. 四季重建与 interpretation','',
 '主要 R² 分母是去除确定性背景后的异常能量：R² = 1 − ||Y − V F||² / ||Y||²。另列加入背景后相对于原始序列中心化能量的 R²；两个分母不同，不能混报。所有四季指标都是样本内 reconstruction，不能当作未来预测 R²。空间图展示每个因子变化一个样本标准差对应的 K 变化；因子符号可整体翻转，编号不保证跨季一致。','']
 for name in NAMES:
  p=ROOT/'results'/name/'reconstruction_metrics.csv'
  if not p.exists():
   if name!='PILOT720':lines +=[f'### {name}','', '尚无该季真实数据重建结果。','']
   continue
  met=pd.read_csv(p);result_figures(name,met);lines+=[f'### {name}','',table(met[['algorithm','rank','status','R2','weighted_R2','R2_with_background']]), f'![{name} 的 rank 与样本内重建拟合。](../figures/{name}_reconstruction.png)','']
  auto=met[met.rank_source=='Log-ER']['rank'].iloc[0]
  for method in ['cpca_ls','eof']:
   image=FIG/f'{name}_{method}_r{auto:02d}_components.png'
   if image.exists():lines +=[f'![{name}：{method} 自动 rank={auto} 的前几个空间分量。](../figures/{image.name})','']
  lines +=[f'各气压层指标在 results/{name}/reconstruction_by_level.csv；固定 rank 的空间分量图保存在 figures。','']
 lines+=['## 7. 结果应如何解释及下一步','',
 '先比较“去背景异常”的重建拟合，再看空间分量与各压力层表现。较高固定 rank 提升样本内 R²，是模型自由度增加时的预期现象；不能仅凭这一点把自动 rank 判为错误。Log-ER 输出更适合报告为当前统计模型和扫描规则下识别的动态信号维数，不是对所有可预测、可解释信号的严格下界。若状态为 terminal 或触及 rbar，必须同时披露分支计数及边界诊断。','',
 '若 EOF 重建明显较好而 cPCA+LS 较弱，应考察可分离 CP 载荷限制及 cPCA 对动态方向的选择；若 HOPE 失败而 cPCA+LS 有效，应结合 mode Gram 条件数与收敛轨迹，不把失败一律归为实现错误或 rank 过高。若三种预测都输给 persistence，应进一步区分子空间表示误差与系数动力学预测误差。单一 pilot 只用于诊断，不据此完全放弃预测或选定最终方法。','',
 '后续应先冻结本轮 rank、背景和方法选择，再增加多个滚动预测起点、对不同时间子窗口做载荷稳定性检查，并使用完整保留的 2026 年 4 月进行独立验证。解释性主线可以以 Log-ER 自动 rank 为主要结果，固定 rank 敏感性和 EOF 为对照；方法主张应与实际稳定性、重建和外部预测证据一致。此处未来的稳定性/留出验证计划不写成已完成。','',
 '## 8. 可复现文件与验证','',
 'EXPERIMENT_CONFIG.json 保存已确认方案；+eastasia/config.m 保存具体计算参数。Run_EastAsia.m 是每个窗口入口；scripts/run_pipeline.py 按数据与校准状态推进流程。dependencies/SOURCE_MANIFEST.json 记录从旧实验复制的算法源码与 SHA256，v4 不依赖后续可能删除的旧 v2 目录。','',
 'validation/selftest.json 包含连续时段与原实现的等价检查、MAM 分段矩阵与显式计算核对、CP-LS 和原生 dual 的合成信号恢复、NetCDF/GRIB sentinel 对照等。validation/integration_test.json 是独立小规模合成数据的完整流程核验；其中注入的 rank 和校准仅用于测试程序分支，不是 rank estimator 的统计验证。','',
 '原始结果：results/<窗口>/rank_diagnostics.json、rank_path.csv、reconstruction_metrics.csv、reconstruction_by_level.csv、forecast_metrics.csv（仅 pilot）、rXX 中的模型和诊断文件。logs/pipeline_status.json 记录真实运行状态。各模型 predictions_frozen.json 在读入未来目标之前写入，固定 rank 也在同一冻结步骤之前完成。','',
 f'本报告生成时，自检状态 {js(ROOT/"validation/selftest.json").get("status","待定")}；合成流程状态 {js(ROOT/"validation/integration_test.json").get("status","待定")}；数据档案状态 {manifest.get("status","待定")}；总流程状态 {pipeline.get("status","尚未启动") }。','',
 '磁盘清理授权已记录：需要空间时可清理原 v2，但保留 v2_HanCP；v1 中保留 cc26 相关函数及必要支持文件。本次剩余空间足够，当前没有删除旧实验。','',
 '数据引用：Hersbach et al. (2020), The ERA5 global reanalysis, Quarterly Journal of the Royal Meteorological Society, 146, 1999–2049, doi:10.1002/qj.3803。陆地轮廓：Natural Earth 1:110m land（public domain），来源记录于 data/ne_110m_land.geojson。','']
 (REPORT/'EAST_ASIA_EXPERIMENT_ZH.md').write_text('\n'.join(lines))
 rc=subprocess.run([sys.executable,str(ROOT/'scripts/render_report.py')],cwd=ROOT).returncode
 if rc:raise SystemExit(rc)
 print(status,manifest.get('hours',0),completed)
if __name__=='__main__':main()
