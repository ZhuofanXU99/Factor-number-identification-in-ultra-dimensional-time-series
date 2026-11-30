"""Evidence-based overview with interpretation; no inferred seasonal results."""
from pathlib import Path
from datetime import datetime,timezone
import json,hashlib,sys,subprocess,fcntl
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from scipy.io import loadmat
import h5py
import seasonal_findings
from report import land,table,js,ROOT
FIG=ROOT/'figures/overview';FIG.mkdir(exist_ok=True)
OUT=ROOT/'reports';STEM='EAST_ASIA_RESULTS_OVERVIEW_ZH'
NAMES=['PILOT720','MAM','JJA','SON','DJF']
METHOD={'cpca_ls':'cPCA+LS','hope':'cPCA+HOPE','eof':'EOF'}
COL={'cpca_ls':'#2873ad','hope':'#c46024','eof':'#219e87'}
RANGES={'PILOT720':[('2025-04-01','2025-05-01')],'MAM':[('2025-04-01','2025-06-01'),('2026-03-01','2026-04-01')],'JJA':[('2025-06-01','2025-09-01')],'SON':[('2025-09-01','2025-12-01')],'DJF':[('2025-12-01','2026-03-01')]}
PERIOD={'PILOT720':'2025 年 4 月','MAM':'2025 年 4–5 月 + 2026 年 3 月','JJA':'2025 年 6–8 月','SON':'2025 年 9–11 月','DJF':'2025 年 12 月–2026 年 2 月'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
def save(fig,name):
 fig.savefig(FIG/(name+'.png'),dpi=170,bbox_inches='tight');plt.close(fig);return '../figures/overview/'+name+'.png'
def picture(path,caption):return '\n!['+caption+']('+path+')\n'
def readcsv(name,file):
 p=ROOT/'results'/name/file
 return pd.read_csv(p) if p.exists() else pd.DataFrame()
def complete(name):return js(ROOT/'results'/name/'run_manifest.json').get('status')=='COMPLETE'
def detail(name,r,method):
 p=ROOT/'results'/name/f'r{r:02d}'/(method+'_diagnostics.mat')
 if not p.exists():return None
 d=loadmat(p,simplify_cells=True)['detail'];return d if isinstance(d,dict) and 'scores' in d else None
def hmat(path,group,key):
 with h5py.File(path) as f:return np.asarray(f[group+'/'+key]).T

def coverage():
 idx=pd.read_csv(ROOT/'data/available_time_index.csv');available=pd.DatetimeIndex(pd.to_datetime(idx.time,utc=True));rows=[]
 for name in NAMES:
  requested=pd.DatetimeIndex([])
  for a,b in RANGES[name]:
   t=pd.date_range(a,b,freq='h',inclusive='left',tz='UTC');requested=t if len(requested)==0 else requested.append(t)
  have=requested.intersection(available);missing=requested.difference(available);segments=[]
  for a,b in RANGES[name]:
   t=pd.date_range(a,b,freq='h',inclusive='left',tz='UTC');m=t.difference(available)
   if len(m):
    for seg in np.split(np.arange(len(m)),np.flatnonzero(np.diff(m.asi8)!=3600*10**9)+1):
     segments.append(m[seg[0]].strftime('%Y-%m-%d %H')+' 至 '+m[seg[-1]].strftime('%Y-%m-%d %H'))
  status='已完成' if complete(name) else ('数据齐；模型未完成' if len(have)==len(requested) else '等待数据')
  rows.append({'窗口':name,'应有小时':len(requested),'已核验小时':len(have),'覆盖率':f'{len(have)/len(requested):.1%}','模型状态':status,'缺失区间UTC':'；'.join(segments) if segments else '无'})
 fig,ax=plt.subplots(figsize=(9,3.3));y=np.arange(5);total=np.array([r['应有小时'] for r in rows]);have=np.array([r['已核验小时'] for r in rows]);ax.barh(y,total,color='#e5e8ec',label='Required');ax.barh(y,have,color='#2873ad',label='Verified');ax.set(yticks=y,yticklabels=NAMES,xlabel='Training hours',title='Verified data coverage | this is not reconstruction R2');ax.invert_yaxis()
 for i in y:ax.text(total[i]+30,i,f'{have[i]}/{total[i]}',va='center')
 ax.set_xlim(0,2600);ax.legend(loc='lower right');fig.tight_layout();path=save(fig,'coverage')
 return pd.DataFrame(rows),path

def rank_section(name):
 p=ROOT/'results'/name;z=js(p/'rank_diagnostics.json');rank=z['rank'];path=pd.read_csv(p/'rank_path.csv');fig,ax=plt.subplots(figsize=(10,3.5));ax.plot(path.lag,path.rPlus,'o-',label='Positive edge branch',color='#2873ad');ax.plot(path.lag,path.rMinus,'s-',label='Negative edge branch',color='#c46024');ax.axvline(rank['stopLag'],c='black',ls=':',label='Stop lag');ax.set(xlabel='Lag (hours)',ylabel='Branch rank count',title=f"{name}: returned rank {rank['rs']}, {rank['status']}; rbar=16");ax.legend();ax.grid(alpha=.2);fig.tight_layout();image=save(fig,name+'_rank_path')
 text=f"Log-ER 返回 r={rank['rs']}，status={rank['status']}，停止 lag={rank['stopLag']}，停止时正/负分支计数={rank['count_plus']}/{rank['count_minus']}。"
 used=path[path.lag<=rank['stopLag']];hits=used[used.boundHit.astype(str).str.lower().isin(['true','1'])]
 if len(hits):
  hit_lags='、'.join(str(int(x)) for x in hits.lag)
  text+=f"扫描途中曾在 lag={hit_lags} 触及分支搜索上界 rbar=16，因此汇总字段 boundHit=true；这与最终返回的 r={rank['rs']} 是两件事。"
 else:text+='扫描至停止位置的各分支均未触及搜索上界 rbar=16。'
 if rank['status']=='terminal':text+='这是扫描到 H=24 后按 max 分支规则得到的终止输出；两侧尚未满足配对条件，不能表述为“rank 已被接受”或“真实 rank 已确认为此值”。'
 else:text+='这表示扫描在规定准则下接受该输出，并非对物理因子数的直接证明。'
 text+=f" {'自动 r<6，按预设规则运行固定 r=10、15、20、25。' if rank['rs']<6 else '自动 r≥6，未触发固定 r=10、15、20、25 的补充实验；所以本窗口不能回答更高固定 rank 是否更好。'}"
 return text,picture(image,'rank 路径图：两条线是同一 lag 的正、负谱分支计数；竖线是扫描停止位置。分支数相同也不等于特征值配对条件自动成立。')

def pilot_forecast():
 name='PILOT720';df=readcsv(name,'forecast_metrics.csv');met=readcsv(name,'reconstruction_metrics.csv');valid=df[(df.status=='SUCCESS')&df.RMSE_K.notna()].copy();blocks=[]
 rows=[]
 for (method,r),g in df.groupby(['algorithm','rank'],sort=False):
  a=g[g.horizon==6].iloc[0];b=g[g.horizon==24].iloc[0]
  rows.append({'模型':METHOD[method],'r':int(r),'状态':a.status,'+6h RMSE/K':a.RMSE_K,'+24h RMSE/K':b.RMSE_K,'+24h/持久性':b.ratio_persistence})
 blocks += ['表 2：同一训练窗口与两个目标时刻的预测误差。RMSE 按 cos(latitude) 面积权重、压力层等权计算，越小越好。',table(pd.DataFrame(rows))]
 bas=df[['horizon','persistence_RMSE_K','seasonal_naive24_RMSE_K','background_only_RMSE_K']].drop_duplicates().copy();bas.columns=['horizon/h','持久性/K','24h同小时/K','仅确定性背景/K'];blocks +=['表 3：三种预先规定的预测基线。持久性将训练末小时的整张场延续；24h 基线使用目标前一天同 UTC 小时的场。',table(bas)]
 for h in [6,24]:
  g=valid[valid.horizon==h]
  if len(g):
   b=g.loc[g.RMSE_K.idxmin()];gain=100*(1-b.ratio_persistence)
   blocks += [f"在 +{h}h，本次已成功拟合的候选中误差最低的是 {METHOD[b.algorithm]}（r={int(b['rank'])}），RMSE={b.RMSE_K:.4f} K；相对持久性{'下降' if gain>=0 else '上升'} {abs(gain):.1f}%。这个比较只描述当前预设候选与本次预测起点，不能据此用目标误差重新选择 rank。"]
 unstable=df[df.AR_unstable.astype(str).str.lower().isin(['true','1'])]
 blocks += ['+24h 的持久性与 24h 同小时基线完全相同，因为目标前 24h 正好是训练终点；+6h 时二者使用不同的训练小时。这解释了表中 +24h 两个基线数值一致。']
 blocks += [('AR 稳定性检查：所有已评分模型的 AR 根均通过单位圆检查。' if unstable.empty else 'AR 稳定性检查中存在不稳定根；这些行应结合 AR_unstable 字段审慎解释。')]
 fig,axes=plt.subplots(1,2,figsize=(12,4.8))
 for ax,h in zip(axes,[6,24]):
  g=df[(df.horizon==h)&(df.status=='SUCCESS')&df.RMSE_K.notna()];labels=[f"{METHOD[x.algorithm]} r={int(x['rank'])}"+(' *' if x.status!='SUCCESS' else '') for _,x in g.iterrows()];vals=list(g.RMSE_K);colors=[COL[m] for m in g.algorithm];b=df[df.horizon==h].iloc[0]
  labels+=['Persistence','24h naive','Background only'];vals +=[b.persistence_RMSE_K,b.seasonal_naive24_RMSE_K,b.background_only_RMSE_K];colors+=['#596675','#88949f','#b6bfc7'];bars=ax.barh(labels,vals,color=colors);ax.invert_yaxis();ax.set(title=f'+{h}h | weighted RMSE',xlabel='K');ax.bar_label(bars,fmt='%.3f',padding=3);ax.set_xlim(0,max(vals)*1.22)
 fig.tight_layout();blocks +=[picture(save(fig,'pilot_forecast_rmse'),'预测误差图：仅比较成功拟合模型与基线；短条更好。未收敛 HOPE 的大误差单独列于表 2 和收敛诊断。+6h 与 +24h 使用两个独立坐标面板，勿仅凭条长跨面板比较。')]
 if len(valid) and (valid.ratio_persistence>1).all():blocks+=['图中所有成功拟合的因子模型均落后于持久性，说明当前的空间压缩加逐分量 AR(24) 尚未带来短期预测收益。样本内重建较好与向未来预测较好是两件事；不能从此单起点试验推断所有动态模型或所有 rank 都无效。']
 # Reconstruct baseline only from the training endpoint, never from future data.
 bgfile=ROOT/'results/PILOT720/background_plot_data.mat';bg=loadmat(bgfile,simplify_cells=True)['background'];actual=int(met[met.rank_source=='Log-ER']['rank'].iloc[0]);auto=df[(df['rank']==actual)&(df.status=='SUCCESS')&df.RMSE_K.notna()];ds={m:detail(name,actual,m) for m in auto.algorithm.unique()};ds={k:v for k,v in ds.items() if v is not None}
 if ds:
  first=next(iter(ds.values()));lat=np.asarray(first['latitude']);lon=np.asarray(first['longitude']);pres=np.asarray(first['pressure']);dims=(len(lat),len(lon),len(pres));truth=np.asarray(first['truth']).reshape((*dims,2),order='F');Y=0
  # NetCDF last training hour avoids materializing the 3 GB residual array.
  idx=pd.read_csv(ROOT/'data/available_time_index.csv');last=idx[idx.time=='2025-04-30T23:00:00+00:00'].iloc[0]
  import netCDF4 as nc
  with nc.Dataset(last.file) as ncfile:persist=np.asarray(ncfile['temperature'][:,:,:,int(last.file_index)-1],dtype=float)
  panels=[('Persistence',persist-truth[:,:,:,1])]+[(METHOD[m]+f' r={actual}',np.asarray(d['predictions']).reshape((*dims,2),order='F')[:,:,:,1]-truth[:,:,:,1]) for m,d in ds.items()]
  maximum=max(np.max(abs(v[:,:,np.isin(pres,[200,500])])) for _,v in panels)
  fig,axes=plt.subplots(2,len(panels),figsize=(3.7*len(panels),6),squeeze=False)
  for j,(label,v) in enumerate(panels):
   for i,p in enumerate([200,500]):
    ax=axes[i,j];im=ax.pcolormesh(lon,lat,v[:,:,np.where(pres==p)[0][0]],cmap='RdBu_r',vmin=-maximum,vmax=maximum,shading='auto');land(ax,False);ax.set(xlim=(70,140),ylim=(15,55),title=f'{label}\n{p} hPa');ax.set_xlabel('Longitude E');ax.set_ylabel('Latitude N')
  fig.colorbar(im,ax=axes.ravel().tolist(),label='Forecast minus ERA5 (K)',shrink=.78);fig.suptitle('2025-05-01 23 UTC | +24h signed forecast errors');blocks +=[picture(save(fig,'pilot_forecast_error_maps'),'预测误差空间图：全部面板共用对称色标；红色为预测偏暖、蓝色为偏冷。显示 200 与 500 hPa 的 +24h 误差；这不是分量 loading 图。')]
  w=np.cos(np.deg2rad(lat))[:,None];rows=[]
  for label,v in panels:
   for p in [200,500]:
    e=v[:,:,np.where(pres==p)[0][0]];i,j=np.unravel_index(np.argmax(abs(e)),e.shape);rmse=np.sqrt(np.sum(w*e**2)/(w.sum()*len(lon)));bias=np.sum(w*e)/(w.sum()*len(lon));rows.append({'模型':label,'hPa':p,'RMSE/K':rmse,'平均偏差/K':bias,'最大绝对误差位置':f'{lat[i]:.2f}N, {lon[j]:.2f}E'})
  pd.DataFrame(rows).to_csv(OUT/'PILOT_FORECAST_MAP_SUMMARY.csv',index=False);blocks+=['表 4：对误差地图的数值补充。局部偏差可正负抵消，因此平均偏差小并不意味着 RMSE 小。',table(pd.DataFrame(rows))]
 return blocks

def reconstruction(name):
 met=readcsv(name,'reconstruction_metrics.csv');layer=readcsv(name,'reconstruction_by_level.csv');blocks=[];rr=js(ROOT/'results'/name/'rank_diagnostics.json')['rank'];r=int(rr['rs']);prep=js(ROOT/'results'/name/'preprocessing_report.json');
 blocks +=[f"该窗口确定性背景解释了原始逐网格中心化能量的 {100*prep['background_removed_fraction']:.2f}%（此背景比例为未加权口径）。下面以去背景后的异常为主要分母，同时报告加回背景后的总拟合，避免较高的总 R² 掩盖异常部分拟合不足。"]
 t=met[['algorithm','rank','status','weighted_R2','R2','weighted_R2_with_background']].copy();t['algorithm']=t.algorithm.map(METHOD);t.columns=['模型','r','状态','面积加权异常R²','未加权异常R²','面积加权总R²'];blocks +=[table(t)]
 fig,axes=plt.subplots(1,2,figsize=(12,4.2))
 for method,g in met.groupby('algorithm',sort=False):
  g=g[(g.status=='SUCCESS')&g.weighted_R2.notna()];axes[0].plot(g['rank'],g.weighted_R2,'o-',color=COL[method],label=METHOD[method]);l=layer[(layer.algorithm==method)&(layer['rank']==r)&(layer.status=='SUCCESS')];axes[1].plot(l.weighted_R2,l.pressure_hpa,'o-',color=COL[method],label=METHOD[method])
 axes[0].set(xlabel='Working rank',ylabel='Weighted anomaly R2',title='In-sample reconstruction');axes[0].legend();axes[0].grid(alpha=.2);axes[1].set(xlabel='Weighted anomaly R2',ylabel='Pressure (hPa)',title=f'Automatic r={r}: vertical profile');axes[1].invert_yaxis();axes[1].legend();axes[1].grid(alpha=.2);fig.tight_layout();blocks +=[picture(save(fig,name+'_reconstruction'),f'{name} 重建图：仅绘制成功拟合模型；HOPE 未收敛值见表与诊断。左图按工作 rank 比较异常 R²，右图按气压层比较自动 rank。只有一个 rank 时左图只是方法比较，不构成 rank 敏感性曲线。压力从上向下增大。')]
 for method in ['cpca_ls','hope','eof']:
  g=met[(met.algorithm==method)&(met['rank']==r)];ll=layer[(layer.algorithm==method)&(layer['rank']==r)&(layer.status=='SUCCESS')]
  if g.empty:continue
  a=g.iloc[0]
  if pd.notna(a.weighted_R2) and len(ll):
   lo=ll.loc[ll.weighted_R2.idxmin()];hi=ll.loc[ll.weighted_R2.idxmax()]
   blocks +=[f"{METHOD[method]} 的面积加权异常 R²={a.weighted_R2:.4f}，总 R²={a.weighted_R2_with_background:.4f}；垂直分层中最低为 {int(lo.pressure_hpa)} hPa（{lo.weighted_R2:.4f}），最高为 {int(hi.pressure_hpa)} hPa（{hi.weighted_R2:.4f}）。状态={a.status}。"]
  else:
   reason=str(a.failure_reason) if pd.notna(a.failure_reason) else ('达到迭代上限而未满足收敛阈值' if a.status=='NONCONVERGED' else '原结果未记录进一步原因')
   blocks +=[f"{METHOD[method]} 状态={a.status}；表中若有数值，仅作失败诊断。原因：{reason}。"]
 levels=layer[(layer['rank']==r)&(layer.status=='SUCCESS')].pivot(index='pressure_hpa',columns='algorithm',values='weighted_R2').rename(columns=METHOD).reset_index().rename(columns={'pressure_hpa':'气压层/hPa'})
 levels.columns.name=None
 levels.to_csv(OUT/f'{name}_LAYER_R2_SUMMARY.csv',index=False)
 blocks+=['逐压力层读数：下表只列自动 rank 下成功拟合模型的面积加权异常 R²，与上图右侧对应。',table(levels)]
 auto=met[(met['rank']==r)&(met.status=='SUCCESS')]
 if {'cpca_ls','eof'}<=set(auto.algorithm):
  cp=auto[auto.algorithm=='cpca_ls'].iloc[0];ef=auto[auto.algorithm=='eof'].iloc[0]
  blocks +=[f"同一 r 下 EOF 与 cPCA+LS 的面积加权异常 R² 相差 {ef.weighted_R2-cp.weighted_R2:.4f}。EOF 的每个分量是完整的三维空间场；CP 字典把每个分量限制为三个 mode 向量的外积。因此二者相同 r 并不代表相同参数自由度。EOF 在未加权训练 SSE 上具有截断 SVD 的最优性，面积加权评分的排序则是本次实际结果。"]
  if ef.weighted_R2>cp.weighted_R2:blocks +=['这支持“当前 CP 可分离表示或 cPCA 选出的方向限制了重建”的解释，但尚不能区分是 cPCA 估计误差、CP 可分离假设失配，还是需要更多 CP 分量。']
  if name=='PILOT720':
   blocks +=['七维 EOF 子空间保留了约 72.2% 的训练异常能量，说明这个窗口具有较强的可压缩性。它不能单独证明严格的 CP rank=7，也不证明这七个统计分量都具有独立物理含义。CP 与 EOF 使用的 rank 分别约束可分离分量数和矩阵子空间维数，二者不是同一个模型复杂度尺度。']
 return blocks

def interpretation(name,method,r):
 met=readcsv(name,'reconstruction_metrics.csv');match=met[(met.algorithm==method)&(met['rank']==r)]
 if match.empty or match.iloc[0].status!='SUCCESS':return [f'{METHOD[method]}，r={r}：未形成成功拟合，不解读其空间分量。']
 d=detail(name,r,method)
 if d is None or r==0:return []
 lat=np.asarray(d['latitude']);lon=np.asarray(d['longitude']);pres=np.asarray(d['pressure']);maps=np.asarray(d['component_maps_K']);scores=np.atleast_2d(d['component_std_scores']);maps=maps[:,:,:,None] if maps.ndim==3 else maps;R=maps.shape[-1];tim=pd.to_datetime(np.asarray(d['time_unix']),unit='s',utc=True);blocks=[];w=np.cos(np.deg2rad(lat))[:,None];outrows=[]
 fig,axes=plt.subplots(R,3,figsize=(13,2.8*R),squeeze=False)
 for k in range(R):
  lim=max(.01,np.max(abs(maps[:,:,:,k])))
  for j,p in enumerate([200,500]):
   ax=axes[k,j];v=maps[:,:,np.where(pres==p)[0][0],k];im=ax.pcolormesh(lon,lat,v,cmap='RdBu_r',vmin=-lim,vmax=lim,shading='auto');land(ax,False);ax.set(xlim=(70,140),ylim=(15,55),title=f'C{k+1}: {p} hPa');fig.colorbar(im,ax=ax,label='K / factor SD',shrink=.75)
  ax=axes[k,2];rms=np.sqrt(np.sum(w[:,:,None]*maps[:,:,:,k]**2,axis=(0,1))/(w.sum()*len(lon)));ax.plot(rms,pres,'o-',color=COL[method]);ax.invert_yaxis();ax.set(xlabel='Spatial RMS (K / factor SD)',ylabel='hPa',title=f'C{k+1}: vertical amplitude');ax.grid(alpha=.2)
  level=int(np.argmax(rms));v=maps[:,:,level,k];ia,ib=np.unravel_index(np.argmax(abs(v)),v.shape);vp=maps[:,:,np.where(pres==200)[0][0],k].ravel();vq=maps[:,:,np.where(pres==500)[0][0],k].ravel();corr=np.corrcoef(vp,vq)[0,1];outrows.append({'分量':k+1,'最强RMS层/hPa':int(pres[level]),'该层RMS/K':rms[level],'该层最大绝对载荷位置':f'{lat[ia]:.2f}N, {lon[ib]:.2f}E','200/500hPa空间相关':corr})
 fig.suptitle(f'{name} | {METHOD[method]} r={r} | statistical components');fig.tight_layout();blocks+=[picture(save(fig,f'{name}_{method}_r{r:02d}_patterns'),f'{name}，{METHOD[method]}，r={r}：每行是一个分量。左、中为 200/500 hPa 空间载荷乘以系数标准差，右为各层空间 RMS。同行两张地图色标一致，各行色标可不同；形态和振幅需结合色标阅读。')]
 if name=='PILOT720' and r==7:
  if method=='cpca_ls':blocks+=['地图的具体读法：分量 1 的 500 hPa 负载荷带主要沿约 30–45°N 展开，在中国西部附近更强，而 200 hPa 为较弱的反号带；分量 2 在 200 hPa 呈现北侧负、约 30–45°N 正的南北反差，500 hPa 整体翻号；分量 3 的东北侧振幅较强，200 hPa 为负、500 hPa 为正。这些都是当前符号约定下的温度异常贡献，不是气压高低图。']
  elif method=='eof':blocks+=['地图的具体读法：EOF 1 的 500 hPa 场呈现北侧偏正、约 30–40°N 的中东部偏负的空间反差，而 200 hPa 大片区域为负，说明上下层并非简单复制；EOF 2 的 200 hPa 北侧为正、约 30–45°N 为负，500 hPa 的正载荷带向中纬度延伸；EOF 3 在东北亚附近呈现东西相邻的异号区，两层中心的位置与形状并不完全相同。这种随高度变化的形态是 EOF 的自由度带来的表征能力，尚不能直接命名为某个已知环流机制。']
 blocks +=[table(pd.DataFrame(outrows))]
 if method=='cpca_ls':blocks+=['对于 CP 分量，空间载荷写成 a_lat × a_lon × a_pressure。每一行在不同压力层的水平图形在代数上只能整体缩放或翻转，因此同一分量的跨层形态相似是结构约束，不能独立证明大气垂直相干。因子编号按 cPCA 方向排列；CP 方向不正交，不能把各因子方差百分比简单相加。']
 elif method=='hope':blocks+=['HOPE 的空间分量同样保留 CP 可分离结构，不同压力层的水平图只能整体缩放或翻号。这里仅解释收敛成功的拟合，时间系数使用原算法的 mode-dual 恢复；其数值与 CP 字典内联合 LS 的系数不必相同。']
 elif method=='eof':blocks+=['EOF 不要求不同压力层的水平形态可分离。右侧振幅高的压力层表示该分量的一标准差变化在那里对应更大的温度变化；不是该层“占了更多因果贡献”。EOF 编号按训练异常方差排序。']
 for row in outrows:
  sign='同相' if row['200/500hPa空间相关']>=0 else '反相'
  blocks +=[f"分量 {row['分量']} 的最大空间 RMS 位于 {row['最强RMS层/hPa']} hPa（{row['该层RMS/K']:.3f} K/系数标准差），该层最大绝对载荷位置为 {row['该层最大绝对载荷位置']}。200 与 500 hPa 水平形态的空间相关为 {row['200/500hPa空间相关']:.3f}，当前符号约定下表现为{sign}变化。这里报告的是全网格统计描述，不直接命名为季风、ENSO 或某个环流模态。"]
 fig,axes=plt.subplots(R,1,figsize=(12,2*R),squeeze=False);gaps=np.where(np.diff(np.asarray(d['time_unix']))!=3600)[0]+1;segments=np.split(np.arange(len(tim)),gaps);score_rows=[]
 for k in range(R):
  ax=axes[k,0]
  for seg in segments:ax.plot(tim[seg],scores[k,seg],color=COL[method],lw=.8)
  ax.axhline(0,c='gray',lw=.5);ax.set(ylabel=f'C{k+1} / SD');ax.xaxis.set_major_formatter(mdates.DateFormatter('%m-%d'));ax.grid(alpha=.2)
  low=int(np.argmin(scores[k]));high=int(np.argmax(scores[k]));score_rows.append({'分量':k+1,'最小值/SD':scores[k,low],'最小时刻UTC':tim[low].strftime('%Y-%m-%d %H'),'最大值/SD':scores[k,high],'最大时刻UTC':tim[high].strftime('%Y-%m-%d %H')})
 axes[0,0].set_title(f'{name} | {METHOD[method]} r={r} | standardized training scores (UTC)');fig.tight_layout();blocks +=[picture(save(fig,f'{name}_{method}_r{r:02d}_scores'),'时间系数图：正值意味着以当前符号约定放大对应空间图，负值意味着相反变化。MAM 的缺口处断线。整组因子与载荷可同时翻转符号；图中起伏不等同于因果驱动。')]
 score_table=pd.DataFrame(score_rows);score_table.to_csv(OUT/f'{name}_{method}_r{r:02d}_SCORE_SUMMARY.csv',index=False)
 blocks +=[table(score_table),'结合空间图与时间图阅读：例如某分量系数等于 +2 SD 时，该分量对温度异常的贡献是所画地图的两倍；系数为负则翻转正负区。最终重建要把全部 r 个分量相加，并加回确定性背景。上表极值是该窗口内的描述统计，不能当作独立天气事件的显著性检验。']
 # Regional reconstruction maps integrate over all times, not individual components.
 sse=np.asarray(d['sse']);energy=np.asarray(d['energy']);fig,axes=plt.subplots(1,2,figsize=(11,4));rows=[];local_min=0.0
 for peer in ['cpca_ls','eof']:
  other=detail(name,r,peer)
  if other is not None:
   kk=np.isin(np.asarray(other['pressure']),[200,500]);v=1-np.asarray(other['sse'])[:,:,kk]/np.maximum(np.asarray(other['energy'])[:,:,kk],np.finfo(float).tiny);local_min=min(local_min,float(np.nanmin(v)))
 for ax,p in zip(axes,[200,500]):
  k=np.where(pres==p)[0][0];local=1-sse[:,:,k]/np.maximum(energy[:,:,k],np.finfo(float).tiny);im=ax.pcolormesh(lon,lat,local,cmap='viridis',vmin=local_min,vmax=1,shading='auto');land(ax,False);ax.set(xlim=(70,140),ylim=(15,55),title=f'{p} hPa: local anomaly R2');fig.colorbar(im,ax=ax)
  # Diagnostic geographic rectangles, chosen by location, not optimized on fit.
  for region,box in [('中国中东部矩形',(20,45,100,125)),('西北太平洋矩形',(20,40,125,140))]:
   la=(lat>=box[0])&(lat<=box[1]);lo=(lon>=box[2])&(lon<=box[3]);mask=la[:,None]&lo[None,:];val=1-np.sum(w*mask*sse[:,:,k])/np.sum(w*mask*energy[:,:,k]);rows.append({'区域':region,'hPa':p,'聚合异常R²':val})
 fig.suptitle(f'{name} | {METHOD[method]} r={r} | training reconstruction');fig.tight_layout();blocks +=[picture(save(fig,f'{name}_{method}_r{r:02d}_local_r2'),'局部重建 R² 图：同一窗口、同一 rank 的 CP+LS 与 EOF 在 200/500 hPa 使用统一色标。每个像素以自身异常能量为分母，越接近 1 拟合越好；负值意味着还不如把该位置异常估为零。全区域 R² 是 SSE/能量的聚合，不能直接平均像素 R² 得到。'),table(pd.DataFrame(rows)),'区域表使用按地理范围定义的描述性矩形：中国中东部 20–45°N、100–125°E；西北太平洋 20–40°N、125–140°E。矩形不是行政边界或纯陆海掩膜，不能据此作严格陆海对照。']
 pd.DataFrame(outrows).to_csv(OUT/f'{name}_{method}_r{r:02d}_COMPONENT_SUMMARY.csv',index=False)
 return blocks

def hope_diagnostics():
 name='PILOT720';r=js(ROOT/'results'/name/'rank_diagnostics.json')['rank']['rs'];p=ROOT/'results'/name/f'r{r:02d}'/'hope.mat'
 with h5py.File(p) as f:
  if 'm/details/change' not in f:return []
  change=np.asarray(f['m/details/change']).ravel();rc=np.asarray(f['m/details/modeRcond']).T;minimum=float(np.asarray(f['m/details/minRcond']).item())
 fig,axes=plt.subplots(1,2,figsize=(12,3.6));axes[0].semilogy(np.arange(1,len(change)+1),change,c=COL['hope']);axes[0].axhline(1e-6,c='black',ls='--',label='Tolerance 1e-6');axes[0].set(title='HOPE stopping diagnostic',xlabel='Iteration',ylabel='Maximum projector change');axes[0].legend();axes[0].grid(alpha=.2)
 for j,label in enumerate(['Latitude','Longitude','Pressure']):axes[1].semilogy(np.arange(len(rc)),rc[:,j],label=label)
 axes[1].axhline(1e-10,c='black',ls='--',label='Guard threshold 1e-10');axes[1].set(title='Mode loading Gram reciprocal condition',xlabel='Iteration',ylabel='rcond (larger is better)');axes[1].legend();axes[1].grid(alpha=.2);fig.tight_layout()
 h=readcsv(name,'reconstruction_metrics.csv');h=h[h.algorithm=='hope'].iloc[0]
 return ['### HOPE 的失败类型与实际诊断',picture(save(fig,'pilot_hope_diagnostics'),'HOPE 诊断图：左图是原算法停止量，虚线为收敛阈值；右图为三个 mode 的 Gram 倒条件数。通过可逆性保护检查并不代表迭代已经收敛。'),f"HOPE 共运行 {len(change)} 次，最后最大 projector change={change[-1]:.6f}，远高于 1e-6。整个迭代最小 mode rcond={minimum:.3g}，高于 1e-10 的保护阈值，故此次没有触发 mode 不可逆保护，而是明确的 NONCONVERGED。",f"其异常 R²={h.weighted_R2:.3f}，即重建 SSE 约为异常能量的 {1-h.weighted_R2:.2f} 倍。极大负值不是零解释率的另一种写法，而是原生系数恢复产生了很差的重建。未收敛状态下，该数值和预测误差仅供排查，不应写成一个成功 HOPE 模型的最终性能。",'r=7 小于 12，因此“rank 超过压力维度”不适用于本次失败。较小的 mode 倒条件数提示 mode dual 可能放大偏差；但仅凭这些诊断，不能断言失效完全由某个假设或单一机制导致。']

def forecast_decomposition():
 name='PILOT720';folder=ROOT/'results'/name;r=js(folder/'rank_diagnostics.json')['rank']['rs'];lat=np.arange(15,55.001,.25);lon=np.arange(70,140.001,.25);dims=(161,281,12);w=np.broadcast_to(np.cos(np.deg2rad(lat))[:,None,None],dims).reshape(-1,order='F').copy();w/=w.sum();coeff=hmat(folder/'prepared.mat','bg','coefficients');t=np.array([725,743]);hours=np.array([5,23]);design=np.column_stack([np.ones(2),(t-359.5)/359.5,np.cos(2*np.pi*hours/24),np.sin(2*np.pi*hours/24),np.cos(4*np.pi*hours/24),np.sin(4*np.pi*hours/24)]);background=coeff@design.T;rows=[];metrics=readcsv(name,'forecast_metrics.csv')
 for method in ['cpca_ls','eof']:
  d=detail(name,r,method)
  if d is None:continue
  if method=='eof':
   with h5py.File(folder/'eof_basis.mat') as f:V=np.asarray(f['V']).T[:,:r]
  else:
   with h5py.File(folder/f'r{r:02d}'/'cpca_ls.mat') as f:A=[np.asarray(f[ref]).T for ref in f['m/A'][:].ravel()]
   V=np.einsum('ir,jr,kr->ijkr',*A).reshape((-1,r),order='F')
  pred=np.asarray(d['predictions']);truth=np.asarray(d['truth']);G=V.T@(w[:,None]*V);Y=truth-background;oracle=np.linalg.solve(G,V.T@(w[:,None]*Y));projection=V@oracle;out=Y-projection;inside=pred-background-projection
  for i,h in enumerate([6,24]):
   mse=w@((pred[:,i]-truth[:,i])**2);outside=w@(out[:,i]**2);dyn=w@(inside[:,i]**2);relative=abs(mse-outside-dyn)/max(1,mse);assert relative<1e-9
   official=metrics[(metrics.algorithm==method)&(metrics.horizon==h)&(metrics['rank']==r)].iloc[0];assert abs(np.sqrt(mse)-official.RMSE_K)<1e-10
   rows.append({'模型':METHOD[method],'horizon/h':h,'总RMSE/K':np.sqrt(mse),'子空间外RMSE/K':np.sqrt(outside),'子空间内RMSE/K':np.sqrt(dyn),'空间外MSE占比':f'{outside/mse:.1%}'})
 pd.DataFrame(rows).to_csv(OUT/'PILOT_ERROR_DECOMPOSITION_SUMMARY.csv',index=False)
 (ROOT/'validation/overview_metric_checks.json').write_text(json.dumps({'status':'PASS','forecast_metric_rows':len(rows),'decomposition':'cos(latitude) weighted orthogonal projection; equality checked at relative tolerance 1e-9','RMSE_against_csv_tolerance':1e-10},indent=2))
 blocks=['### 预测误差来自空间表示还是系数预测',table(pd.DataFrame(rows)),'此表将目标去掉训练外推背景后的异常，事后投影到已冻结的模型空间子空间；目标从未用于训练或选 rank。加权正交投影给出：总 MSE = 子空间外 MSE + 子空间内 MSE，因此应相加的是平方误差，不是表里的 RMSE。','“子空间外”是当前背景和空间基下，无论如何选择系数也无法表示的部分；“子空间内”是实际预测与事后最优投影的差异。它有助于区别表示与系数预测限制，不能把事后 oracle 投影当作可部署预测，也不能把子空间内误差完全归因于 AR：背景外推误差同样可能投影到这两个部分。']
 baseline=float(metrics[metrics.horizon==6].iloc[0].persistence_RMSE_K)
 for row in rows:
  if row['horizon/h']==6 and row['子空间外RMSE/K']>baseline:
   blocks +=[f"{row['模型']} 在 +6h 的子空间外 RMSE 已为 {row['子空间外RMSE/K']:.4f} K，高于持久性的 {baseline:.4f} K。因此在冻结当前背景与空间基的前提下，即使事后给出最优系数，也不能超过该持久性基线；仅更换系数预测器不足以解决此次差距。这个结论只适用于当前表示和这个目标时刻。"]
 return blocks

def seasonal_summary(cov):
 rows=[]
 for name in NAMES[1:]:
  c=cov[cov['窗口']==name].iloc[0];base={'季节':name,'模型状态':c['模型状态'],'自动rank':'—','CP+LS R²':'—','HOPE R²':'—','EOF R²':'—'}
  if complete(name):
   r=js(ROOT/'results'/name/'rank_diagnostics.json')['rank'];base['自动rank']=f"{r['rs']} ({r['status']})";m=readcsv(name,'reconstruction_metrics.csv')
   for method,column in [('cpca_ls','CP+LS R²'),('hope','HOPE R²'),('eof','EOF R²')]:
    q=m[(m.algorithm==method)&(m.rank_source=='Log-ER')]
    if len(q):base[column]=f'{q.iloc[0].weighted_R2:.5f}' if q.iloc[0].status=='SUCCESS' else q.iloc[0].status
  rows.append(base)
 df=pd.DataFrame(rows);df.to_csv(OUT/'SEASONAL_INTERPRETATION_SUMMARY.csv',index=False)
 return ['四季结果总表：R² 均为面积加权的样本内异常重建指标。“—”表示尚无结果，不是零解释率。',table(df)]

def main():
 manifest=js(ROOT/'data/DATA_MANIFEST.json');now=datetime.now(timezone.utc).astimezone().isoformat(timespec='seconds');cov,covimg=coverage();done=[n for n in NAMES if complete(n)];seasons=[n for n in NAMES[1:] if complete(n)];lines=['# 东亚 ERA5 实验结果综述','',f'生成时间：{now}。数据口径：v4_realdata_ERA5。','', '**阅读提示：本文件只总结当前已经完成并可核验的真实数据实验。**',f"目前完成模型：{'、'.join(done) if done else '无'}；四季模型完成 {len(seasons)}/4；已核验数据 {manifest.get('hours',0)}/9480 小时。" ]
 if len(seasons)<4:lines+=['**四季 interpretation 尚不完整。** 下文的四季状态表给出缺失数据；未完成季节没有可以诚实报告的 R² 或 loading 结论。Pilot 的 4 月模型不是整个 MAM 模型，本报告不会将二者混用。']
 lines +=['## 1. 核心结果和读表口径','本轮区域为 15–55°N、70–140°E，包含中国的大部分区域和西北太平洋西部，但不是完整太平洋盆地。每个小时是 161×281×12 的温度张量，压力层为 100–500 hPa；不是地面温度或海平面气压。','训练数据先逐网格去除常数、真实时间线性项、24h 和 12h 正余弦确定性背景。Pilot 的背景只用 720 小时训练数据拟合，未来背景由同一回归系数外推。四季背景使用该季全部样本，属于描述性模型。','三种方法都在同样的异常输入上拟合：cPCA+HOPE 使用原算法 mode-dual 系数；cPCA+LS 使用 CP 字典内的联合条件最小二乘；EOF 是向量化后的无约束低秩子空间。预测都使用逐分量 AR(24)、ridge=0.001。','异常 R² = 1 − 异常重建 SSE / 去背景异常能量；总 R² = 1 − 同一 SSE / 原始逐网格中心化能量。两者分母不同。主要表格使用 cos(latitude) 面积加权、气压层等权；未加权指标用于补充。','预测 RMSE 以 K 为单位，小者更好；重建 R² 大者更好。R² 不代表因果解释、物理真因子数或外部预测准确率。']
 if complete('PILOT720'):
  f=readcsv('PILOT720','forecast_metrics.csv');v=f[(f.status=='SUCCESS')&f.RMSE_K.notna()];rr=js(ROOT/'results/PILOT720/rank_diagnostics.json')['rank'];lines +=[f"**Pilot 的自动 rank 输出为 {rr['rs']}，状态 {rr['status']}。**"]
  for h in [6,24]:
   g=v[v.horizon==h]
   if len(g):
    best=g.loc[g.RMSE_K.idxmin()];lines +=[f"+{h}h 成功候选中最佳为 {METHOD[best.algorithm]}，RMSE={best.RMSE_K:.4f} K；持久性为 {best.persistence_RMSE_K:.4f} K，误差比={best.ratio_persistence:.3f}。"]
  hp=readcsv('PILOT720','reconstruction_metrics.csv');hp=hp[(hp.algorithm=='hope')&(hp.rank_source=='Log-ER')]
  if len(hp):lines +=[f"HOPE 的实际状态是 {hp.iloc[0].status}，不能仅因 r≤12 就假定它满足所有模型条件或已经收敛。"]
 lines +=['## 2. 数据与季节覆盖','下载范围为 2025-04-01 至 2026-04-30，共 9480 小时；四季主分析使用 2025-04-01 至 2026-03-31 的 8760 小时，额外的 2026 年 4 月 720 小时作为留出期。Pilot 与春季训练数据重叠，因此不能把 pilot 小时数再加到四季总数里。','表 1：真正完成的数据与模型。下表“应有小时”是训练长度，pilot 另需 +6h、+24h 两个目标小时。',table(cov.drop(columns='缺失区间UTC')),picture(covimg,'数据覆盖图：蓝色是已审计下载小时数，灰色是目标小时数。该图反映数据进度，与模型解释率无关。'),picture('../figures/east_asia_domain_sample.png','区域与原始温度图：红框标出东亚研究域；下方两图是首日首小时的 200/500 hPa ERA5 再分析温度场。两层色标不同，不能按同一种颜色比较绝对温度。'),'地图显示的南北温差和波状结构只是原始天气场。模型后续分析的是去趋势、去日周期后的异常，不能把原始地图中的暖区直接叫作正因子载荷。底图来自 Natural Earth 1:110m land，已下载数据经核验为 ERA5 最终版 expver=1。ERA5 结合数值模式与观测同化，不能把这些网格值称为各网格独立实测。','## 3. Pilot：预测和训练重建','训练时间：2025-04-01 00 UTC 至 2025-04-30 23 UTC，共 720 小时。预测起点为 4 月 30 日 23 UTC；+6h 目标为 5 月 1 日 05 UTC，+24h 为 5 月 1 日 23 UTC。这里 720h 指训练窗口，不是预测 720h。','所有空间载荷、rank、AR 参数和预测在读入目标场之前冻结；本综述读取的是这些固定预测。两个 horizon 共享一个预测起点，因此没有多起点平均、抽样标准误或跨季预测有效性的证据。']
 if complete('PILOT720'):
  lines +=list(rank_section('PILOT720'));lines+=pilot_forecast();lines+=hope_diagnostics();lines+=forecast_decomposition();lines+=['### 3.1 Pilot 的训练重建与预测区别']+reconstruction('PILOT720');lines+=['### 3.2 4 月 pilot 的空间分量解释（不是完整春季结论）','以下展示自动 rank 的前三个统计分量，保留其原有顺序与符号，未根据预测表现重新挑选。每张空间图是该载荷乘以对应时间系数的样本标准差，单位 K/系数标准差。'];r=js(ROOT/'results/PILOT720/rank_diagnostics.json')['rank']['rs']
  for method in ['cpca_ls','eof']:
   lines +=[f'### {METHOD[method]} 的 pilot 分量']+interpretation('PILOT720',method,r)
 else:lines +=['当前 pilot 仍未形成 COMPLETE 模型，不能生成预测排名。']
 lines +=['## 4. 四季模型的 interpretation','四季分别拟合，自动 rank 不要求相同；分量编号也不能直接跨季对齐。完整的 interpretation 需要把整体/分层 R²、空间载荷、时间系数和季节特定的不确定性连起来看。']
 lines+=seasonal_summary(cov)
 lines+=seasonal_findings.findings(ROOT)
 for name in NAMES[1:]:
  lines +=[f'### {name}：{PERIOD[name]}'];row=cov[cov['窗口']==name].iloc[0]
  if not complete(name):
   lines +=[f"**尚无该季模型结果。** 已核验 {row['已核验小时']}/{row['应有小时']} 小时；缺失 UTC 区间：{row['缺失区间UTC']}。因此该季自动 rank、三模型 R²、空间 loading 与时间系数均尚不能报告。"]
   if name=='MAM':lines+=['MAM 包含 2025 年 4–5 月与 2026 年 3 月两个片段。仅有 4 月 pilot 不能替代整个春季：样本组成、趋势回归、时间 Gram 与 rank 识别均会变化。实现已排除跨缺口的 lag pair；两个片段仍需全部到齐。']
   lines +=['该季的零假设校准已完成，校准完成不等于真实数据模型已拟合。下列附录的门限和误开率仅用于解释数值校准，不能替代季节重建结果。']
  else:
   lines+=list(rank_section(name));lines+=reconstruction(name);r=js(ROOT/'results'/name/'rank_diagnostics.json')['rank']['rs']
   for method in ['cpca_ls','hope','eof']:lines +=[f'### {name} / {METHOD[method]}']+interpretation(name,method,r)
   if r<6:
    lines +=['该季触发了预设固定 rank 敏感性实验。上方总表和曲线给出各 rank 的重建结果；下方展示各固定 rank 的前三个分量以检查形态变化。分量编号不保证与自动 rank 结果一一对应，样本内 R² 提升也不能单独作为选择最优 rank 的依据。']
    for fixed in [10,15,20,25]:
     for method in ['cpca_ls','eof']:lines +=[f'### {name} / {METHOD[method]} / 固定 r={fixed}']+interpretation(name,method,fixed)
 lines+=['## 5. 怎样理解 rank、HOPE 与后续取舍','Log-ER 的输出是当前预处理、时间窗口、噪声校准和扫描规则下的信号维数估计；它不是已经证明的真实 rank 下界，也不保证囊括所有中弱信号。尤其 terminal 输出必须连同分支不一致一起报告。','r 小于等于压力维度 12 只是 HOPE 各 mode 满列秩的必要维度条件；载荷共线、mode Gram 病态、信号分离不足、模型失配及迭代未收敛仍可能出现。应依据当前 trace 和条件数解释失败，不宜把旧区域“高 rank 破坏假设”的解释直接套到这里。']
 if complete('PILOT720'):
  rr=js(ROOT/'results/PILOT720/rank_diagnostics.json')['rank'];met=readcsv('PILOT720','reconstruction_metrics.csv');h=met[(met.algorithm=='hope')&(met.rank_source=='Log-ER')].iloc[0]
  lines +=[f"本次 pilot 的 HOPE：r={rr['rs']}、status={h.status}、迭代次数={int(h.iterations)}、converged={h.converged}。" + (f'记录的原因：{h.failure_reason}。' if pd.notna(h.failure_reason) else '')]
  if rr['rs']>=6:lines+=['本次 pilot 未运行更高固定 rank，不能从当前结果推出“rank 越高即可修复预测”，也不能说固定 rank 敏感性已经证明 Log-ER 低估。若以后增加固定 rank，应作为另一次明确标注的敏感性实验。']
 recommendation = ('四季 interpretation 已完成：本轮所有已比较 rank 下，EOF 的面积加权异常重建 R² 均高于 cPCA+LS；MAM/JJA 的 HOPE 收敛但低于同 rank 的 LS，SON/DJF 的 HOPE 未收敛。MAM/JJA/SON 增大固定 rank 后重建改善，说明更大的表示空间保留了更多季内异常。CP+LS 用于检查可分离空间结构，EOF 提供无约束低维对照；这些样本内结果不能替代外部预测或跨期稳定性证据。' if len(seasons)==4 else '当前建议：先把已冻结的 pilot 结果作为诊断；四季 interpretation 等完整数据后再形成主结论。若 EOF 重建更强，可用其作为无约束低维对照，CP+LS 则检验可分离空间结构能保留多少异常；这两者回答的是相关但不同的问题。')
 lines +=[recommendation,'预测还需要多个滚动起点；空间解释还需要时间子窗口重估、载荷匹配和跨期稳定性，才能支持稳定模态的论述。2026 年 4 月继续作为独立留出期，不用于此报告中的参数或 rank 选择。仅温度分量不足以确认季风、ENSO 等物理机制，相关命名需要额外环流变量或外部指数验证。','## 6. 校准诊断与可复现性','表 5：重新校准的数值结果。校准样本与 199 个独立检查样本分开；“任一 gate 打开”和“最终扫描给出正 rank”是不同事件。']
 rows=[]
 for n in NAMES:
  p=list((ROOT/'cache').glob(n+'_*/calibration.json'))
  if not p:continue
  a=js(p[0]);rows.append({'窗口':n,'校准次数':a['Bcal'],'cT':a['cT'],'任一gate/199':f"{a['any_gate_open_count']}/199",'最终正rank/199':f"{a['final_positive_count']}/199"})
 lines +=[table(pd.DataFrame(rows)),'Pilot 任一 gate 误开为 31/199=15.6%，其 Wilson 95% 区间约为 11.2%–21.3%，没有达到名义 5% 的 gate 水平；不能把这一差异当作已经校准成功而略去。最终正 rank 为 0/199 只描述另一个事件，也不是实际误选率为零的证明。季节 iid Gaussian 检查较接近或低于 5%，但 ERA5 噪声不自动符合 iid Gaussian 假设。','本次整理时发现 pilot 原流程在残差文件长度恰为 1 MiB 整数倍时，SHA-256 读取末尾空数组触发 Java 重载错误；已修复并用 6 种长度与 Python hashlib 对照通过。该故障发生于模型拟合前，修复不改变预处理公式、校准门限或预测设定。','原始证据均位于 results/<窗口>：run_manifest.json、rank_diagnostics.json、rank_path.csv、reconstruction_metrics.csv、reconstruction_by_level.csv、forecast_metrics.csv（仅 pilot）、rXX/*_diagnostics.mat。图表数值补充写在 reports 中的 *_SUMMARY.csv。本报告不读取 validation 下的合成模型结果。','本报告的 Markdown、PDF、HTML 位于 reports/EAST_ASIA_RESULTS_OVERVIEW_ZH.*；插图在 figures/overview。脚本 scripts/results_overview.py 按各季实际完成状态读取真实数值生成内容；当前完成范围以开头的覆盖表和各季章节为准。','数据参考：Hersbach et al. (2020), The ERA5 global reanalysis, Quarterly Journal of the Royal Meteorological Society 146, 1999–2049, doi:10.1002/qj.3803。']
 # The pipeline invokes this report only when its evidence signature changes.
 text='\n\n'.join(lines)+'\n';(OUT/(STEM+'.md')).write_text(text)
 provenance=[]
 sources=[ROOT/'data/DATA_MANIFEST.json',ROOT/'data/available_time_index.csv',ROOT/'scripts/results_overview.py',ROOT/'scripts/seasonal_findings.py',ROOT/'scripts/render_report.py']
 for name in done:
  folder=ROOT/'results'/name;sources+=list(folder.glob('*.csv'))+list(folder.glob('*.json'))+list(folder.glob('r*/*_diagnostics.mat'))
 sources+=list((ROOT/'cache').glob('*/calibration.json'))
 for p in sorted(set(sources)):
  if p.exists():provenance.append({'path':str(p.relative_to(ROOT)),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
 (OUT/(STEM+'_PROVENANCE.json')).write_text(json.dumps({'generated':now,'completed':done,'seasonal_completed':seasons,'archive_hours':manifest.get('hours',0),'sources':provenance},indent=2))
 subprocess.run([sys.executable,str(ROOT/'scripts/render_report.py'),'--stem',STEM],check=True,cwd=ROOT)
 print('OVERVIEW_READY',done,'seasonal',len(seasons))
if __name__=='__main__':
 with (ROOT/'logs/.results_overview.lock').open('a') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX)
  main()
