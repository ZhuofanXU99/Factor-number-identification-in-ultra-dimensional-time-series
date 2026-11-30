#!/usr/bin/env python3
"""ERA5 upper-rank spatial/temporal interpretation from frozen saved fits."""
import os
os.environ['OPENBLAS_NUM_THREADS']='4'
os.environ['OMP_NUM_THREADS']='4'
from pathlib import Path
import json
import numpy as np
import pandas as pd
import h5py
from scipy.io import loadmat
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.backends.backend_pdf import PdfPages
from interpretation_utils import save_figure, match_columns, write_interpretation
ROOT=Path(__file__).resolve().parent
V4=ROOT.parent/'v4_realdata_ERA5'
FIG=ROOT/'reports/figures'; FIG.mkdir(parents=True,exist_ok=True)
TABLE=ROOT/'tables'; TABLE.mkdir(exist_ok=True)
LAT=np.arange(15,55.01,.25); LON=np.arange(70,140.01,.25)
P=np.array([100,125,150,175,200,225,250,300,350,400,450,500])
DIMS=(161,281,12); W=np.broadcast_to(np.cos(np.deg2rad(LAT))[:,None,None],DIMS).reshape(-1,order='F')
BOUNDS=pd.read_csv(ROOT/'bounds/ERA5_combined_bounds.csv')
LAND=json.loads((V4/'data/ne_110m_land.geojson').read_text())
plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False})
sections=[];sources=[];checks=[];components=[];matches=[]

def basis(A):return np.einsum('ir,jr,kr->ijkr',*A).reshape((-1,A[0].shape[1]),order='F')
def read_model(folder,method):
    path=folder/(method+'.mat'); sources.append(path)
    with h5py.File(path) as f:
        scores=f['m/scores'][:].T
        if method=='cpca_ls':
            A=[f[x][:].T for x in f['m/A'][:].ravel()]; C=basis(A)
    if method=='eof':
        p=folder/'eof_basis.mat'
        if not p.exists():p=folder.parent/'eof_basis.mat'
        sources.append(p)
        with h5py.File(p) as f:C=f['V'][:scores.shape[0],:].T
    return C,scores

def land(ax):
    for feature in LAND['features']:
        g=feature['geometry']; polygons=g['coordinates'] if g['type']=='MultiPolygon' else [g['coordinates']]
        for polygon in polygons:
            a=np.asarray(polygon[0]);ax.plot(a[:,0],a[:,1],color='#4d5358',lw=.4)
    ax.set(xlim=(70,140),ylim=(15,55),xlabel='Longitude E',ylabel='Latitude N')

def component_page(name,method,maps,sel,rms):
    fig,axes=plt.subplots(len(sel),3,figsize=(13,2.5*len(sel)),squeeze=False,layout='constrained')
    for row,j in enumerate(sel):
        lim=max(float(np.max(abs(maps[:,:,np.isin(P,[200,500]),j]))),1e-12)
        for k,p in enumerate([200,500]):
            ax=axes[row,k];im=ax.pcolormesh(LON,LAT,maps[:,:,np.where(P==p)[0][0],j],cmap='RdBu_r',vmin=-lim,vmax=lim,shading='auto',rasterized=True)
            land(ax);ax.set_title(f'C{j+1} | {p} hPa');fig.colorbar(im,ax=ax,label='K / factor SD',shrink=.8)
        axes[row,2].plot(rms[:,j],P,'o-',color='#267891');axes[row,2].invert_yaxis();axes[row,2].grid(alpha=.2)
        axes[row,2].set(title=f'C{j+1} | vertical RMS',xlabel='Area-weighted RMS (K / factor SD)',ylabel='Pressure (hPa)')
    fig.suptitle(f'{name} | upper bound r=17 | {method} | original component IDs\nShared 200/500 hPa color limits within a component; different limits across components')
    return fig

def add(heading,paragraphs,figure=None,caption='',links=None):
    sections.append(dict(heading=heading,paragraphs=paragraphs,figure=figure,caption=caption,links=links or []))

fig,axes=plt.subplots(2,2,figsize=(12,6.8),layout='constrained')
for ax,name in zip(axes.flat,['DJF','MAM','JJA','SON']):
    t=pd.read_csv(ROOT/f'bounds/{name}_per_lag_bounds.csv');sources.append(ROOT/f'bounds/{name}_per_lag_bounds.csv')
    ax.fill_between(t.lag,t.L_h,t.U_h,alpha=.22,color='#3f839c',label='Per-lag [Lh, Uh]')
    ax.plot(t.lag,t.L_h,'o-',ms=3,label='Lh');ax.plot(t.lag,t.U_h,'s-',ms=3,label='Uh')
    ax.axhline(16,color='#986023',ls='--',label='L*=16');ax.axhline(17,color='#7c285a',ls=':',label='U*=17')
    ax.set(title=name,xlabel='Lag (hours)',ylabel='Branch-count bound',ylim=(0,19));ax.legend(fontsize=7,ncol=2)
add('图解 1：综合界由哪些 lag 决定',['四季都有 max L_h=16、max U_h=17、min U_h=2；因此综合下界取 max(16,15)=16，上界取 17。图中的跳变反映逐 lag 分支计数变化。','逐分支搜索上限为 rbar=16；路径曾触及该上限，故 [16,17] 是当前搜索设置下的经验界，不能仅因区间窄就声称物理信号数已精确确定。'],save_figure(fig,ROOT,'upper_bound_lag_paths'),'完整 24 阶 lag 的界；水平线为综合界，不是置信区间。')

for name in ['DJF','MAM','JJA','SON']:
    print('INTERPRET',name,flush=True)
    folder=ROOT/f'results/{name}/upper_rank';r0=int(BOUNDS[BOUNDS.dataset==name].iloc[0].loger_rank)
    bgpath=V4/f'results/{name}/background_plot_data.mat';sources.append(bgpath)
    bg=loadmat(bgpath,simplify_cells=True)['background'];time=pd.to_datetime(bg['time_unix'],unit='s',utc=True).tz_localize(None)
    split=np.flatnonzero(np.diff(bg['time_unix'])>3601)+1;segments=np.split(np.arange(len(time)),split)
    recon={}; correlation_panels=[]
    for method in ['cpca_ls','eof']:
        C,F=read_model(folder,method);r,n=F.shape; assert r==17 and C.shape==(np.prod(DIMS),17)
        sd=F.std(axis=1,ddof=1);M=C*sd;maps=M.reshape(DIMS+(r,),order='F')
        rms=np.sqrt(np.sum(np.cos(np.deg2rad(LAT))[:,None,None,None]*maps**2,axis=(0,1))/(np.cos(np.deg2rad(LAT)).sum()*len(LON)))
        norms=np.sqrt(np.sum(W[:,None]*M**2,axis=0)/W.sum());sel=np.argsort(-norms)[:3]
        old,_=read_model(V4/f'results/{name}/r{r0:02d}',method)
        cos,pairs=match_columns(old*np.sqrt(W)[:,None],C*np.sqrt(W)[:,None]);correlation_panels.append((method,cos))
        for a,b,c in pairs:matches.append(dict(season=name,method=method,old_rank=r0,upper_rank=17,old_component=a,new_component=b,signed_weighted_cosine=c,absolute_cosine=abs(c)))
        matchmean=np.mean([abs(c) for _,_,c in pairs])
        overview=[]
        for j in range(r):
            k=int(np.argmax(rms[:,j]));a,b=np.unravel_index(np.argmax(abs(maps[:,:,k,j])),DIMS[:2])
            corr=float(np.corrcoef(maps[:,:,4,j].ravel(),maps[:,:,11,j].ravel())[0,1])
            # Lag 24 pairs never bridge the MAM gap.
            x=np.concatenate([F[j,s[:-24]] for s in segments]);y=np.concatenate([F[j,s[24:]] for s in segments]);acf=float(np.corrcoef(x,y)[0,1])
            row=dict(season=name,method=method,component=j+1,display_order=int(np.where(np.argsort(-norms)==j)[0][0]+1),map_rms_K=float(norms[j]),strongest_pressure_hpa=int(P[k]),strongest_layer_rms_K=float(rms[k,j]),peak_lat=float(LAT[a]),peak_lon=float(LON[b]),corr_200_500=corr,score_acf24=acf,score_sd=float(sd[j]))
            components.append(row)
            if j in sel:overview.append(f'C{j+1} 在 {P[k]} hPa 的面积加权幅度最强（{rms[k,j]:.3f} K/因子标准差），该层绝对峰值位于 {LAT[a]:.2f}°N、{LON[b]:.2f}°E')
        figure=save_figure(component_page(name,method,maps,sel,rms),ROOT,f'{name}_{method}_upper_components')
        atlas=FIG/f'{name}_{method}_upper_all17.pdf'
        with PdfPages(atlas) as pdf:
            for start in range(0,r,3):
                f=component_page(name,method,maps,np.arange(start,min(start+3,r)),rms);pdf.savefig(f);plt.close(f)
        np.savez_compressed(folder/f'{method}_interpretation.npz',component_ids=np.arange(1,r+1),selected_ids=sel+1,vertical_rms=rms,map_rms=norms,standardized_scores=F/sd[:,None],time_unix=bg['time_unix'])
        detail=('CP 的每个分量为纬度、经度、压力向量的外积；200 与 500 hPa 水平形态相关接近 ±1 是这个约束的结果，不能单独视为垂直耦合的证据。' if method=='cpca_ls' else 'EOF 允许三维形态随高度变化；与 CP 相同的 rank 不代表相同参数数量。地图是异常温度载荷，不是平均温度或独立的气象事件。')
        add(f'{name} / {method}：r=17 空间与垂直形态',['；'.join(overview)+'。',detail+f' 与 v4 r={r0} 分量作一对一绝对面积加权余弦匹配，均值为 {matchmean:.4f}；这衡量同一数据下改变 rank 的一致性，不是独立样本稳定性。'],figure,'选择空间图面积加权 RMS 最大的三个分量，保留原始 C 编号；色彩表示该因子增加一个样本标准差对应的温度变化。分量符号可整体翻转；CP 分量非正交，幅度平方不能直接相加作为解释率。',[(f'{name} {method} 全部 17 个分量图册',f'figures/{atlas.name}')])
        fig,axes=plt.subplots(3,len(segments),figsize=(13,5.7),squeeze=False,layout='constrained',sharey='row',gridspec_kw={'width_ratios':[len(s) for s in segments]})
        for row,j in enumerate(sel):
            for ax,s in zip(axes[row],segments):
                ax.plot(time[s],F[j,s]/sd[j],lw=.6,color='#267891');ax.set_ylabel(f'C{j+1} (SD)');ax.grid(alpha=.2)
                ax.xaxis.set_major_locator(mdates.AutoDateLocator(minticks=3,maxticks=5));ax.xaxis.set_major_formatter(mdates.DateFormatter('%Y-%m-%d'))
                ax.tick_params(axis='x',labelsize=7)
        fig.suptitle(f'{name} | {method} | r=17 | factor time courses (sample SD)\nSeparate panels for discontinuous segments; time is actual UTC')
        acfs=[x['score_acf24'] for x in components if x['season']==name and x['method']==method and x['component'] in sel+1]
        add(f'{name} / {method}：对应时间系数',[f'展示与上一页相同分量的系数，逐分量按样本标准差缩放。三个分量的 24 小时滞后相关范围为 {min(acfs):.3f}–{max(acfs):.3f}（只使用连续段内的配对）。这种持续性不等于 24 小时周期；原来的 24/12 小时确定性背景已被移除。','MAM 的 2025 年 4–5 月与 2026 年 3 月分成两个横轴，不跨缺口连线。其它三季为连续时间段。相同编号不代表跨季同一模态。'],save_figure(fig,ROOT,f'{name}_{method}_upper_time'),'横轴为真实日期，纵轴为标准化因子系数；幅度由前一页的 K/SD 地图确定。')
        # Frozen mid-window snapshot: selected independently of error.
        t=n//2;recon[method]=(C@F[:,t]).reshape(DIMS,order='F')
        # Unweighted LS energy identity reproduces the stored reconstruction R2.
        with h5py.File(V4/f'results/{name}/prepared.mat') as h:
            sst=float(h['bg/energy'][:].sum())
        explained=float(np.sum((C.T@C)*(F@F.T)))
        target=float(pd.read_csv(folder/'reconstruction_metrics.csv').query('algorithm == @method').iloc[0].R2)
        error=abs(explained/sst-target);assert error<1e-8,(name,method,error)
        checks.append(dict(season=name,method=method,check='saved LS/EOF energy reproduces R2',absolute_error=error))
    fig,axes=plt.subplots(1,2,figsize=(12,4.3),layout='constrained')
    for ax,(method,cos) in zip(axes,correlation_panels):
        im=ax.imshow(abs(cos),vmin=0,vmax=1,aspect='auto',cmap='viridis',extent=(.5,17.5,r0+.5,.5));ax.set(title=method,xlabel='Upper-rank component (r=17)',ylabel=f'v4 component (r={r0})');fig.colorbar(im,ax=ax,label='Absolute weighted cosine')
    add(f'{name}：与 v4 较低 rank 的空间对应',['热图比较相同季节、相同方法的完整空间载荷。匹配使用绝对余弦处理整体符号不定性，并以一对一分配避免重复匹配。EOF 若呈接近 1 的对应，是同一残差数据的前导特征向量被保留的预期现象。','不同方法和不同季节的 C 编号不应直接对应；额外分量是否是独立物理过程，需要外部变量或时段验证，本图不作这种推断。'],save_figure(fig,ROOT,f'{name}_upper_vs_loger'),'同数据、跨 rank 描述性一致性；完整匹配 CSV 保留原始分量编号。')
    with h5py.File(V4/f'results/{name}/prepared.mat') as h:
        starts=h['D/starts'][:].ravel().astype(int)-1;counts=h['D/counts'][:].ravel().astype(int)
    y=np.empty(np.prod(DIMS))
    for b,(start,count) in enumerate(zip(starts,counts),1):
        path=V4/f'results/{name}/residual_blocks/block_{b:05d}.bin'
        block=np.memmap(path,dtype='<f8',mode='r',shape=(count,n),order='F');y[start:start+count]=block[:,t]
    sample_error=float(np.max(abs(y[np.asarray(bg['sample_rows'],int)-1]-bg['sample_residual'][:,t])))
    assert sample_error<1e-8;checks.append(dict(season=name,check='snapshot matches v4 stored sample rows',absolute_error=sample_error))
    truth=y.reshape(DIMS,order='F');panels=[('Observed anomaly',truth),('cPCA+LS',recon['cpca_ls']),('EOF',recon['eof']),('cPCA+LS minus obs',recon['cpca_ls']-truth),('EOF minus obs',recon['eof']-truth)]
    fig,axes=plt.subplots(2,5,figsize=(15,6.1),layout='constrained')
    for row,p in enumerate([200,500]):
        k=int(np.where(P==p)[0][0]);lim=max(np.max(abs(v[:,:,k])) for _,v in panels)
        for ax,(label,v) in zip(axes[row],panels):
            im=ax.pcolormesh(LON,LAT,v[:,:,k],shading='auto',cmap='RdBu_r',vmin=-lim,vmax=lim,rasterized=True);land(ax);ax.set_title(f'{label}\n{p} hPa',fontsize=8)
        fig.colorbar(im,ax=axes[row].tolist(),label='K (one shared scale per row)',shrink=.85)
    fig.suptitle(f'{name} | fixed midpoint {time[t]} UTC | residual field after background removal')
    add(f'{name}：真实异常、上界 rank 重建及误差地图',[f'按规则选取窗口第 {t+1}/{n} 帧（{time[t]} UTC），没有根据拟合优劣挑选时刻。左侧为真实去背景温度异常，中间为 r=17 的重建，右侧为重建减观测。每一行所有面板共用色标。','空间分量图回答“字典表示什么形态”，本图回答“这些分量叠加后重建了什么”。单帧误差图不能替代季节整体 R²；它用于定位当时遗漏的区域结构。'],save_figure(fig,ROOT,f'{name}_upper_reconstruction'),'红色误差表示偏暖，蓝色表示偏冷；显示 200、500 hPa，不含确定性背景，也不是预测。')

pd.DataFrame(components).to_csv(TABLE/'upper_component_interpretation.csv',index=False)
pd.DataFrame(matches).to_csv(TABLE/'upper_vs_loger_matching.csv',index=False)
add('解释范围与可复现图像',['全部新图均由 v5 的 r=17 模型文件及其对应 v4 残差输入计算；没有将旧 rank 的空间图标为新结果。ERA5 的上界超过压力 mode 的 12 维，所以没有可供解释的 r=17 HOPE 载荷。','正文给出幅度最大的分量和所有季节的对应时间图；每个方法的全 17 分量 PDF 图册覆盖未在正文展示的分量。组件 RMS、最强压力层、峰值经纬度、24h 相关、跨 rank 匹配写入 CSV；文件哈希和数值核对写入 interpretation.json。'],links=[('全部组件诊断','../tables/upper_component_interpretation.csv'),('跨 rank 空间匹配','../tables/upper_vs_loger_matching.csv'),('图像来源及核验','interpretation.json')])
write_interpretation(ROOT,sections,sources,checks)
print('DONE',len(sections),'sections',len(components),'components',flush=True)
