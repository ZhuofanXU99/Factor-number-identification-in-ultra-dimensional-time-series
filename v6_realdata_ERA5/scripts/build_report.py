"""Build the Chinese Markdown/PDF report and standalone publication figures."""
from pathlib import Path
import json, math, html, re, sys
import numpy as np
import pandas as pd
from scipy.io import loadmat
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.colors import TwoSlopeNorm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import mm
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, PageBreak, Image, KeepTogether

ROOT=Path(__file__).resolve().parents[1];V4=ROOT.parent/'v4_realdata_ERA5';V5=ROOT.parent/'v5_realdata_ERA5'
OUT=ROOT/'reports';FIG=ROOT/'figures';OUT.mkdir(exist_ok=True);FIG.mkdir(exist_ok=True)
SEASONS=['DJF','MAM','JJA','SON'];ZH={'DJF':'冬季 DJF','MAM':'春季 MAM','JJA':'夏季 JJA','SON':'秋季 SON'}
COLORS=['#52616b','#e09f3e','#2c897f','#b44e62']
FONT='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc'
plt.rcParams.update({'font.family':FontProperties(fname=FONT).get_name(),'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'normal','axes.unicode_minus':False,'pdf.fonttype':42,'savefig.facecolor':'white'})

def fmt(x,d=4):
    if isinstance(x,(str,Path)):return str(x)
    if isinstance(x,(int,np.integer)):return str(x)
    if isinstance(x,(bool,np.bool_)):return '是' if x else '否'
    return f'{float(x):.{d}f}' if np.isfinite(x) else '—'

def savefig(fig,name):
    fig.savefig(FIG/f'{name}.png',dpi=180,bbox_inches='tight')
    fig.savefig(FIG/f'{name}.pdf',bbox_inches='tight')
    plt.close(fig)

def select(r,s,method='er3',cap=16,alpha=.05,m=99999):
    z=r[(r.season==s)&(r.method==method)&(r.rbar==cap)&np.isclose(r.alpha,alpha)]
    if method!='loger':z=z[z.m==m]
    assert len(z)==1
    return z.iloc[0]

def prepare_tables(r,metrics):
    rows=[];rankrows=[];hoperows=[]
    for s in SEASONS:
        log=select(r,s,'loger');main=select(r,s);wide=select(r,s,cap=128)
        rankrows.append(dict(season=s,Log_ER=int(log['rank']),ER3_main=int(main['rank']),main_status=main.plus_status_stop,ER3_expanded=int(wide['rank']),expanded_plus=int(wide.r_plus_stop),expanded_minus=int(wide.r_minus_stop),stop_lag=int(wide.stop_lag),status=wide.status))
        for label,rank in [('Log-ER',int(log['rank'])),('ER3 cap16',int(main['rank'])),('v5 rank17',17),('ER3 cap128',int(wide['rank']))]:
            for alg in ['cpca_ls','eof']:
                q=metrics[(metrics.season==s)&(metrics['rank']==rank)&(metrics.algorithm==alg)].iloc[0]
                base=metrics[(metrics.season==s)&(metrics['rank']==log['rank'])&(metrics.algorithm==alg)].iloc[0]
                rows.append(dict(season=s,selector=label,algorithm=alg,rank=rank,R2=q.R2,weighted_R2=q.weighted_R2,RMSE_K=q.RMSE_K,weighted_RMSE_K=q.weighted_RMSE_K,delta_weighted_R2_pp=100*(q.weighted_R2-base.weighted_R2),weighted_RMSE_reduction_pct=100*(1-q.weighted_RMSE_K/base.weighted_RMSE_K)))
        old=pd.read_csv(V4/f'results/{s}/reconstruction_metrics.csv');old=old[(old.algorithm=='hope')&(old.rank_source=='Log-ER')].iloc[0]
        hoperows.append(dict(season=s,selector='Log-ER',rank=int(log['rank']),status=old.status,R2=old.R2,weighted_R2=old.weighted_R2,score_role=old.score_role,reason='frozen baseline'))
        for label,rank in [('ER3 cap16',int(main['rank'])),('v5 rank17',17),('ER3 cap128',int(wide['rank']))]:
            assert rank>12
            hoperows.append(dict(season=s,selector=label,rank=rank,status='INCOMPATIBLE_RANK',R2=np.nan,weighted_R2=np.nan,score_role='unavailable',reason='Original full-column-rank HOPE; pressure dimension 12'))
    comp=pd.DataFrame(rows);summary=pd.DataFrame(rankrows)
    comp.to_csv(ROOT/'tables/reconstruction_comparison.csv',index=False);summary.to_csv(ROOT/'tables/rank_comparison.csv',index=False)
    pd.DataFrame(hoperows).to_csv(ROOT/'tables/hope_status_comparison.csv',index=False)
    return summary,comp

def figures(r,paths,comp):
    fig,axs=plt.subplots(1,2,figsize=(12,4.3),layout='constrained')
    x=np.arange(4);w=.24
    for i,(method,cap,label,col) in enumerate([('loger',16,'Log-ER（上限16）',COLORS[0]),('er3',16,'ER3（上限16，截断）',COLORS[1]),('er3',128,'ER3（上限128）',COLORS[2])]):
        vals=[int(select(r,s,method,cap)['rank']) for s in SEASONS]
        b=axs[0].bar(x+(i-1)*w,vals,w,label=label,color=col)
        axs[0].bar_label(b,padding=3)
    axs[0].set(xticks=x,xticklabels=SEASONS,ylabel='最终 rank',ylim=(0,49),title='同一季节数据：ER3 选择更多方向')
    axs[0].legend(fontsize=8,loc='upper left')
    for i,s in enumerate(SEASONS):
        sub=r[(r.season==s)&(r.method=='er3')&(r.m==99999)&np.isclose(r.alpha,.05)].sort_values('rbar')
        axs[1].plot(sub.rbar,sub['rank'],'o-',color=plt.cm.tab10(i),label=ZH[s])
    axs[1].plot([8,16,32,64,128],[8,16,32,64,128],':',color='gray',alpha=.6,label='rank = 搜索上限')
    axs[1].set(xscale='log',xticks=[8,16,32,64,128],xticklabels=[8,16,32,64,128],ylim=(0,70),xlabel='搜索上限 rbar',ylabel='ER3 最终 rank',title='64 与 128 的终端 rank 一致')
    axs[1].legend(fontsize=8);savefig(fig,'01_rank_comparison')

    fig,axs=plt.subplots(2,2,figsize=(12,8),sharex=True,sharey=True,layout='constrained')
    for ax,s in zip(axs.flat,SEASONS):
        for method,cap,color,label in [('loger',16,COLORS[0],'Log-ER /16'),('er3',16,COLORS[1],'ER3 /16'),('er3',128,COLORS[2],'ER3 /128')]:
            q=paths[(paths.season==s)&(paths.method==method)&(paths.rbar==cap)&np.isclose(paths.alpha,.05)]
            if method=='er3':q=q[q.m==99999]
            ax.plot(q.lag,q.rPlus,'-',color=color,label=label+' +',lw=1.7)
            ax.plot(q.lag,q.rMinus,'--',color=color,label=label+' −',lw=1.3)
        ax.axvline(24,color='#963c43',alpha=.35,lw=1)
        ax.set(title=ZH[s],xlabel='lag（小时）',ylabel='分支计数',xticks=[1,6,12,18,24]);ax.grid(alpha=.15)
    axs[0,0].legend(ncol=2,fontsize=8);savefig(fig,'02_lag_paths')

    fig,axs=plt.subplots(2,2,figsize=(12,7.8),layout='constrained')
    for ax,s in zip(axs.flat,SEASONS):
        sp=loadmat(ROOT/f'results/{s}/spectra.mat',simplify_cells=True)['sp'];q=select(r,s,cap=128)
        for edge,col,label,rank in [('upper',COLORS[2],'正侧',q.r_plus_stop),('lowerMagnitude',COLORS[3],'负侧',q.r_minus_stop)]:
            xx=sp[edge][23];theta=xx[1:]/xx[:-1];k=np.arange(65)
            plateau=np.array([min(theta[j:j+3]) for j in k]);ax.plot(k,plateau,color=col,lw=1.2,label=label+'：3个比值的最小值')
            ax.plot(int(rank),plateau[int(rank)],'o',color=col,ms=6);ax.annotate(f'k={int(rank)}',(int(rank),plateau[int(rank)]),xytext=(5,-22 if edge=='upper' else 9),textcoords='offset points',color=col,fontsize=9)
        ax.axhline(q.xi,color='black',ls='--',lw=1,label=f'阈值 ξ={q.xi:.5f}')
        ax.axvline(16,color=COLORS[1],ls=':',lw=1.4,label='主实验上限16')
        ax.set(title=ZH[s]+'：lag 24',xlabel='候选 rank k',ylabel='min(θ[k+1], θ[k+2], θ[k+3])',ylim=(.65,1.007),xlim=(0,64));ax.legend(fontsize=7,loc='lower right')
    savefig(fig,'03_er3_plateau')

    fig,axs=plt.subplots(1,2,figsize=(12,4.6),layout='constrained')
    selectors=['Log-ER','ER3 cap16','v5 rank17','ER3 cap128'];labels=['Log-ER','ER3 上限16','v5 r=17','ER3 上限128'];selection_colors=[COLORS[0],COLORS[1],COLORS[3],COLORS[2]]
    for ax,alg in zip(axs,['cpca_ls','eof']):
        for i,(sel,label,col) in enumerate(zip(selectors,labels,selection_colors)):
            vals=[comp[(comp.season==s)&(comp.algorithm==alg)&(comp.selector==sel)].iloc[0].weighted_R2 for s in SEASONS]
            b=ax.bar(x+(i-1.5)*.19,vals,.19,label=label,color=col);ax.bar_label(b,fmt='%.2f',fontsize=7,padding=3,rotation=90)
        ax.set(xticks=x,xticklabels=SEASONS,ylim=(0,1.1),ylabel='纬度加权 R²',title='cPCA + 联合 LS' if alg=='cpca_ls' else 'EOF');ax.legend(fontsize=8,loc='upper center',ncol=2)
    savefig(fig,'04_reconstruction')

    lev=pd.read_csv(ROOT/'tables/reconstruction_by_level.csv')
    fig,axs=plt.subplots(2,4,figsize=(13,7.5),sharey=True,layout='constrained')
    for j,s in enumerate(SEASONS):
        for i,alg in enumerate(['cpca_ls','eof']):
            ax=axs[i,j]
            for sel,label,col in zip(selectors,labels,selection_colors):
                rr=int(comp[(comp.season==s)&(comp.algorithm==alg)&(comp.selector==sel)].iloc[0]['rank'])
                q=lev[(lev.season==s)&(lev.algorithm==alg)&(lev['rank']==rr)].sort_values('pressure_hpa')
                ax.plot(q.weighted_R2,q.pressure_hpa,'o-',color=col,ms=3,lw=1.3,label=label)
            ax.set(title=f'{ZH[s]} / '+('cPCA+LS' if i==0 else 'EOF'),xlabel='加权 R²',xlim=(0,1));ax.grid(alpha=.15)
            if j==0:ax.set_ylabel('气压（hPa）')
    axs[0,0].invert_yaxis();axs[1,0].legend(fontsize=7,loc='lower left');savefig(fig,'05_pressure_levels')

    land=json.loads((V4/'data/ne_110m_land.geojson').read_text())
    def coast(ax):
        for feat in land['features']:
            geom=feat['geometry'];polys=geom['coordinates'] if geom['type']=='MultiPolygon' else [geom['coordinates']]
            for poly in polys:
                for ring in poly:
                    xy=np.array(ring);ax.plot(xy[:,0],xy[:,1],color='#344854',lw=.35,alpha=.75)
        ax.set(xlim=(70,140),ylim=(15,55),xticks=[70,100,130],yticks=[20,35,50]);ax.set_aspect(1/np.cos(np.deg2rad(35)))
    spatial=[]
    for alg in ['cpca_ls','eof']:
        maps={};gridmeta={}
        for s in SEASONS:
            data=[]
            for rr in [int(select(r,s,'loger')['rank']),int(select(r,s,cap=128)['rank'])]:
                z=loadmat(ROOT/f'results/{s}/r{rr:03d}/{alg}_diagnostics.mat',simplify_cells=True)
                se=z['sse'].reshape((161,281,12),order='F');en=z['energy'].reshape((161,281,12),order='F')
                data.append(1-se.sum(axis=2)/en.sum(axis=2))
            maps[s]=data+[data[1]-data[0]];gridmeta[s]=z
        rmin=min(-.1,np.floor(min(a.min() for data in maps.values() for a in data[:2])*10)/10)
        dlim=max(.1,np.ceil(max(np.abs(data[2]).max() for data in maps.values())*10)/10)
        fig,axs=plt.subplots(4,3,figsize=(12,10.5),layout='constrained')
        for i,s in enumerate(SEASONS):
            lr=int(select(r,s,'loger')['rank']);wr=int(select(r,s,cap=128)['rank'])
            data=maps[s];z=gridmeta[s];delta=data[2]
            spatial.append(dict(season=s,algorithm=alg,median_local_gain=float(np.median(delta)),minimum_local_gain=float(np.min(delta)),fraction_grid_improved=float(np.mean(delta>0)),minimum_local_R2_baseline=float(data[0].min()),minimum_local_R2_ER3=float(data[1].min())))
            for j,arr in enumerate(data):
                ax=axs[i,j];norm=TwoSlopeNorm(vmin=rmin if j<2 else -dlim,vcenter=0,vmax=1 if j<2 else dlim)
                im=ax.pcolormesh(z['longitude'],z['latitude'],arr,shading='auto',cmap='RdBu',norm=norm,rasterized=True)
                coast(ax);ax.set_title(f'{s} · '+([f'Log-ER r={lr}',f'ER3 扩展 r={wr}','ΔR²（ER3 − Log-ER）'][j]),fontsize=10)
                if i==3:ax.set_xlabel('经度 °E')
                if j==0:ax.set_ylabel('纬度 °N')
                fig.colorbar(im,ax=ax,fraction=.027,pad=.015)
        savefig(fig,'06_spatial_cpca' if alg=='cpca_ls' else '07_spatial_eof')
    pd.DataFrame(spatial).to_csv(ROOT/'tables/spatial_gain_summary.csv',index=False)

    fig,axs=plt.subplots(1,2,figsize=(12,4.5),layout='constrained')
    for ax,method,label in zip(axs,['loger','er3'],['Log-ER','ER3']):
        matrix=[]
        for s in SEASONS:matrix.append([int(select(r,s,method,cap)['rank']) for cap in [8,16,32,64,128]])
        im=ax.imshow(matrix,cmap='YlGnBu',vmin=0,vmax=45,aspect='auto')
        for i in range(4):
            for j in range(5):ax.text(j,i,str(matrix[i][j]),ha='center',va='center',color='white' if matrix[i][j]>27 else '#162c36')
        ax.set(xticks=np.arange(5),xticklabels=[8,16,32,64,128],yticks=np.arange(4),yticklabels=SEASONS,xlabel='搜索上限 rbar',title=label+' 最终 rank（α=0.05）')
    fig.colorbar(im,ax=list(axs),label='rank',shrink=.85);savefig(fig,'08_cap_sensitivity')

class Report:
    def __init__(self):
        pdfmetrics.registerFont(TTFont('CJK','/usr/share/fonts/truetype/droid/DroidSansFallbackFull.ttf'))
        pdfmetrics.registerFont(TTFont('Latin','/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'))
        self.styles={
            'title':ParagraphStyle('title',fontName='CJK',fontSize=19,leading=27,textColor=colors.HexColor('#16394a'),spaceAfter=13),
            'h':ParagraphStyle('h',fontName='CJK',fontSize=13,leading=20,textColor=colors.HexColor('#236d73'),spaceBefore=6,spaceAfter=9),
            'body':ParagraphStyle('body',fontName='CJK',fontSize=9,leading=15,spaceAfter=8,wordWrap='CJK'),
            'small':ParagraphStyle('small',fontName='CJK',fontSize=7.2,leading=10.6,wordWrap='CJK'),
            'caption':ParagraphStyle('caption',fontName='CJK',fontSize=8,leading=13,spaceAfter=9,textColor=colors.HexColor('#4b5961'),wordWrap='CJK')}
        self.story=[];self.md=[]
    def markup(self,t):
        # Droid fallback contains Chinese glyphs only; explicitly embed a
        # Latin/Greek/math font to avoid blank English, numbers and equations.
        from itertools import groupby
        cmap=pdfmetrics.getFont('CJK').face.charToGlyph
        chunks=[]
        for font,chars in groupby(str(t),key=lambda c:'CJK' if ord(c) in cmap else 'Latin'):
            txt=html.escape(''.join(chars)).replace('\n','<br/>')
            chunks.append(f'<font name="{font}">{txt}</font>')
        return ''.join(chunks)
    def title(self,t):self.md.append('# '+t+'\n');self.story.append(Paragraph(self.markup(t),self.styles['title']))
    def h(self,t):self.md.append('## '+t+'\n');self.story.append(Paragraph(self.markup(t),self.styles['h']))
    def p(self,t):self.md.append(t+'\n');self.story.append(Paragraph(self.markup(t),self.styles['body']))
    def table(self,head,rows,widths=None):
        vals=[[str(v) for v in row] for row in [head]+rows]
        mdvals=[[v.replace('\n','<br>').replace('|',' / ') for v in row] for row in vals]
        self.md.append('| '+' | '.join(mdvals[0])+' |\n| '+' | '.join(['---']*len(head))+' |\n'+'\n'.join('| '+' | '.join(row)+' |' for row in mdvals[1:])+'\n')
        width=180*mm
        widths=[width/len(head)]*len(head) if widths is None else [width*x/sum(widths) for x in widths]
        data=[[Paragraph(self.markup(v),self.styles['small']) for v in row] for row in vals]
        t=Table(data,colWidths=widths,repeatRows=1,hAlign='LEFT');t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#dcebed')),('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.white,colors.HexColor('#f5f8fa')]),('LINEBELOW',(0,0),(-1,0),.6,colors.HexColor('#8da8ad')),('VALIGN',(0,0),(-1,-1),'TOP'),('TOPPADDING',(0,0),(-1,-1),5),('BOTTOMPADDING',(0,0),(-1,-1),5),('LEFTPADDING',(0,0),(-1,-1),5),('RIGHTPADDING',(0,0),(-1,-1),5)]));self.story.extend([t,Spacer(1,4*mm)])
    def fig(self,name,caption,maxh=195):
        from PIL import Image as PI
        p=FIG/f'{name}.png';w,h=PI.open(p).size;scale=min(180*mm/w,maxh*mm/h)
        self.md.append(f'![{caption}](../figures/{name}.png)\n\n{caption}\n')
        self.story.extend([Image(str(p),width=w*scale,height=h*scale),Spacer(1,3*mm),Paragraph(self.markup(caption),self.styles['caption'])])
    def page(self):self.story.append(PageBreak())
    def write(self):
        name='ERA5_ER3_vs_LogER_四季东亚对比报告'
        (OUT/f'{name}.md').write_text('\n'.join(self.md),encoding='utf8')
        def foot(canvas,doc):
            canvas.setFont('Latin',7);canvas.setFillColor(colors.HexColor('#61727a'));canvas.drawString(15*mm,10*mm,'ERA5 East Asia | ER3 vs Log-ER | v6_realdata_ERA5');canvas.drawRightString(195*mm,10*mm,str(doc.page))
        doc=SimpleDocTemplate(str(OUT/f'{name}.pdf'),pagesize=A4,leftMargin=15*mm,rightMargin=15*mm,topMargin=14*mm,bottomMargin=17*mm,title='ERA5 ER3 vs Log-ER 四季东亚对比报告',author='ERA5 experiment pipeline')
        doc.build(self.story,onFirstPage=foot,onLaterPages=foot)
        print(OUT/f'{name}.pdf');print(OUT/f'{name}.md')

def report(r,paths,summary,comp):
    doc=Report();doc.title('ERA5 四季东亚：ER3 与 Log-ER 对比')
    doc.p('实验日期：2026-10-31。数据、预处理和季节划分沿用 v4/v5；新增实验与全部输出保存在 v6_realdata_ERA5。报告中的数字来自已执行的 MATLAB 实验及独立 Python 核验。')
    if (ROOT/'loger_full_search/independent_validation.json').exists():
        doc.p('后续完整谱更新：取消人为小上限后，Log-ER四季rank变为1005、1008、1028、1005；ER3全正谱结果仍为38、37、38、41。本报告的重建对照仅针对Log-ER上限16；上限128内稳定不能推广到完整谱。请结合 loger_full_search/LogER_取消人为上限_完整谱补充报告.pdf 阅读，约1000的全谱结果也不能直接解释为真实rank。')
    doc.h('1. 先看结论')
    doc.p('ER3 明显缓解了 Log-ER 选择很少方向、样本内重建不足的现象，但目前不能据此宣称真实 rank 的低估已被解决。原搜索上限 16 会把 ER3 四季全部截断；扩大搜索后才得到稳定的终端估计 38、37、38、41。')
    doc.table(['季节','Log-ER\n上限16','ER3\n上限16','ER3\n上限128','扩展正/负侧','停止规则'],[[ZH[x.season],str(x.Log_ER),str(x.ER3_main)+'*',str(x.ER3_expanded),f'{x.expanded_plus}/{x.expanded_minus}','lag 24\nterminal'] for _,x in summary.iterrows()],[1.5,1,1,1,1.2,1.4])
    doc.p('* 主实验四季均为 no_plateau_cap：在候选 k=0…16 内没有连续三个比值通过阈值。返回 16 是算法上限回退，不是已确认 rank=16。扩展搜索的两侧均找到平台，但正负计数不一致，仍按 lag 24 终端 max 规则聚合。')
    gain=comp[comp.selector=='ER3 cap128'];cp=gain[gain.algorithm=='cpca_ls'];eo=gain[gain.algorithm=='eof']
    doc.p(f'扩展 ER3 的 cPCA+LS 加权 R² 提高 {cp.delta_weighted_R2_pp.min():.1f}–{cp.delta_weighted_R2_pp.max():.1f} 个百分点，EOF 提高 {eo.delta_weighted_R2_pp.min():.1f}–{eo.delta_weighted_R2_pp.max():.1f} 个百分点。提升说明增加方向能保留更多季节残差信息；嵌套模型增加维数本来就会降低样本内平方误差，因此这不是 rank 正确性的独立证据。')
    doc.p('建议同时保留两个结果层次：上限16作为与历史设置一致的主对照；上限128作为解除截断后的补充分析。实际采用更高 rank 前，下一步应在独立时间窗口重新选择 rank 并做表示迁移/留出评估。')
    doc.page();doc.h('2. 数据与公平比较设置')
    doc.p('分析变量为 ERA5 气压层温度。区域为 15–55°N、70–140°E，0.25° 网格，161×281×12=542,892 个空间-气压单元；气压层为 100、125、150、175、200、225、250、300、350、400、450、500 hPa。')
    doc.table(['季节','小时数据时间范围（UTC）','N','有效 T'],[['DJF','2025-12-01 至 2026-02-28',2160,2136],['MAM','2025-04-01 至 05-31；2026-03-01 至 03-31',2208,2160],['JJA','2025-06-01 至 08-31',2208,2184],['SON','2025-09-01 至 11-30',2184,2160]],[1,4,1,1])
    doc.p('MAM 沿用旧实验的非连续、跨年春季窗口；两个连续片段分别扣除 24 小时锚点，不跨空档配对，不能把整段春季视作连续时间序列。2026 年 4 月留出数据未参与本次实验。')
    doc.p('逐空间单元移除同一套背景：截距、真实 UTC 时间线性项、24 小时及 12 小时的正弦/余弦，共6列。沿用同一份残差、时间 Gram、投影噪声均值修正和方差归一化，计算全部 lag 1–24 的双侧谱。使用分段感知的 eastasia.spectra，而非把季节数据直接塞进仿真专用的 er_estimator 连续时间封装。')
    doc.table(['项目','主实验','敏感性 / 补充'],[['估计器','原 Log-ER 与 v6 ER3','同一份谱重放'],['搜索上限','16（旧东亚设置）','8、16、32、64、128'],['α','0.05','ER3: 0.005、0.001'],['双侧配对','相同计数且最大绝对谱差 ≤0.1','沿用原规则'],['终端聚合','24个 lag 无配对则 max(r+,r−)','保留 terminal 状态'],['重建','Log-ER、ER3/16、旧 v5 r=17','ER3/128：补充扩展搜索'],['评分','残差样本内 R²、纬度加权 R²/RMSE','各气压层与空间图']],[1.1,2.5,2.5])
    doc.p('旧 v5 的 r=17 来源是 Log-ER 逐 lag 计数推导的综合 U*，并非真实 rank。它在本报告中作为历史固定秩重建参照。ER3 扩展重建的追加原因与时间记录在 protocol_supplement.json：由搜索截断触发，未用重建分数挑选阈值或 rank。')
    doc.page();doc.h('3. ER3 定义与按实际 T 重新校准')
    doc.p('每侧先将正的谱边缘幅度 x₁≥x₂≥… 排序，计算 θⱼ=xⱼ₊₁/xⱼ。ER3 从 k=0 开始，寻找第一个使 θₖ₊₁、θₖ₊₂、θₖ₊₃ 全部严格大于 ξ 的 k；没有平台则返回 rbar 并标记 no_plateau_cap。每侧需要 rbar+4 个值。本次统一缓存每侧132个值，可覆盖最大上限128。')
    doc.p('ξ 采用 v6_rankestimator 中 GOE 第一谱比值 η=λ₂/λ₁ 的下尾分位数。对 T=2136、2160、2184 各生成99,999次独立精确 β=1 三对角 GOE；使用排序后第 ceil(mα) 个值，不插值。MAM 和 SON 的有效 T 相同，共用同一阈值池。种子基数为1160000000；批次 b 的种子为 seedbase+1000T+b。')
    cal=pd.read_csv(ROOT/'tables/calibration_summary.csv').query('m==99999')
    doc.table(['T','α','顺序统计量','ξ','ξ 的95% MC区间'],[[int(x['T']),fmt(x.alpha,3),int(x.order_index),fmt(x.xi,6),f'[{x.ci95_low:.6f}, {x.ci95_high:.6f}]'] for _,x in cal.iterrows()],[1,1,1.3,1.5,2.4])
    doc.p('MC 区间是基于二项分布顺序统计量的校准分位数不确定性区间，不是 rank 的置信区间。另复用前500次作为历史批量对照，所有 α 共用同一池。完整明细见 tables/calibration_summary.csv。')
    doc.p('Log-ER 保留旧实验按实际分段和背景投影校准的 α=0.05 阈值，B=499：DJF 0.01388421、MAM 0.01358969、JJA 0.01393348、SON 0.01398326。本次没有把 ER3 的 ξ 当作 Log-ER 的 ridge，也没有对 Log-ER 使用未经重校准的其他 α。')
    doc.p('此校准忠实迁移 v6 的 ER3 定义，但 GOE 理想噪声不能自动涵盖 ERA5 的强时空相关、剩余背景与模型偏离。α=0.05 不应解释为本实数据全流程严格5%的误报率；本次没有新增适配 ERA5 有色噪声的零假设校准。')
    doc.page();doc.h('4. Rank 与搜索上限')
    doc.fig('01_rank_comparison','图1。主对照使用相同上限16；扩展 ER3 为补充分析。所有结果使用 α=0.05、m=99,999。右图虚线表示上限截断位置。',maxh=100)
    doc.fig('08_cap_sensitivity','图2。Log-ER 在上限16及以上最终 rank 保持12/2/2/4；ER3 从截断状态转为38/37/38/41。上限64与128的最终结果一致，但这不保证所有中间 lag 的分支路径已完全一致。',maxh=100)
    doc.page();doc.h('5. 逐 lag 路径与终端规则')
    doc.fig('02_lag_paths','图3。实线表示正侧，虚线表示负侧。完整保留24个 lag，包括所有状态。四季未通过双侧配对，最终数值来自 lag 24 两侧最大值；不能只报告一个 rank 而省略 terminal 状态。',maxh=177)
    doc.p('在小 lag，强正向时间持续性让正侧和负侧谱高度不对称；随着 lag 变化，负侧分支数明显改变。ER3 在每侧找平台，解决的是每侧谱计数规则，无法自动保证双侧配对或消除 lag 终端选择的影响。')
    doc.page();doc.h('6. 为什么 ER3 的 rank 更高')
    doc.fig('03_er3_plateau','图4。绘制各候选 k 后连续三个原始相邻比值的最小值；首次严格越过 ξ 才确认平台。橙色虚线为原上限16，圆点为扩展搜索在 lag 24 找到的两侧平台。纵轴从0.65开始以突出接近平台的区间，低于0.65的比值未显示。',maxh=180)
    doc.p('Log-ER 使用 log(max(1,x/2)) 加 ridge 后的最小相邻比值定位，容易优先锁定少数占优势方向。ER3 要求连续三个原始比值接近噪声边缘平台，本数据在16以内尚不满足，直到约31–41个方向后才在终端 lag 找到平台。这解释了数值差异，但不能直接把这些平台位置解释为独立气象因子的真实数量。')
    doc.p('额外诊断：终端平台起点的谱幅度约为22.27–22.56，明显不同于理想归一化GOE的边缘尺度约2。比值虽然对整体缩放不敏感，但“连续比值平台”本身不能证明这里已进入符合GOE假设的噪声区；相关性、有效维数及时间伴随矩阵结构都可能影响解释。')
    doc.page();doc.h('7. 同样本重建：全部主要数值')
    rows=[]
    for s in SEASONS:
        for label in ['Log-ER','ER3 cap16','v5 rank17','ER3 cap128']:
            cp=comp[(comp.season==s)&(comp.selector==label)&(comp.algorithm=='cpca_ls')].iloc[0];eo=comp[(comp.season==s)&(comp.selector==label)&(comp.algorithm=='eof')].iloc[0]
            rows.append([s,label,int(cp['rank']),fmt(cp.R2),fmt(cp.weighted_R2),fmt(eo.R2),fmt(eo.weighted_R2)])
    doc.table(['季节','rank 来源','rank','CP R²','CP 加权R²','EOF R²','EOF 加权R²'],rows,[.8,1.6,.6,1,1.2,1,1.2])
    doc.p('cPCA 方向由原分段感知 lag-1 矩阵估计，因子系数用联合最小二乘；不是 CP-ALS。EOF 使用不加权基底，只在评分时加纬度权重。对每季统一计算最大所需 rank 的嵌套基底，按所选 rank 截取，以隔离 rank 的作用。各 rank 均实际计算系数、残差与指标；旧 Log-ER 和 r=17 的重建也重算并核对。')
    doc.p('纬度权重与 cos(latitude) 成正比，各气压层等权。R² 分母为已去背景的季节残差能量，RMSE 单位为 K；加回背景的 R² 单独保存在 CSV 中，未混入本表。完整32行指标、改善百分点和 RMSE 见 tables/reconstruction_comparison.csv。')
    doc.page();doc.h('8. 重建提升与算法适用性')
    doc.fig('04_reconstruction','图5。每种方法内部比较不同 rank。EOF 与 CP 的参数自由度不同，即使 rank 相同也不能视为相同模型复杂度。',maxh=105)
    rows=[]
    for s in SEASONS:
        cp=comp[(comp.season==s)&(comp.selector=='ER3 cap128')&(comp.algorithm=='cpca_ls')].iloc[0];eo=comp[(comp.season==s)&(comp.selector=='ER3 cap128')&(comp.algorithm=='eof')].iloc[0]
        rows.append([s,f'{cp.delta_weighted_R2_pp:.2f}',f'{cp.weighted_RMSE_K:.3f}',f'{cp.weighted_RMSE_reduction_pct:.1f}%',f'{eo.delta_weighted_R2_pp:.2f}',f'{eo.weighted_RMSE_reduction_pct:.1f}%'])
    doc.table(['季节','CP Δ加权R²\n百分点','CP 加权RMSE\nK','CP RMSE\n降幅','EOF Δ加权R²\n百分点','EOF RMSE\n降幅'],rows,[.8,1.2,1.2,1.1,1.3,1.1])
    doc.p('HOPE 沿用原始实现每个 mode loading 满列秩的限制；压力维度为12，因此 ER3主结果 r=16 和扩展 r=37–41 均不适用。没有把 rank 强行截到12或改变 HOPE 规则。旧 Log-ER 下春、夏 r=2 的 HOPE 成功；冬 r=12 和秋 r=4 未收敛且重建 R² 为显著负值，保留为失败诊断而不混入成功方法柱状图。')
    hope=pd.read_csv(ROOT/'tables/hope_status_comparison.csv').query('selector=="Log-ER"')
    doc.table(['季节','旧HOPE rank','旧HOPE状态','旧HOPE加权R²','ER3下HOPE'],[[x.season,int(x['rank']),x.status,fmt(x.weighted_R2,3),'rank >12，不适用'] for _,x in hope.iterrows()],[1,1,2,1.5,2])
    doc.page();doc.h('9. 各气压层的重建比较')
    doc.fig('05_pressure_levels','图6。上排 cPCA+LS，下排 EOF。纵轴从高空100 hPa到500 hPa。各层均使用该层的残差能量及纬度权重；曲线反映垂直层面的保留能力，不代表独立气象机制识别。',maxh=180)
    doc.p('每层数值见 tables/reconstruction_by_level.csv。重建增加方向所带来的提升不是只用一个全区域平均值评判；图中可查看哪些高度仍然保留较大未解释残差。')
    for alg,name,num in [('cPCA+LS','06_spatial_cpca',10),('EOF','07_spatial_eof',11)]:
        doc.page();doc.h(f'{num}. 东亚空间分布：{alg}')
        doc.fig(name,'每个网格先把12层残差能量与误差能量分别相加，再算局地R²。左：Log-ER；中：扩展ER3；右：差值，红色为降低、蓝色为提高。左中图保留负R²，右图保留局地退化；全局误差改善不保证每个位置均改善。同一幅图内各季节共用完整颜色范围。海岸线来自本地既有 Natural Earth 数据。',maxh=214)
    doc.page();doc.h('12. 阈值、校准规模与综合界')
    doc.table(['季节','α=.05','α=.005','α=.001','m=500 / 99999','MC区间端点'],[[s]+[int(select(r,s,cap=128,alpha=a)['rank']) for a in [.05,.005,.001]]+['最终rank一致','最终rank不变'] for s in SEASONS],[1,1,1,1,1.8,1.8])
    doc.p('表中为上限128的终端 ER3 rank。α=0.05 的95%校准分位数区间两端，以及另外两个 α 的区间两端，均不改变最终 rank。个别负侧计数会变：SON 在 α=.05 时为35，在更小 α 时为33，但正侧41决定终端最大值。稳定性仅针对本报告列出的设置。')
    doc.table(['季节','旧 Log-ER L*/U*\n上限16','ER3 L*/U*\n上限16','ER3 L*/U*\n上限128'],[[s,'16 / 17',f'{int(select(r,s).L_star)} / {int(select(r,s).U_star)}',f'{int(select(r,s,cap=128).L_star)} / {int(select(r,s,cap=128).U_star)}'] for s in SEASONS],[1,2,2,2])
    doc.p('沿用旧公式：L_h=max(r+,r−)，U_h=r++r−，L*=max(max_h L_h, max_h U_h−min_h U_h)，U*=max_h U_h。它们是分支计数的路径汇总，并非置信区间。扩展 ER3 的 L* 高于最终 rank，显示跨 lag 计数与终端估计存在明显张力；在真实数据未验证相应模型假设时，不应将这些量作为已经成立的真实 rank 上下界。')
    doc.p('特别是 ER3 上限16下的 U*=32 很大程度受双侧截断控制，不能代替 v5 的17成为新的“已确认上界”。本次没有依据这些综合界再次自动扩大重建 rank。')
    doc.page();doc.h('13. 核验、文件与可复现运行')
    audit=json.loads((ROOT/'validation/independent_validation.json').read_text());baseline=pd.read_csv(ROOT/'validation/baseline_reconstruction_replay.csv')
    doc.table(['核验项目','结果'],[['四季共同谱与历史前17个谱值','全部一致；四季24个lag的Log-ER分支及终端rank复现'],['ER3 / Log-ER 独立重放',f'{audit["selector_configurations"]}组设置、{audit["lag_paths_verified"]}条lag记录全部通过'],['校准顺序统计量','18行阈值逐项复核通过'],['残差块','4季×67块 SHA-256 校验通过'],['历史重建重放',f'16行CP/EOF对照；最大指标差 {baseline.max_metric_abs_difference.max():.3g}'],['EOF能量与CP最小二乘','EOF正交/能量恒等式、CP正规方程残差均通过'],['原实验来源','source_manifest.json 记录SHA-256并在结束时复核']],[1.8,4.4])
    doc.p('核心文件：reports/ 中为本报告 PDF 与 Markdown；figures/ 含8幅 PNG 和8幅单独PDF；tables/ 含主表、敏感性、所有lag、分层指标及校准区间；results/<season>/ 含谱、rank、CP/EOF基底、所选rank的系数与空间误差；calibration/ 含全部GOE抽样批次；validation/ 保存独立重放与来源校验。')
    doc.p('复现顺序（在 v6_realdata_ERA5 中运行）：\n1. MATLAB: addpath(\'scripts\'); run_spectra\n2. MATLAB: addpath(\'scripts\'); run_calibration(2136); run_calibration(2160); run_calibration(2184)\n3. MATLAB: addpath(\'scripts\'); run_selectors; run_reconstruction\n4. python3 scripts/validate_results.py\n5. python3 scripts/source_manifest.py verify\n6. python3 scripts/build_report.py')
    doc.p('依赖：本地 MATLAB R2026a；既有 v4_realdata_ERA5 的数据与分段分析包；v6_rankestimator 的 er_branch.m、scan_method.m、GOE池与 MEX；Python 的 NumPy、SciPy、pandas、Matplotlib、ReportLab、Pillow。缓存支持继续运行，变更实验设计时应使用新的输出目录。')
    doc.h('判断边界')
    doc.p('本实验已经完成同数据、同设置的估计器替换和重建对照。它支持“ER3 避免选出过少方向，并改善季节残差的样本内表示”；尚不支持“真实 CP rank 已被准确恢复”。没有真实rank标签，没有本次独立留出成绩，所有四季仍为terminal，且噪声相关性超出理想GOE校准。扩展结果适合作为下一轮分窗/留出验证的候选，而不宜直接写成解决低估的定论。')
    doc.write()

def main():
    r=pd.read_csv(ROOT/'tables/rank_sensitivity.csv');paths=pd.read_csv(ROOT/'tables/all_lag_paths.csv');metrics=pd.read_csv(ROOT/'tables/reconstruction_metrics.csv')
    summary,comp=prepare_tables(r,metrics)
    if '--no-figures' not in sys.argv:figures(r,paths,comp)
    report(r,paths,summary,comp)

if __name__=='__main__':main()
