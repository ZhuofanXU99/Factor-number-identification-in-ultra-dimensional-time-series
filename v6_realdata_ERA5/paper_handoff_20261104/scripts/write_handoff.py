"""Build a self-contained writing handoff, captions, and full figure gallery."""
from pathlib import Path
import json
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
S=['MAM','JJA','SON','DJF'];N={'MAM':'Spring','JJA':'Summer','SON':'Autumn','DJF':'Winter'}
A=['cpca_ls','eof'];AN={'cpca_ls':'CPCA+LS','eof':'EOF','persistence':'Persistence'}

def md_table(headers,rows):
    return '\n'.join(['| '+' | '.join(headers)+' |','| '+' | '.join(['---']*len(headers))+' |']+['| '+' | '.join(map(str,row))+' |' for row in rows])+'\n'

def main():
    P=json.loads((ROOT/'provenance/protocol.json').read_text(encoding='utf-8'));index=json.loads((ROOT/'figure_index.json').read_text(encoding='utf-8'))
    fore=pd.read_csv(ROOT/'tables/forecast_24h.csv');tt=pd.read_csv(ROOT/'tables/train_test_metrics.csv');r2=pd.read_csv(ROOT/'tables/matched_test_r2.csv')
    snap=pd.read_csv(ROOT/'tables/train_test_snapshots.csv');pct=pd.read_csv(ROOT/'tables/snapshot_percentages.csv')
    main=fore[fore.selector=='ER3'];captions={};out=[]
    out.append(r'''# Codex handoff: ERA5 real-data analysis

版本：2026-11-04。用途：交给论文工作区内的 Codex，撰写 real-data analysis / empirical study 部分。

## 0. 给接手 Codex 的工作指令

请以本文件和包内 CSV 为事实依据，读取论文的模板、上下文与符号后，直接完成 ERA5 实证部分的初稿、图表引用与图注。论文正文通常用英文；请遵循现有稿件语言。本文件中文解释便于作者检查，所有图附有可改写的英文 caption。不要重新下载数据、重新拟合或根据测试成绩改参数。

作者另有一份 CPCA+LS 与 EOF 的方法交接文档：由那份文档负责算法定义、理论与具体估计步骤。本文件只描述两者在同一预处理、季节切分、选阶及预测评价协议中的应用。遇到两份文档冲突，先指出冲突并核对；不能擅自改变本包中的实验数值。ER3 方法细节与正文方法章节保持一致。

所有论文图显示 **Spring / Summer / Autumn / Winter**，不使用 MAM/JJA/SON/DJF 作为读者可见季节名称。CSV 中的代码只是可追溯索引：MAM=Spring、JJA=Summer、SON=Autumn、DJF=Winter。

建议交付：英文实证章节、必要的 LaTeX 图表、BibTeX 引用、图文件清单，以及需作者决定的措辞清单。已有模板允许时优先使用 `figures/*.pdf`；Markdown 预览使用同名 PNG。全部路径相对本文件，无需原服务器绝对路径。原项目的数据和模型不在压缩包内；本包包含重画所有选定图片所需的两层快照数组、CSV、底图与脚本。

**证据范围：** 这是对 ERA5 再分析序列的探索性、回顾性时间留出评价。测试日期在之前的实验迭代中已被查看，不能声称是完全未接触的最终确认性测试，也不等于实时业务天气预报。本包没有声称四季都战胜 persistence。

## 1. 数据来源与含义

### 1.1 来源及引用

采用 ECMWF 为 Copernicus Climate Change Service (C3S) 生产的 ERA5 再分析，由 Copernicus Climate Data Store (CDS) 获取。具体产品是 **ERA5 hourly data on pressure levels from 1940 to present**，CDS 标识 `reanalysis-era5-pressure-levels`，请求 `product_type=reanalysis`、`variable=temperature`。本项目审计保留最终 ERA5 `expver=1`，不是 ERA5T 或集合均值/离散度产品。

- 数据页：[CDS ERA5 pressure levels](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-pressure-levels?tab=overview)
- 数据 DOI：[10.24381/cds.bd0915c6](https://doi.org/10.24381/cds.bd0915c6)
- 产品论文：Hersbach et al. (2020), *The ERA5 global reanalysis*, QJRMS 146, 1999–2049，DOI [10.1002/qj.3803](https://doi.org/10.1002/qj.3803)。
- 可直接使用 [references.bib](references.bib) 中 `hersbach2020era5`、`era5pressurelevels`。元数据与引用于 2026-11-04 从 CDS/DOI 核验，见 [CDS 元数据](provenance/cds_dataset_metadata.json)。这不是声称数据在该日全部下载。
- 底图为 Natural Earth 1:110m land，[来源](https://www.naturalearthdata.com/downloads/110m-physical-vectors/110m-land/)，[public-domain 使用说明](https://www.naturalearthdata.com/about/terms-of-use/)。论文图注可写 “Basemap: Natural Earth”。

ERA5 将数值模式和多种观测通过资料同化结合，提供时空一致的大气状态估计。因此本文以 ERA5 为参考场，而不能称每格点为独立实测站点或无误差真值。图中 “Observed” 仅是对 ERA5 reference field 的简写，建议正文首次出现时说明。

CDS 提供的是规则经纬网格再网格化产品。这里的 **0.25° 是下载场的网格间距**，不是主张大气所有有效尺度均分辨到 0.25°，也不是原始模式网格的定义。数据按小时保留，没有做日平均。

### 1.2 区域、变量、维数与样本数

研究区域为 **15°–55°N，70°–140°E**，经纬端点均包含；陆地和海洋网格均保留。它是包含东亚及邻近区域的矩形域，不是行政边界掩膜。

- 纬度 161 点：15, 15.25, …, 55°N；经度 281 点：70, 70.25, …, 140°E。
- 12 个气压层：100、125、150、175、200、225、250、300、350、400、450、500 hPa。
- 每小时温度张量 $X_t\in\mathbb R^{161\times281\times12}$，每帧 $d=542{,}892$ 个标量；二维经纬网格为 45,241 点。
- 时间轴加入后，每季数据为 $161\times281\times12\times n_s$。用于部分矩阵运算时展平为 $542{,}892\times n_s$，只是排列变化，不是增加独立样本。
- 连续主年度：2025-03-01 00 UTC—2026-02-28 23 UTC，共 **8,760 个逐小时样本**。四季分别建模；具体样本数见下节。
- 完整本地档案：2025-03-01—2026-04-30，共 **10,224 小时、26 个 NetCDF 文件**。额外 2026-03/04 的 1,464 小时用于旧报告中的表示迁移诊断，不进入本包四季预测主实验，不重复计入训练样本。
- 补齐后 Spring 明确为 **2025-03—05 的连续春季**，不能写成 2026 年 3—4 月，也不能沿用旧的 47 天训练或跨年拼接春季。
- GRIB 的变量、单位、气压层、网格、时间、缺失值及 expver 已审计；转换 NetCDF 后核对 SHA-256、时间连续性，主档案无缺小时、无重复时间。处理后数据纬度升序。见 [数据清单](tables/data_inventory.csv)、[时间审计](provenance/source_data.json)。

时间与空间都有相关性。$n_s$ 是小时样本数，不是独立有效样本量；542,892 个空间层单元也不能当作独立统计重复。

### 1.3 温度、气压与高度

本变量是 **pressure-level air temperature**，不是 2 m 温度。单位 K 为开尔文；K 越大越暖，摄氏温度 = K − 273.15。例如 250 K = −23.15°C，220 K = −53.15°C。温差 1 K 与 1°C 相等，因此 RMSE 的温差大小不需要减 273.15。

1 hPa = 100 Pa。通常高度升高、上方空气柱重量减少，气压降低。因此 200 hPa 层高于 500 hPa 层。标准大气近似海拔为：500 hPa 约 5.6 km，300 hPa 约 9.2 km，200 hPa 约 11.8 km，100 hPa 约 16.2 km。这些是帮助阅读的参考值，**不是从本数据估计的实际高度**；气压面随时间和地点起伏。

对流层中温度通常随高度升高而下降（标准大气参考递减率约 6.5 K/km），但可有逆温；接近对流层顶及进入平流层后，不能认为高度越高始终越冷。同一对气压面之间，暖空气柱一般更厚。只知道压力不能确定温度，还与空气密度和垂直热力结构有关。

现有分析没有使用地表气压或位势高度做地形掩膜。区域含青藏高原等高海拔地形，不能保证所有压力面在所有网格均位于地面以上；不要把复杂地形上的压力层值解释成地面观测。若作者希望排除地下压力面，需另补地表气压并重新定义评分域，属于未来敏感性分析，不是当前已做工作。

## 2. 预处理、四季建模与预测协议

### 2.1 六项确定性背景：按训练窗口整体估计

对每个空间位置与气压层 $g=(i,j,k)$，设

$$
B_g(t)=\beta_{g0}+\beta_{g1}u_t
 +\beta_{g2}\cos(2\pi h_t/24)+\beta_{g3}\sin(2\pi h_t/24)
 +\beta_{g4}\cos(4\pi h_t/24)+\beta_{g5}\sin(4\pi h_t/24).
$$

$h_t$ 是 UTC 小时，$u_t=(\tau_t-\bar\tau_{\mathrm{fit}})/a_{\mathrm{fit}}$，$\tau_t$ 为距训练原点的真实小时数，$a_{\mathrm{fit}}=\max_{\mathrm{fit}}|\tau_t-\bar\tau_{\mathrm{fit}}|$。训练原点、中心和尺度在后续时刻保持固定。

六列依次为截距、整个拟合窗内的线性趋势、24 h 正余弦、12 h 正余弦。**一天以内的确定性变化由周期为 24 h 和 12 h 的谐波项表达；线性项是跨整个窗口的缓慢趋势。不是每天单独拟合一条趋势，也不是用未来一天的温度估计当日日周期。** 每个网格/层有独立系数；UTC 正余弦对的系数允许不同地点具有不同相位，不需要把每格点再换算成当地时刻。

把时间设计矩阵记为 $D\in\mathbb R^{n_{\mathrm{fit}}\times6}$，对各列温度用普通最小二乘同时估计六个系数，数值实现采用 QR 分解。若温度矩阵为时间×空间，则

$$
\widehat\beta=(D^\top D)^{-1}D^\top X,\qquad
Y_t=X_t-\widehat B(t).
$$

正文可以写最小二乘公式，但不要说实现显式求逆；源代码使用 QR。异常 $Y_t$ 是相对该训练背景的残差，**不是多年气候态距平**。未额外对每个空间格点做 z-score、未用面积权重重拟合空间模型、未做时间插值或随机打乱。面积权重用于评分；因子序列在拟合 AR 时才按训练均值/标准差标准化。

### 2.1.1 ER3 的重叠中心化：实证实现的精确口径

完整推导、符号映射、连续/断点情形及可直接引用的英文段落见 [ER3_CENTERING_CLARIFICATION.md](ER3_CENTERING_CLARIFICATION.md)。

这里需要与只适用于未投影序列的正文简写区分开。`final_model_fit.m` 中的 `Q` 是去背景异常矩阵的时间 Gram 矩阵 $K=Y^\top Y$；传给 `eastasia.build_gh` 的 `des.Q` 则是背景设计矩阵 $D$ 的 QR 正交列，记为 $U\in\mathbb R^{n\times6}$。它们不是同一个对象。对每一个连续片段和滞后 $h$，代码生成左、右锚点索引 $a,b$（$b=a+h$），令

$$
P=I_n-UU^\top,\qquad
E_h=P_{b,a}=I_{b,a}-U_bU_a^\top,
$$

其中 $I_{b,a}$ 是由索引重叠产生的 $0/1$ 矩阵。实际 ER3 companion matrix 是

$$
\widehat\sigma^2=
\frac{\operatorname{tr}(K)}{d\,(n-6)},\qquad
C_h=\frac{K_{b,a}}{d},
$$

$$
G_h=
\frac{\sqrt{d/(2T)}}{\widehat\sigma^2}
\left[C_h+C_h^\top-
\widehat\sigma^2\left(E_h+E_h^\top\right)\right].
$$

因此，本实验**使用的是对背景正交投影后的重叠中心化**：减去的是 $\widehat\sigma^2(P_{b,a}+P_{b,a}^\top)$，不是未经修正的 $\widehat\sigma^2(B_h+B_h^\top)$。若把 $B_h=I_{b,a}$ 直接代入，会漏掉 $U_bU_a^\top$ 的投影项；在六列背景设计下，这不是代数上相同的实现。$n-6$ 是六列背景回归后的残差自由度，$T$ 是当前季节所有连续片段中可用的滞后配对数；有时间断点时不跨断点配对。

既有实证结果生成时已采用这个修正；本次补充函数体和说明，没有重新拟合。该修正作用于 ER3 的谱，若省略它则可能改变选阶及依赖 rank 的后续结果。需要把实证矩阵与阈值校准分开写：本包预测协议中的 `ws_calibrate.m` 使用 `erv6.goe_pool` 生成独立的 beta=1 三对角 GOE 参考池（每个 $T$ 为 99,999 个比值样本），再取 $\eta=\lambda_2/\lambda_1$ 的下尾顺序统计量作为阈值；它不是用 ERA5 残差重新估计有色噪声的全流程校准，也没有把 `build_gh` 的投影项重新用于 GOE 池。可核对 [完整 build_gh 函数](provenance/source_code/+eastasia/build_gh.m)、[配对索引函数](provenance/source_code/+eastasia/pairs.m)、[调用处](provenance/source_code/final_model_fit.m)、[GOE 池生成](provenance/source_code/goe_pool.m) 和 [GOE 校准脚本](provenance/source_code/ws_calibrate.m)；[12项合成数组代数检查](check/er3_centering.json)由 [MATLAB 检查脚本](scripts/verify_er3_centering.m)生成，最大相对误差约 $1.5\times10^{-15}$。

Development 阶段只在 development training 上估计背景及空间模型；选择超参数后在 training+validation 上重新估计一次。进入 test 后冻结背景系数与时间尺度，并外推背景。所有预测加回目标时刻的冻结背景，最终在原始 K 温度上评分。全季描述性模型不参与季内测试预测。

代码证据：[背景设计](provenance/source_code/background_design.m)、[模型拟合](provenance/source_code/final_model_fit.m)、[预测评分](provenance/source_code/score_updated.py)。

### 2.2 四季独立建模与时间切分

四季各有独立背景、空间模型、ER3 rank 和动态参数。时间划分按先后次序，不随机拆分。下面日期区间首尾均包含，完整日为 00—23 UTC。最终训练窗包含 validation，只有 validation 结束以后才进入 test。
''')
    rows=[]
    for s in P['seasons']:
        name=s['season'];vstart=(pd.Timestamp(s['train_end'])+pd.Timedelta(days=1)).strftime('%Y-%m-%d');tstart=(pd.Timestamp(s['val_end'])+pd.Timedelta(days=1)).strftime('%Y-%m-%d')
        rank=int(main[(main.season==name)&(main.algorithm=='eof')].iloc[0]['rank'])
        rows.append([N[name],s['total_n'],f'{s["start"]}—{s["train_end"]} ({s["train_n"]} h)',f'{vstart}—{s["val_end"]} (336 h)',f'{tstart}—{s["test_end"]} (336 h)',f'{s["final_n"]//24} d / {s["final_n"]} h',rank])
    out.append(md_table(['Season','全季 n','Development training','Validation','Test','最终训练窗','最终 ER3 rank'],rows))
    out.append(r'''
完整窗由验证期选择：既有窗口敏感性比较考虑 28/42/56/70 天与完整季节内窗口，两种方法四季均选择完整窗。最终长度为 78/78/77/76 天；不能写成各季都 80 天，也不是在 test 上挑出最高分的窗。

全季描述性 rank 为 39/38/41/38，**本包预测所用最终训练 rank 为 34/34/35/32**。不要混淆。ER3 设置 $\alpha=0.05,H=24$，正负谱分支、三比值平台、双侧容差 0.1 及终端取最大值遵循现有方法实现；论文算法定义交由方法 handoff 统一。这里的 rank 是工作维数，真实气象因子数未知。

### 2.3 因子动态与 24 h 滚动起报

每个因子独立拟合标准化 ridge AR：候选阶数 $p\in\{1,24\}$，惩罚 $\lambda\in\{10^{-4},10^{-3},10^{-2}\}$。目标是平均单步平方损失加斜率平方惩罚，截距不惩罚。按 validation 的 **24 h 面积加权 MSE** 选择，而非按 test 或 6 h 成绩选择。验证阶段排除 AR 最大根模 $\ge1$ 或非有限预测的候选。随后在最终训练窗重估整个流程，保留已选 $p,\lambda$。

测试每 6 h 起报（00/06/12/18 UTC），每次从截至起点的真实观测中取得因子历史，再递推 24 个小时；只评分恰好 $o+24$ h 的温度场，不对未来 24 个小时取平均。测试期参数冻结，不每周或每天重新训练；仅观测状态更新。因此可称 **rolling-origin forecasts with fixed fitted parameters**，不称滚动重拟合。

每季测试起点共 52 个：从测试首日 00 UTC 到季末前一天 18 UTC，覆盖 13 个起报日；目标从测试第二日 00 UTC 到季末 18 UTC，均落在 14 日测试窗。测试表示的旧表使用全部 336 小时，而预测仅评价这 52 个目标；本包新 $R_W^2$ 图专门把测试表示也重算到相同 52 个目标。

Persistence 定义为 $\widehat X_{o+24|o}=X_o$，在原始温度场上保持起报时刻状态。24 h seasonal-naive $X_{o+24-24}$ 在该时距与 persistence 相同，不能把两者当两个独立基线。

最终 Summer EOF 的最大 AR 根模约 1.000277，略高于 1；24 h 输出有限，已保留原选择并披露，没有按 test 换参数。这不保证长时递推稳定。

### 2.4 三类任务必须分开

1. **训练重建**：使用最终训练窗拟合的背景/字典，并从对应训练观测求系数。样本内表示。
2. **测试表示**：冻结最终训练背景/字典，但读取目标时刻温度求系数。是 held-out representation diagnostic，不是预测。
3. **24 h 预测**：未来系数由起报时的真实历史递推得到，不读取目标温度。test 为时间样本外预测。

训练 24 h 柱子是额外的 fitted-sample diagnostic：使用全训练窗估计的参数评估训练内 +24 h 目标，不能称为无泄漏历史回测。其起点每 6 h，从训练第二日 00 UTC 开始，分别 304/304/300/296 次；所有目标落在训练窗。测试各 52 次。训练和测试天气组成也不同，二者差距不是纯粹的过拟合因果估计。

## 3. 评分定义与 persistence 的新 R² 实验

### 3.1 面积权重、RMSE、R² 和 skill

每个格点/层的归一化权重为

$$
w_{ijk}=\frac{\cos\phi_i}{12\times281\times\sum_{i'=1}^{161}\cos\phi_{i'}},\qquad
\sum_{ijk}w_{ijk}=1.
$$

经度与压力层等权；这不是气柱质量加权。各评价时刻也等权。对集合 $\mathcal T$，

$$
\mathrm{RMSE}_W=\left[\frac{1}{|\mathcal T|}\sum_{t\in\mathcal T}\sum_gw_g(\widehat X_{tg}-X_{tg})^2\right]^{1/2}.
$$

$$
R_W^2=1-\frac{\sum_{t\in\mathcal T}\sum_gw_g(\widehat X_{tg}-X_{tg})^2}
{\sum_{t\in\mathcal T}\sum_gw_g(X_{tg}-\widehat B_g(t))^2}.
$$

注意：这里 $R_W^2$ 的分母是相对**冻结训练背景**的异常能量，不是相对测试均值的传统总平方和，也不是把摄氏温度平方。需在论文明确写出公式。不同窗口的分母不同；训练与测试 $R^2$ 不能简单视作一个固定分母上的差距。

预测 skill 使用 persistence 作分母：

$$
\mathrm{Skill}_{\mathrm{pers}}=1-\mathrm{MSE}_{W,\mathrm{model}}/\mathrm{MSE}_{W,\mathrm{pers}}.
$$

两者含义不同：$R_W^2>0$ 仅表示胜过训练背景；只有模型 $R_W^2>R_{W,\mathrm{pers}}^2$（同目标/分母）才对应正 persistence skill。不要将 skill 百分比写成 RMSE 降低百分比。

逐日图在每日四个起点的 MSE 上先平均再开根号。全窗 RMSE 是 13 个日 RMSE 的平方均值再开根号，不是其算术平均。图上后一天依然是 24 h 提前量，没有逐日增长成 13 天的连续预报。

### 3.2 本包新增 persistence R² 的处理

作者要求在 master Section 21d 的 test 面板增加 persistence。原图的 CPCA+LS、EOF 是用全部 336 小时测试观测求系数的表示；不能把 52 次起报的 persistence 直接混进不同时间支持的柱子。

本包从原始温度和已有最终训练模型重新计算，统一为 **相同 52 个目标、相同空间权重、相同冻结背景分母**，生成三面板图：

- (a) 训练重建：与原 21d 左图相同，使用全部最终训练小时。
- (b) 测试表示 + persistence 预测参考：CPCA+LS、EOF 仍读取目标温度求系数；persistence 为 24 h 预测，并以斜线标记。仅作共同尺度下的诊断，**不能用 CP/EOF 高于 persistence 来证明预测优势**。
- (c) 测试 24 h 预测：三种方法均为真正预测，可公平比较。

这只更新图表评分支持与添加基线，不重新训练或调参。测试表示数值与旧 21d 略有变化，是由 336 小时改为 52 个共同目标所致。新值见 [matched_test_r2.csv](tables/matched_test_r2.csv)，独立核验见 [matched_r2.json](check/matched_r2.json)。
''')
    rows=[]
    for s in S:
        q=r2[r2.season==s]
        def val(task,a):return q[(q.task==task)&(q.algorithm==a)].iloc[0].weighted_R2
        rows.append([N[s]]+[f'{val(task,a):.4f}' for task,a in [('representation','cpca_ls'),('representation','eof'),('24h','cpca_ls'),('24h','eof'),('24h','persistence')]])
    out.append(md_table(['Season','CP test representation','EOF test representation','CP 24 h forecast','EOF 24 h forecast','Persistence 24 h'],rows))
    out.append(r'''
### 3.3 有符号误差百分比

本包百分比图**只保留 signed error**，没有估计值/真实值比值的左半图：

$$
e_g^{(\%)}(t)=100\,\frac{\widehat X_g(t)-X_g(t)}{X_g(t)}.
$$

分母为原始正值 Kelvin 温度，不用摄氏温度或去背景异常。红色正误差=高估/偏暖，蓝色负误差=低估/偏冷。同季同层的训练、第 1/7/13 日测试和所有方法共用对称色标，未截断极值；不同季节或层不必同尺度。

百分比表达相对于绝对温度的偏差，通常较小，**不是异常解释率、预测正确率或对天气变化的相对误差**。250 K 真值、252 K 预测对应 +2 K 和 +0.8%。不能用百分比小来替代 persistence skill。CSV 中 MAPE 是逐格点绝对百分比的面积加权均值；正负平均误差可能抵消，不能代替 MAPE。

## 4. 可写入正文的数值结果与限制

下表使用 ER3、验证选择的完整窗，单位 K；括号是测试相对 persistence 的 skill。训练 24 h 数值均为样本内拟合诊断。
''')
    rows=[]
    for s in S:
        q=main[main.season==s].set_index('algorithm');tr=tt[(tt.season==s)&(tt.task=='24h')&(tt.split=='train')].set_index('algorithm')
        b=fore[(fore.season==s)&(fore.algorithm=='persistence')].iloc[0]
        rows.append([N[s],f'{tr.loc["cpca_ls","weighted_RMSE_K"]:.3f}',f'{tr.loc["eof","weighted_RMSE_K"]:.3f}',f'{q.loc["cpca_ls","weighted_RMSE_K"]:.3f} ({q.loc["cpca_ls","skill_vs_persistence"]:+.3f})',f'{q.loc["eof","weighted_RMSE_K"]:.3f} ({q.loc["eof","skill_vs_persistence"]:+.3f})',f'{b.weighted_RMSE_K:.3f}'])
    out.append(md_table(['Season','CP train 24 h','EOF train 24 h','CP test 24 h (skill)','EOF test 24 h (skill)','Persistence test'],rows))
    out.append('最终动态参数与区间（区间为条件于已拟合模型的 72 h 循环块 bootstrap，2,000 次；不是全流程选择不确定性或跨年区间）：\n')
    out.append(md_table(['Season','Method','AR order','Ridge','Max AR root modulus','Skill 95% descriptive interval'],[[N[s],AN[a],int(q.ar_order),f'{q.ridge:g}',f'{q.max_spectral_radius:.6f}',f'[{q.skill_lo:+.3f}, {q.skill_hi:+.3f}]'] for s in S for a in A for q in [main[(main.season==s)&(main.algorithm==a)].iloc[0]]]))
    out.append(r'''
可支持的表述：EOF 的测试 RMSE 在 Spring、Autumn、Winter 的点估计低于 persistence，在 Summer 高于 persistence；CPCA+LS 只有 Autumn 的点估计更低。Spring/Winter EOF 的 skill 描述区间跨 0；Autumn EOF 的条件区间为正，但不等于跨年度确认性证据。

四季×两方法的后 7 个起报日汇总误差均大于前 6 日，相对 persistence skill 也均下降；曲线并非严格单调。不能说后期是更长预测时距，也不能仅凭曲线判定过拟合或 AR 误差累积。冻结背景/空间基的适应性和天气组成变化均可能影响结果。

作者选定的快照为训练中间日 12 UTC，测试第 1/7/13 个起报日 12 UTC，按时间位置固定，不按误差最小挑图。它们是单次起报，不等于当日四起点汇总；不能用一帧证明全窗胜出。当前 200/500 hPa 图仅展示 12 层中的两层，整体指标仍使用全部 12 层。

## 5. 图片清单、插图与解释

本包共 **37 组 PNG/PDF**：区域、切分、R²、24 h RMSE、逐日图共 5 组；四季各 8 组温度和 signed-percentage 图共 32 组。下方插图是完整交接清单。可先在正文放区域/协议/汇总图，按篇幅把完整季节快照放附录；不得仅凭效果好坏删除不利日期。作者要求的所有季节与三个测试日期均已提供。

图上的季节均为 Spring、Summer、Autumn、Winter。所有英文 caption 是建议措辞，写作时应协调论文符号，但保持任务、时间支持和诊断限制不变。
''')
    summary={
    'fig01_region':('地理窗口','红框给出实际数据截取范围，第二面板的5°线只是示意，实际数据间距0.25°。不表示所有区域都是陆地，也不表示这是固定海拔层。',
        'Study domain for the ERA5 pressure-level temperature analysis. The red rectangle spans 15–55°N and 70–140°E. Data are sampled hourly on a 0.25° latitude–longitude grid at 12 pressure levels, giving a 161 × 281 × 12 tensor at each time. The 5° lines are illustrative. Basemap: Natural Earth.'),
    'fig02_time_split':('四季时间切分','展示development、validation、test的先后顺序。最终训练是前两段合并重拟合，不能只把蓝色段长度称为最终训练长度。',
        'Chronological splits for four separate seasonal models. Hyperparameters are selected on the 14-day validation window; the model is then refitted on development training plus validation before the 14-day test window. The resulting final training windows contain 78, 78, 77 and 76 days for Spring, Summer, Autumn and Winter, respectively.'),
    'fig03_weighted_r2_with_persistence':('Weighted R²：新增 persistence 与匹配测试目标','重点看面板(c)判断预测优势；面板(b)中的CP/EOF读取目标场，斜线persistence是预测参考。共同目标不能消除二者信息集不同这一点。',
        'Area-weighted anomaly R² using a frozen background estimated from the final training window. (a) In-sample reconstruction over all final-training hours. (b) Held-out representation by CPCA+LS and EOF on the same 52 test targets, with the 24 h persistence forecast shown as a reference. The representation coefficients use target observations. (c) Causal 24 h forecasts by all three methods on those identical targets. All test bars use the same weighted background-residual energy denominator; panel (b) is not a forecast-skill comparison.'),
    'fig04_24h_train_test_rmse':('24 h 训练／测试 RMSE：仅原21e右面板','浅色斜线为训练拟合，深色为test；不能将训练误差叫交叉验证误差。测试EOF三季胜出，CP只秋季。',
        'Area-weighted 24 h temperature RMSE for CPCA+LS, EOF and persistence. Hatched bars are fitted-sample training diagnostics using parameters estimated over the full final-training window; solid bars are out-of-sample test forecasts. The training diagnostics are not causal historical backtests. Each method is evaluated on identical origins within a split, and all pressure levels enter the score.'),
    'fig05_daily_24h_rmse':('逐日起报的24 h RMSE','每点4个起报MSE先平均再开根号；横轴为起报日而不是提前量。判断与persistence的相对位置，并保留后期负结果。',
        'Daily area-weighted RMSE of 24 h forecasts for the four seasons. Each point pools the squared errors of the 00, 06, 12 and 18 UTC origins on that date before taking the square root. Every forecast has the same 24 h lead time. Model parameters remain fixed during testing, while observed factor histories are updated at each origin.')}
    for entry in index:
        ident=entry['id']
        if ident in summary:
            title,explanation,caption=summary[ident]
        else:
            s=entry['season'];season=N[s];train=entry['split']=='train';day=int(entry['day']);percent=entry['kind']=='snapshot_percent'
            title=season+' — '+('训练重建' if train else f'测试第 {day} 日 24 h 预测')+('：signed error (%)' if percent else '：温度与误差 (K)')
            q=snap[(snap.season==s)&(snap.split==entry['split'])&(snap.day==day)].set_index('algorithm')
            qp=pct[(pct.season==s)&(pct.split==entry['split'])&(pct.day==day)&(pct.pressure_hpa=='all12')].set_index('algorithm')
            algs=A if train else A+['persistence']
            numbers='；'.join(AN[a]+f' RMSE={q.loc[a,"weighted_RMSE_K"]:.3f} K, MAPE={qp.loc[a,"weighted_MAPE_pct"]:.3f}%' for a in algs)
            if percent:
                explanation='仅保留原32b%/32c%的右半部分，重新排版为独立图。红色高估、蓝色低估；同季同层共享全部训练/测试日期与方法的色标。小百分比不能当作高准确率。'
                caption=f'Signed relative temperature errors for {season} '+('training reconstruction' if train else f'24 h forecasts from test origin day {day}')+f' ({entry["time_label"]}). Panels show 200 and 500 hPa. The percentage is 100 × (estimate − ERA5 reference) / ERA5 reference, with both temperatures measured in kelvin. Red denotes overestimation and blue underestimation. The same symmetric scale is used across the selected training and test snapshots for each season and pressure level. These percentages are relative to absolute temperature, not anomaly variance explained.'
            else:
                explanation='真实列为ERA5参考场；温度与有符号误差分别用色标。训练图读取当时观测求系数，测试图使用24 h因子预测。200/500hPa是示例层；以下数值按全12层汇总。'
                caption=f'ERA5 reference temperature, '+('in-sample reconstructions' if train else '24 h forecasts')+f', and signed temperature errors for {season} ({entry["time_label"]}). Rows show 200 and 500 hPa. '+('The snapshot is the fixed middle training day at 12 UTC.' if train else f'The origin is fixed at 12 UTC on test origin day {day}; persistence retains the origin temperature.')+' Temperature and error panels use separate scales; red signed errors denote warmer estimates and blue denote colder estimates. A snapshot is a single time/origin rather than a daily or full-window aggregate.'
            explanation+='\n\n该帧全12层指标：'+numbers+'。'
        out.append(f'### {ident} — {title}\n\n![{title}]({entry["png"]})\n\n[论文插图 PDF]({entry["pdf"]})\n\n**解释：** {explanation}\n\n**Suggested English caption:** {caption}\n')
        captions[ident]=dict(title=title,explanation_zh=explanation,caption_en=caption,**entry)
    out.append(r'''
## 6. 建议的正文顺序与措辞

1. 数据与区域：交代 ERA5/CDS、pressure-level temperature、连续完整春季、张量维数与小时样本数；引区域图并引用数据 DOI 和 Hersbach et al.
2. 实验设计：解释六项背景和训练端估计，四季独立建模，时间切分与最终重拟合；引 split 图。不复述另一个 handoff 负责的 CPCA/EOF 算法推导。
3. 表示与预测：先解释 R² 的训练背景分母，再展示三面板 R² 图，明确面板(b)的目标信息；随后以24 h RMSE图作为预测性能主证据。
4. 时间与空间诊断：逐日图说明不同起报日期难度及后期下降；K 与 signed-percent 地图说明局部暖/冷偏差。不要把单帧形态命名成未经外部变量验证的物理机制。
5. 限制：一年内四个季节、已查看测试的探索性设计、有限时间块、条件bootstrap、Summer EOF最终AR根略超1、ERA5作为参考场及地形/压力面问题。更多年度和滚动重拟合是后续工作，不能写成已完成结果。

可改写的英文核心句：

> We analyze hourly ERA5 air temperature on pressure levels over 15–55°N and 70–140°E. Each observation is a 161 × 281 × 12 tensor. Separate models are fitted for the four contiguous seasons from March 2025 through February 2026. At each spatial–pressure location, an intercept, a linear time trend, and 24 h and 12 h harmonic terms are estimated on the training window and subtracted before factor modeling.

> For forecasting, tuning is restricted to the chronological validation window, after which the full pipeline is refitted on the combined training and validation data. During testing, fitted parameters remain fixed and observed histories are updated every six hours. We evaluate temperature at exactly 24 h after each origin, using latitude-area weights and equal pressure-level weights.

> On the selected test windows, EOF achieves lower RMSE than persistence in Spring, Autumn and Winter, whereas CPCA+LS does so only in Autumn. These are retrospective point comparisons; the experiment does not establish a uniform advantage across seasons or years. Held-out reconstruction scores use observed target fields and are interpreted separately from forecast skill.

### 明确禁止的写法

- “0.25° independent observations”, “542,892 independent samples”, “true factor number recovered”。
- “2026 spring training”, “47-day spring”, 或把全季rank 39/38/41/38用于当前预测。
- “daily detrending fitted separately each day”, “test-local detrending”, “rolling refit”——都不符合本实验。
- 用R²面板(b)证明CPCA/EOF预测优于persistence；或把正异常R²等同于正persistence skill。
- 把训练24 h拟合误差当无泄漏回测、把目标LS系数当未来可用信息。
- “every early day beats persistence”, “all four seasons outperform”, “significant improvement across seasons”。
- 把signed percentage称为accuracy或variance explained；把平均MAPE当单格点最大误差。
- 把压力层标为精确固定海拔，或把图中ERA5温度叫2 m surface temperature。

## 7. 文件、复现与核验

- [figure_index.json](figure_index.json)：37组图及对应master section。
- [figure_captions.json](figure_captions.json)：中英文解释和caption，供本地Codex程序读取。
- [references.bib](references.bib)：数据与ERA5方法论文引用。
- [完整训练测试指标](tables/train_test_metrics.csv)、[24 h指标及区间](tables/forecast_24h.csv)、[每日指标](tables/daily_24h.csv)、[新匹配R²](tables/matched_test_r2.csv)。
- [训练/测试快照指标](tables/train_test_snapshots.csv)、[百分比指标](tables/snapshot_percentages.csv)。快照表每行不是全窗统计。
- `plot_inputs/`：仅用于绘图的200/500hPa温度快照与Natural Earth底图，不包含完整训练集。全12层指标已存CSV，不能用两层数组重算全层指标。
- `provenance/`：原实验协议、来源哈希、数据页核验记录、关键源代码。绝对路径只在来源记录内用于追溯，阅读与重画不依赖这些路径。
- [交付核验](check/delivery.json)：相对链接、图文件、季节显示名及数值检查；[视觉检查](check/visual_review.json)记录已检查图件的哈希；[文件清单](manifest.json)给出包内文件的 SHA-256。

在解压后的目录使用 Python 3.10+，安装 [requirements.txt](requirements.txt) 后，可直接运行：

```bash
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=4 python scripts/make_paper_figures.py
python scripts/write_handoff.py
```

Windows PowerShell 可直接运行 `python scripts/make_paper_figures.py`。绘图依赖 NumPy、pandas、Matplotlib；仅复查交付时需要 Pillow 与系统 Poppler 的 `pdfinfo` / `pdftotext`。检查命令是 `python scripts/verify_package.py`；加 `--zip` 可重新生成文件清单和ZIP，并逐项核对压缩包内 SHA-256。它会在ZIP旁写出压缩包校验结果，以免产生文件哈希自引用。重画后 PDF 元数据等可能变化；旧视觉记录只对应其记录的原图哈希，不等于新图已做视觉复查。

重画不访问服务器原始数据。新 matched R² 若需要从全域温度独立重算，使用 `scripts/compute_matched_r2.py --source /path/to/complete_data_review`；这需要原项目完整数据/模型，本ZIP只附已核验结果。

图可重新排版、调整字体以适配论文；改变评分域、分母、目标时刻、方法参数或有利日期选择均属于新的实验，不能作为纯排版改动。
''')
    (ROOT/'CODEX_HANDOFF.md').write_text('\n\n'.join(out)+'\n',encoding='utf-8')
    (ROOT/'figure_captions.json').write_text(json.dumps(captions,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    (ROOT/'README.md').write_text('''# ERA5 real-data analysis — Codex writing handoff

请先阅读 [CODEX_HANDOFF.md](CODEX_HANDOFF.md)。它包含数据、预处理、时间切分、指标、数值结果、37组图片及中英文解释，供论文写作Codex直接使用。

可交给本地Codex的指令：

> 请阅读本目录CODEX_HANDOFF.md，结合我的论文模板和另一个CPCA+LS/EOF方法handoff，撰写real-data analysis部分，插入适当的PDF图和caption，引用references.bib。保持实验口径和数值，所有图片季节名称使用Spring、Summer、Autumn、Winter。先正确区分训练重建、测试表示和24h预测；不要用目标表示成绩声称预测优势。交付可检查的正文/LaTeX及需要作者确认的写作选择。

- `figures/`：37组PDF和PNG，百分比图只有signed error。
- `tables/`：精确数值，含新计算的相同52目标persistence weighted R²。
- `plot_inputs/`与`scripts/`：可本地重画，无需完整ERA5数据。
- `provenance/`和`check/`：协议、引文来源及数值/视觉/打包核验。

三面板R²图的中间面板将目标表示与persistence预测参考并列，右面板才是三方法的公平预测比较。完整说明见handoff第3节。

**实证附录补充：** 请阅读 [ER3_CENTERING_CLARIFICATION.md](ER3_CENTERING_CLARIFICATION.md)，其中给出背景投影修正后的 ER3 中心化公式、自由度分母、完整 build_gh 及配对源码、英文附录段落和 MATLAB 数值核验。ER3 的 GOE 阈值来源与实证投影修正分开说明。
''',encoding='utf-8')
    print('HANDOFF_COMPLETE',len(index),flush=True)

if __name__=='__main__':main()
