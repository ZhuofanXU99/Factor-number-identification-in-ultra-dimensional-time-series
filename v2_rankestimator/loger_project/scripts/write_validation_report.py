#!/usr/bin/env python3
"""Assemble the dated report from completed simulation/audit artifacts."""
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
V = ROOT / 'validation'

def read(profile, name):
    with (ROOT/'results'/f'{profile}_codex_v1'/f'{name}.csv').open() as f:
        return list(csv.DictReader(f))

def table(headers, rows):
    return '\n'.join(['| '+' | '.join(headers)+' |', '| '+' | '.join(['---']*len(headers))+' |'] +
                     ['| '+' | '.join(map(str,r))+' |' for r in rows])

def pct(value):
    return f'{100*float(value):.1f}%'

def main():
    audits={p:json.loads((ROOT/'results'/f'{p}_codex_v1'/'OUTPUT_AUDIT.json').read_text()) for p in ['smoke','paper','stress']}
    assert all(v['status']=='PASS' for v in audits.values())
    extended=json.loads((V/'matlab_extended_audit.json').read_text()); assert extended['passed']
    resume=json.loads((V/'audits/resume/report.json').read_text()); assert resume['status']=='PASS'
    numerical=json.loads((ROOT/'results/paper_codex_v1/numerical_rechecks/report.json').read_text()); assert numerical['passed']
    executions={p:json.loads(sorted((ROOT/'results'/f'{p}_codex_v1').glob('EXECUTION_*.json'))[0].read_text()) for p in ['paper','stress']}
    summary={p:read(p,'summary') for p in ['paper','stress']}
    paperIndex={(r['caseName'][:2],r['T'],r['variant']):r for r in summary['paper']}
    paired={(r['caseName'][:2],r['group'].split('.')[1]):r for r in read('paper','paired_ridges')}
    paperRows=[]
    for c in ['P1','P2','P3']:
        for size,T in enumerate([160,320,640,1280],1):
            a=paperIndex[(c,str(T),'cal')]; b=paperIndex[(c,str(T),'infl')]; delta=paired[(c,str(size))]
            paperRows.append([c,T,pct(a['accuracy']),pct(a['accuracyMCSE']),pct(b['accuracy']),pct(b['accuracyMCSE']),
                              f"{100*float(delta['accuracyInflMinusCal']):+.1f}",f"{100*float(delta['pairedAccuracyMCSE']):.2f}"])
    stressIndex={(r['caseName'][:2],r['T'],r['calibration'],r['variant']):r for r in summary['stress']}
    stressRows=[]
    for c in ['N0','W0','W1','S1','S2']:
        for T in [80,160]:
            stressRows.append([c,T]+[pct(stressIndex[(c,str(T),m,v)]['accuracy'])
                                    for m,v in [('actual','cal'),('actual','infl'),('goe_independent','cal'),('goe_independent','infl')]])
    calibrationRows=[]
    for profile in ['paper','stress']:
        for r in read(profile,'calibration'):
            calibrationRows.append([profile,r['T'],r['method'],r['orderIndex'],f"{float(r['q']):.9f}",f"{float(r['cCal']):.9f}",f"{float(r['cInfl']):.9f}"])
    counts=[]
    for p,a in audits.items():
        counts.append([p,'COMPLETE',a['independentDataSamples'],a['rows']['replicates'],a['rows']['summary'],a['rows']['lag_paths'],a['rows']['calibration_maxima']])
    maxError=max(x['maxError'] for x in numerical['rows'])
    text=f"""# MATLAB 验证与完整 simulation 实验报告

日期：2026-10-09（Asia/Shanghai）。修订版：`loger-1.1.0`。**状态：COMPLETE；smoke、paper、stress 均已完成，无未完成的默认实验任务。**

本报告依据真实 MATLAB 执行及保存的 CSV/MAT 编写。原交付的 `delivery_status.json`、`reference_report.json`、手册/PDF 中的 `NOT RUN` 是历史记录，未被覆盖。没有编辑论文或其他 CP 项目。

## 1. 输入核对、修改范围与可追溯性

输入目录为 `v2_rankestimator/loger_project`，基线 `loger-1.0.0` 的原清单 41 个文件 SHA-256 全部匹配；根目录中文手册与项目 docs 内副本字节相同。现场没有交接中提及的原始 zip，故没有声称重验该 zip。修改前的代码/说明/验证记录已保存到 `validation/baseline_loger_1.0.0_20261009.tar.gz`。

逐项检查实现与交接文档第 3 节后，未发现需要改变统计估计规则的基线实现错误。保留原 T/d/H/N/B、AR(1) 方差、正交加载、精确 Gaussian Gram 分布、`r_s`、双侧排序、`c_T`、零门槛、比率方向、精确平局、首次配对、terminal 返回及随机种子映射。

实际修改如下：

- 抽取 `calibration_draw.m` 和 `data_rep.m`，串行和多进程调度共用同一个单次模拟实现。新增独立工作块、签名核验、全局编号覆盖检查和合并入口。没有切分配置数组后重新编号。
- 在校准 checkpoint 和谱对象中保存 EIGS 使用情况、残差及回退原因；数据结果新增相应诊断。原实现主要只累计回退数量，不能支持完整数值审计。
- 新增空文本诊断字段后，默认 smoke 的单条 calibration 导出曾触发 MATLAB `struct2table` 的标量结构解释问题。已统一指定 `AsArray=true`，并增加单校准/单重复/单案例的回归测试。此处明确是本次增强引出的错误，不冒充基线算法缺陷。失败日志和 `results/smoke_pre_export_fix` 保留，成功 smoke 使用新目录。
- 新增真实进程中断恢复审计、矩与分布核验、独立输出审计、完整 EIG 复查、MATLAB 绘图、运行手册和本报告。新增真实墙钟时间与运行启动时的源码清单。
- 交付检查发现新增 Prepare 入口在搬移结果目录后可能仍保存旧绝对路径；已在签名相同而目录变化时更新配置中的 outputDir。迁移完整小实验副本后重新读工作块、合并和汇总通过，见 `matlab_relocation_20261009.txt`。此修复不在统计包中，不改变任何种子或已运行样本。

`validation/SOURCE_CHANGES.patch` 给出对原文件的差异；新增文件列于最终清单。`SHA256SUMS_RUN_START.json` 是正式启动时快照；统计包 `+loger` 在正式运行期间没有变化。启动后补充了测试、绘图、审计和文档等非包文件，并修复准备入口的目录迁移；没有改变统计包或实验结果。`SHA256SUMS_REVISED.json` 和 `RESULT_SHA256SUMS.json` 分别保存最终代码/证据及结果文件校验值。

## 2. 实际执行环境

- MATLAB `26.1.0.3203278 (R2026a)`，`GLNXA64`；Linux `6.8.0-40-generic` / Ubuntu 22.04。
- `ver` 显示 MATLAB 与 Simulink 26.1；实验只使用基础 MATLAB，没有使用 Statistics 或 Parallel Computing Toolbox。
- 主机可见 128 个逻辑 CPU（AMD EPYC 9554），物理内存约 125.8 GiB，开始检查时可用约 121.7 GiB。
- 函数解析到当前项目根目录的 `Run_LogER.m` 与 `+loger` 包；根目录加到 path，未单独添加 `+loger`。
- 多进程正文使用 16 个 MATLAB 进程，压力使用 8 个，每个一个计算线程，分别写独占工作块。Python 标准库仅做进程调度；NumPy/SciPy 仅做读 MAT 与独立结果审计。
- 同一 T=1280 矩阵计时：1/4/8 线程下 k=1 双侧 EIGS 约 0.166/0.102/0.093 秒；k=9 均约 0.17 秒。选择单线程多个独立样本以控制线程总数，未改变数值容差。

原始环境/基线日志：`validation/matlab_baseline_20261009.txt`。线程计时日志：`matlab_benchmark_threads_20261009.txt`。一次先以 `-singleCompThread` 启动、再尝试增加线程的计时调用报错，已改用普通启动后限制线程；这不是模拟失败，失败日志也已保留。

正式调度实际墙钟时间：paper **{executions['paper']['wallSeconds']:.2f} 秒**，stress **{executions['stress']['wallSeconds']:.2f} 秒**。二者并行启动，不能相加作为整体等待时间；这些值不含前期代码核验和后期图表/审计。每个结果目录中的 `EXECUTION_*.json` 保存实际时间戳。

## 3. MATLAB 原生验证证据

基线 10 组原生自检真实执行并通过；修订版为 **11 组通过**，新增单条 CSV 导出回归。日志：`matlab_selftest_final_20261009.txt`；MAT/TXT：`matlab_selftest.*`。

补充核验保存于 `matlab_extended_audit.json/.mat` 与 `matlab_extended_final_20261009.txt`：

- 显式 Y 公式比较，覆盖 h=1、h=T、h>T，最大误差 {extended['formulaMaxError']:.3g}；尺度变换最大谱误差 {extended['scaleMaxError']:.3g}。`estimate(Y)` 与 `estimate_gram(Y'*Y)` 一致。
- 18 个实际 lag 矩阵，T=80/256/640、纯噪声/有信号、h=1/12/24；分别求 k=1 与 k=9，并以完整 eig 为参照。全部确认 `info.method='eigs'`、无回退，最大误差 {max(x['maxError'] for x in extended['eigen']):.3g}。门槛和分支计数一致。
- Wishart 在 m=3、12 各 4,000 次，报告一阶和二阶矩、MCSE 与标准化偏差，最大绝对偏差 {max(abs(z) for row in extended['wishart'] for z in row['z']):.3f} 个 MCSE；m=0 返回零矩阵。
- direct/Bartlett 各 3,000 次小尺寸样本，比较均值、二阶矩、迹及经验分布；五项均值差最大 {max(abs(z) for z in extended['backends']['differenceZ']):.3f} 个合并 MCSE，最大经验 CDF 差 {max(extended['backends']['KS']):.3f}。同时核对含信号模型的解析 Gram 均值，不要求同 seed 逐元素相同。
- 6,000 条独立 AR(1) 路径核对初始/后期单位方差和 lag-one 协方差，最大绝对偏差 {max(abs(z) for z in extended['AR']['z']):.3f} 个 MCSE。模式正交、空因子与奇异 Gram 也已核验。
- 两尺寸、两案例、两校准方法、两 ridge 的串行/分块小实验：64 条记录的非耗时字段、全部路径和 maxima 完全相同。
- 独立边界调用核验 direct/Bartlett 在 d=1、m=0 与奇异情形，并故意令 EIGS 最大迭代数为 1，确认实际退回 full、保存原因且与 full eig 一致；见 `matlab_boundaries_fallback_20261009.txt` 和 `fallback_regression.mat`。

`checkcode` 实际执行过，记录的是风格/兼容建议、旧抑制注释与未使用局部变量等提示，不能写成“零提示”；未发现阻止执行的解析错误。后续实际原生测试和完整模拟是执行证据。

## 4. 真正部分中断、恢复和拒绝混用

`scripts/audit_resume.py` 启动真实 MATLAB 进程，等待落盘后 SIGKILL，仅终止其自行启动的审计进程。完整预算保持 B=79、N=24，没有用改小 N 模拟中断。

- 校准阶段：落盘 **3/79** 后终止，再运行相同配置恢复。
- 数据阶段：落盘 **2/24** 后终止，再运行相同配置恢复。
- 两次恢复后的非耗时记录字段、完整路径和 maxima 与完整基准完全一致；没有漏算/重复。
- 改变 alpha、`resume=false`、隔离源码副本追加注释，分别触发预期配置/已有目录/源码冲突拒绝。

证据：`validation/audits/resume/report.json`、中断前 checkpoint 和各阶段原生日志；正式结果目录未用于破坏性验收。

## 5. 完整实验及输出完整性

{table(['profile','状态','数据样本数','replicates 行','summary 行','lag_paths 行','校准 draws'],counts)}

smoke：T=40，7 案例，N=5，B=39；仅流程验证。paper：T=160/320/640/1280，原四组模式尺寸，P1–P3，每组 N=100，每尺寸 actual B=999。stress：T=80/160，原两组模式尺寸，N0/W0/W1/S1/S2，每组 N=200，每尺寸 actual 和独立 lag GOE 各 B=999。均 H=24、rbar=8、pairTol=0.10、alpha=0.05、sigma²=1，cal/infl 使用同一数据及谱。

实际输出位于 `results/smoke_codex_v1`、`results/paper_codex_v1`、`results/stress_codex_v1`。保留 configuration、校准/数据 checkpoint、work units、完整结果 MAT、全部 CSV、运行元信息。MAT 顶层变量均为 `bundle`。正式实验没有丢弃 terminal、低准确率或压力样本，没有触及 rbar 的决策前缀，也没有退化输入。

独立 Python 审计从 CSV 重算全 N 准确率、低估/高估率、状态条件分母、均值/SD/MCSE和配对差；逐个检查种子、唯一键、每条 H 行、一次 isStop、首次接受、terminal 最小值、全 lag gate 和停止后诊断。直接核对 MAT 的记录/汇总/配对字段，并从 MAT 比率复核计数。对保存 maxima 重算不插值分位数、floor、两个 ridge、方法标签与交换性上界。三个 `OUTPUT_AUDIT.json` 全部 PASS。

## 6. 正式数值精度与近边界复查

paper 中实际使用 EIGS 的 lag 求谱共 **{audits['paper']['eigsLagSolves']:,}** 次；每次包含上下两侧。三个 profile 总回退数均为 **0**。T≤192 依原配置使用 full eig，压力设计全部属于该范围。记录的最大归一化残差为 {audits['paper']['maxEigenResidual']:.3g}。

在使用 EIGS 的正文记录中，选择距离 gate、活跃比率最小差及配对容差最近的三个真实数据样本，又选取 T=320/640/1280 上实际 order statistic 对应的三个校准样本；重新按原 seed 生成并保存 Q，逐 lag 使用完整 eig 复算。

- 6 个样本最大特征值差：**{maxError:.3g}**。
- 两种 ridge 的最终秩、停止 lag、状态和所有分支计数均一致；校准 maxima 也一致至误差容限内。
- EIGS 子集最小 gate 距离 {numerical['closestGateDistance']:.3g}，最小活跃比率差 {numerical['closestActiveRatioGap']:.3g}，最小配对距离 {numerical['closestPairDistance']:.3g}，均远大于观察到的谱误差。

证据：`results/paper_codex_v1/numerical_rechecks/`，包括原 Q、seed、两种谱和 `report.json`。全正文（含 full eig）更小的比率差 {audits['paper']['minActiveRatioGap']:.3g} 不是 EIGS 误差的证据。

## 7. 正文结果

下表准确率和 MCSE 均以全部 100 次为分母；差值为 infl−cal，单位百分点（pp），MCSE 为同数据配对 MCSE。

{table(['案例','T','cal 准确率','cal MCSE','infl 准确率','infl MCSE','差值 pp','配对 MCSE pp'],paperRows)}

P1 在 T=160 的错误全部是低估，cal/infl 为 48%/52%；其 terminal 比例均为 63%。T=1280 时 P1/P2/P3 均是两种 ridge 各 100/100 正确，但仍分别有 5%/2%/3% terminal；terminal 返回可以正确，不能只统计 accepted 子样本。P1 cal 的平均停止 lag 从 20.20 降至 11.47。

infl 没有在正文中显示统一优势：T=160 的 P2 准确率降低 9 个百分点，配对 MCSE 约 2.88 pp；T=640 的 P2 降低 2 pp，配对 MCSE 约 1.41 pp。样本中的 100% 不等于总体正确率已知为 1；100/100 的 Wilson 95% 区间约为 [96.30%,100%]。

## 8. 压力结果、校准与识别

{table(['案例','T','actual/cal','actual/infl','GOE/cal','GOE/infl'],stressRows)}

N0 的 actual/cal 全 H 门槛事件在两个 T 上均为 9/200=4.5%；actual/infl 为 0/200。GOE/cal 分别为 15/200=7.5%、19/200=9.5%；但 N0 四种设置最终估计全为零。GOE 模型不匹配，不能赋予实际窗口校准的保证。

W0 的 actual 两种 ridge 最终准确率均 100%，但 cal 全扫描 gate 率为 57.0%/53.5%。W0 含弱因子，不能套用纯噪声门槛的 5% 结论；最终秩与任一 lag 开门是不同事件。

W1 的总体首个接受点 h=9、计数 1，而目标为 0，识别条件失败；actual/infl 比 cal 提高 10.5/11.5 pp，配对 MCSE 2.17/2.26 pp。S2 的总体 h=3 就错误接受计数 1，目标为 2；本次实际准确率均为零，不能把这个现象只归咎于 ridge。

S1 总体首个正确接受点 h=12、计数 3，识别条件满足；有限样本仍严重低估。T=160 actual/cal 为 17.0%，infl 为 5.5%，差 −11.5 pp、配对 MCSE 2.26 pp。这符合需要单独报告的强度悬殊/有限样本比率压力现象；没有因此删除案例或调整方法。

P1/P2/P3 的总体首个接受 lag 分别为 9/10/10；N0/W0 为 1，S1 为 12。每个案例的完整总体路径和识别间隔均在 `identification_audit.csv` / `theory_paths.csv`。

以下均 B=999、alpha=0.05、k=950；q 已在 log-score 尺度，不再乘 T^(-2/3)：

{table(['profile','T','方法','k','q','cCal','cInfl'],calibrationRows)}

所有这些经验率和通常 MCSE 都条件于一次共享校准批次。交换性上界对校准与新样本共同取概率；本次没有把共享校准的数据行误当成多个独立外层校准批次。本设计没有独立重复整个校准+评估的外层批次，不报告无条件校准不确定性的估计。匹配 N0 未见需要启动额外外层诊断的可疑偏差。

## 9. 图表与复现入口

`Plot_LogER_Results.m` 从保存的 MAT 生成四套图，各有 PDF/PNG：

- `results/paper_codex_v1/figures/paper_accuracy.*`：P1–P3 随 T 的准确率，两种 ridge，点态条件 95% Wilson 区间。
- `results/paper_codex_v1/figures/paper_diagnostics.*`：低估/高估、accepted/terminal、平均停止 lag；停止误差线是一个 MCSE。
- `results/stress_codex_v1/figures/stress_accuracy.*`：五个压力案例、两种校准、两种 ridge，明确标记识别失败案例。
- `results/stress_codex_v1/figures/stress_noise_events.*`：N0 全扫描 gate 与最终正秩事件的区别。

`plot_summary_with_wilson.csv` 和 `FIGURE_NOTES.txt` 保留绘图数值与解释。图像经过实际查看。无图形加速硬件的 MATLAB 提示没有阻止导出。核心模拟不依赖 GPU。新增绘图需要 R2020a+，只实测了 R2026a；没有扩大旧 R2018a 兼容性声明。

在项目根目录完整复现/恢复：

```bash
matlab -batch "maxNumCompThreads(1); report=Run_SelfTests(); assert(report.passed);"
matlab -batch "maxNumCompThreads(1); addpath('tests'); report=Test_LogER_Audit(); assert(report.passed);"
matlab -batch "maxNumCompThreads(1); Run_LogER('smoke',struct('outputDir',fullfile(pwd,'results','smoke_codex_v1')));"
python3 scripts/run_full_experiments.py paper --workers 16
python3 scripts/run_full_experiments.py stress --workers 8
validation/.venv/bin/python scripts/audit_outputs.py results/smoke_codex_v1 results/paper_codex_v1 results/stress_codex_v1
matlab -batch "maxNumCompThreads(1); Audit_LogER_Numerical_Results(fullfile(pwd,'results','paper_codex_v1')); Plot_LogER_Results();"
```

从归档解压后，先进入 `loger_project` 并准备 MATLAB/Python；独立 Python 审计需按 `docs/CODEX_SIMULATION_RUNBOOK_ZH.md` 安装 NumPy/SciPy。归档不包含机器相关的 `.venv`。同目录相同配置/源码允许续跑；新的独立实验使用新的 `--tag`。完整运行、锁、分块合并、源码冲突与仅重绘说明见该运行手册。

## 10. 证据边界与验收

本次没有提供论文源文件/原文，因此没有声称逐式检查论文，也没有修改论文。已核对的是交接文件、中文手册与实际代码。本实验不证明一般一致性、两侧 T^(-2/3) 边缘速率、plug-in 速率或在识别失败案例下的保证。目标是强因子数，不能当作全部 CP rank；未扩展到非 Gaussian、非正交或相关异方差噪声。

- [x] MATLAB 原生执行、环境、日志与补充测试证据齐全。
- [x] 统计定义未被静默修改；失败与修复有记录。
- [x] 实际 EIGS、k=1/k=9/full、强制回退和正式近边界样本已核验。
- [x] 校准和数据真正未完成 checkpoint 的恢复、配置/源码冲突已核验。
- [x] 完整记录包括 terminal，N/B/唯一键/种子/路径/校准/汇总全部一致。
- [x] 默认 smoke、paper、stress 全部完成，没有 PARTIAL/BLOCKED 项。
- [x] 四套真实结果图及 PDF/PNG、条件区间、压力案例解释已交付。
- [x] 基线历史记录保留，修订代码、源码快照、校验清单、原始结果和复现说明可追溯。
"""
    (V/'MATLAB_VALIDATION_REPORT.md').write_text(text)
    status={'date':'2026-10-09','codeVersion':'loger-1.1.0','status':'COMPLETE',
            'matlab':'26.1.0.3203278 (R2026a)','selftestGroups':11,'extendedAudit':'PASS',
            'truePartialResume':'PASS','numericalRechecks':'PASS','profiles':audits,
            'paperSourceChecked':False,'historicalDeliveryStatusPreserved':True}
    (V/'revision_status_20261009.json').write_text(json.dumps(status,indent=2)+'\n')
    print('Wrote complete MATLAB validation report and dated revision status.')

if __name__=='__main__':
    main()
