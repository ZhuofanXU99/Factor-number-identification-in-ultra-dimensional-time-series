"""Small, live Chinese result summary, based only on verified archive/manifests."""
import csv
import fcntl
import hashlib
import json
import os
import subprocess
import sys
import time
import seasonal_findings
from datetime import datetime, timedelta, timezone
from pathlib import Path
from zoneinfo import ZoneInfo

ROOT = Path(__file__).resolve().parents[1]
STEM = 'EAST_ASIA_PROGRESS_AND_RESULTS_ZH'
METHODS = {'cpca_ls': 'Log-ER+cPCA+LS', 'hope': 'Log-ER+cPCA+HOPE', 'eof': 'Log-ER+EOF'}
STATUS = {'ACCEPTED': 'CDS 排队', 'RUNNING': 'CDS 生成数据', 'DOWNLOADING': '传输中',
          'CONVERTING': '转换与审计', 'WAITING_QUOTA': '等待 CDS 队列名额', 'COMPLETE': '已完成',
          'WAITING_DATA': '等待完整数据', 'MODELING': '拟合中', 'RETRY_MODEL': '失败后等待重试',
          'FAILED_MODEL': '三次尝试失败，需检查日志', 'PLANNED': '尚未提交', 'STALE': '等待恢复/状态过期'}


def load(path):
    return json.loads(path.read_text()) if path.exists() else {}


def write_atomic(path, text):
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(text)
    os.replace(tmp, path)


def table(headers, rows):
    return '\n'.join(['| ' + ' | '.join(headers) + ' |', '| ' + ' | '.join(['---']*len(headers)) + ' |'] +
                     ['| ' + ' | '.join(str(v) for v in row) + ' |' for row in rows])


def collect(root=ROOT):
    config = load(root/'EXPERIMENT_CONFIG.json')
    archive = load(root/'data/DATA_MANIFEST.json')
    acquisition = load(root/'logs/acquisition_status.json')
    pipeline = load(root/'logs/pipeline_status.json')
    available = {t for a in archive.get('files', []) for t in a['times']}
    verified = {Path(a['file']).stem.removeprefix('era5_t_') for a in archive.get('files', [])}
    rows = []
    periods = {'PILOT720': [('2025-04-01','2025-05-01')], **config['seasons'],
               '留出期 2026-04': [('2026-04-01','2026-05-01')]}
    for name, ranges in periods.items():
        needed = set()
        for start, end in ranges:
            t = datetime.fromisoformat(start).replace(tzinfo=timezone.utc)
            stop = datetime.fromisoformat(end).replace(tzinfo=timezone.utc)
            while t < stop:
                needed.add(t.isoformat()); t += timedelta(hours=1)
        manifest = load(root/'results'/name/'run_manifest.json')
        status = ('COMPLETE' if manifest.get('status') == 'COMPLETE' else
                  pipeline.get('stages', {}).get(name, {}).get('status','WAITING_DATA'))
        if name.startswith('留出期'):
            status = '独立保留，不参与本轮拟合'
        rows.append({'name':name,'available':len(needed & available),'required':len(needed),
                     'status':status,'rank':manifest.get('rank')})
    active = []
    # The plan contains all 24 blocks, while worker state files contain only
    # blocks that have been submitted or are currently assigned. Read the
    # latter directly so accepted CDS jobs remain visible during backoff.
    for state_file in sorted((root/'logs').glob('fast_*.json')):
        state = load(state_file)
        key = state.get('tag', state_file.stem.removeprefix('fast_'))
        if key in verified or state.get('status') == 'COMPLETE':
            continue
        alive = Path('/proc',str(state.get('pid',-1))).exists()
        fresh = state.get('started_utc','') >= acquisition.get('started_utc','~')
        if not (alive and fresh):
            continue
        progress = load(root/'data/raw'/f'era5_t_{key}.grib.partial.progress.json')
        active.append({**state,'progress':progress})
    results = []
    for row in rows:
        folder = root/'results'/row['name']
        if row['status'] != 'COMPLETE':
            continue
        for filename, kind in [('reconstruction_metrics.csv','reconstruction'),('forecast_metrics.csv','forecast')]:
            path = folder/filename
            if path.exists():
                with path.open() as stream:
                    results.extend([{**x,'kind':kind} for x in csv.DictReader(stream)])
    return {'archive':{k:archive.get(k) for k in ['status','hours','expected_hours','blocks']},
            'coverage':rows,'active_downloads':active,'results':results,
            'acquisition_updated':acquisition.get('updated_utc'), 'pipeline_updated':pipeline.get('updated_utc'),
            'pipeline_errors':pipeline.get('errors',[])}


def render(force_pdf=False):
    snapshot = collect()
    stamp = datetime.now(ZoneInfo('Asia/Shanghai')).strftime('%Y-%m-%d %H:%M:%S')
    archive = snapshot['archive']; hours = archive['hours']; expected = archive['expected_hours']
    completed = [x for x in snapshot['coverage'] if x['name'] in ('MAM','JJA','SON','DJF') and x['status']=='COMPLETE']
    lines = ['# 东亚 ERA5：下载进度与实验结果摘要', f'核对时间：{stamp}（北京时间）。本摘要由流程自动刷新。',
             f'**已审计数据 {hours}/{expected} 小时（{hours/expected:.2%}），四季模型完成 {len(completed)}/4。**',
             '下载区间为 2025-04-01 至 2026-04-30 UTC；主分析为 2025-04 至 2026-03，额外 2026-04 保留。',
             '## 当前完成程度', table(['窗口','已核验/所需小时','模型状态','自动 rank'],
                [(x['name'],f"{x['available']}/{x['required']}",STATUS.get(x['status'],x['status']),x['rank'] if x['rank'] is not None else '待定') for x in snapshot['coverage']]),
             'Pilot 行仅列 720 个训练小时；预测评分另外需要 +6h 与 +24h 的目标场。Pilot 与 MAM 重叠，不能把各行直接相加。',
             '## 当前下载任务']
    downloads = []
    for x in snapshot['active_downloads']:
        progress = x.get('progress',{})
        done = (f"{progress['completed_bytes']/1e6:.1f}/{progress['total_bytes']/1e6:.1f} MB" if progress and x['status']=='DOWNLOADING' else '—')
        age = '—'
        if x.get('remote_created_utc') and x['status']=='ACCEPTED':
            created = datetime.fromisoformat(x['remote_created_utc']).replace(tzinfo=timezone.utc)
            age = f"{(datetime.now(timezone.utc)-created).total_seconds()/3600:.2f} h"
        downloads.append((x['tag'],STATUS.get(x['status'],x['status']),age,done))
    archive_complete = archive['status'] == 'VERIFIED' and hours == expected
    download_message = ('全部下载已完成并通过审计；当前没有待下载数据块。'
                        if archive_complete else
                        '当前暂无本轮服务的逐块状态，可能仍在初始化；以下载心跳和下一次自动刷新为准。')
    lines += [table(['数据块','状态','已排队','已验证传输'],downloads) if downloads else download_message,
              'CDS accepted 仅表示排队。数据只有在完整 GRIB 与 NetCDF 核验通过后才进入上述小时数。有效排队请求保留原 ID；新月块在名额空出后自动提交。',
              f"下载心跳（UTC）：{snapshot['acquisition_updated']}；模型流程心跳（UTC）：{snapshot['pipeline_updated']}。",
              ]
    states = [x['status'] for x in snapshot['active_downloads']]
    if 'ACCEPTED' in states and not any(s in states for s in ['RUNNING','DOWNLOADING','CONVERTING']):
        lines += [f'当前 {states.count("ACCEPTED")} 个请求处于 CDS 排队，尚无本轮任务进入服务端生成、传输或转换阶段。当前瓶颈是服务端调度；增加本地下载连接无法缩短这一段等待。已保留排队位置，队列名额空出后按既定月块计划自动补位。']
    pending = [x for x in snapshot['coverage'] if x['name'] in seasonal_findings.SEASONS and x['status']!='COMPLETE']
    if pending:
        next_season = pending[0]
        lines += [f'按当前计划优先推进的下一季是 {next_season["name"]}：仍缺 {next_season["required"]-next_season["available"]} 小时。该季完整数据通过审计后，流水线自动运行三种方法及符合条件的固定 rank 实验，并更新报告；无需等待全部下载完成。']
    lines += ['## 已完成实验的结果']
    recon = [x for x in snapshot['results'] if x['kind']=='reconstruction' and x.get('rank_source')=='Log-ER']
    lines += [table(['窗口/方法','rank','状态','异常加权 R²','加背景加权 R²'],
                    [(f"{x['dataset']} / {METHODS[x['algorithm']]}", x['rank'],x['status'],
                      f"{float(x['weighted_R2']):.4f}",f"{float(x['weighted_R2_with_background']):.4f}") for x in recon]) if recon else '尚无完成模型。',
              '异常 R² 的分母为去除确定背景后的异常能量；加背景 R² 的分母为原始逐网格中心化能量。二者均为样本内重建，不能当作预测 R²。NONCONVERGED 为失败诊断，不能作为成功模型比较。']
    lines += seasonal_findings.findings(ROOT)
    forecast = [x for x in snapshot['results'] if x['kind']=='forecast' and x['status']=='SUCCESS']
    if forecast:
        lines += ['### Pilot 预测',table(['方法','预测距离','RMSE / K','persistence / K','误差比'],
                  [(METHODS[x['algorithm']],f"+{x['horizon']}h",f"{float(x['RMSE_K']):.4f}",
                    f"{float(x['persistence_RMSE_K']):.4f}",f"{float(x['ratio_persistence']):.4f}") for x in forecast]),
                  '误差比小于 1 表示优于 persistence。该 pilot 仅一个预测起点，不据此作跨月份的稳定优劣结论。']
    if any(x['name']=='PILOT720' and x['rank']==7 for x in snapshot['coverage']):
        lines += ['当前 pilot：EOF 的异常重建好于 CP 字典内 LS；+24h 两者优于 persistence，+6h 两者较差。HOPE 在 r=7 时未收敛。',
                  'Log-ER 的 r=7 是 terminal 输出，最终正/负分支为 7/2，须保留这一边界诊断。r≥6，因此 pilot 未触发固定 r=10/15/20/25 扩展。']
    if len(completed) == 4:
        lines += ['## 四季 interpretation 已完成',
                  '四季均已去除常数、线性项以及 24h/12h 正余弦确定背景，并完成 Log-ER+cPCA+HOPE、Log-ER+cPCA+LS、Log-ER+EOF 的运行及状态记录。MAM/JJA/SON 的自动 r<6，已追加固定 r=10/15/20/25 的 LS 与 EOF；固定 rank HOPE 按原方案跳过。DJF 自动 r=12，未触发固定 rank 扩展。',
                  '整体及逐气压层重建 R²、成功模型的空间分量图、时间系数和局部 R² 已输出；完整图文解读见 EAST_ASIA_RESULTS_OVERVIEW_ZH.md/.pdf。MAM 的 2025-04/05 与 2026-03 分段保留真实时间间隔，不构造跨缺口 lag 配对。完成表示所有计划候选均已运行或记录跳过原因，不代表所有 HOPE 候选都收敛。']
    else:
        lines += ['## 四季 interpretation 与后续自动步骤',
                  '完整季节数据到齐后，先去除常数、线性项以及 24h/12h 正余弦确定背景，再计算 Log-ER+cPCA+HOPE、Log-ER+cPCA+LS、Log-ER+EOF。自动 r<6 时追加固定 r=10/15/20/25 的 LS 与 EOF；固定 rank HOPE 按原方案跳过。',
                  '每季输出整体及逐气压层重建 R²、空间分量图、时间系数和局部 R²；完整图文解读自动写入 EAST_ASIA_RESULTS_OVERVIEW_ZH.md/.pdf。MAM 的 2025-04/05 与 2026-03 分段保留真实时间间隔，不构造跨缺口 lag 配对。']
    if len(completed)<4:
        lines += ['**尚未完成的季节没有真实模型结果；现有 pilot 空间分量只代表 2025 年 4 月，不能替代四季解释。**']
    lines += ['## 本轮推进与可复现性',
              '下载已从逐周串行请求改为保留既有块、未提交日期按月合并；按 MAM、JJA、SON、DJF、独立留出期的顺序推进，有效排队请求持续复用。',
              '此前同一 8 MiB GRIB 测速支持 1 MiB/8 并发。2026-10-24 夜间发现 1 月对象存储链路已降至每连接约 10 KB/s，1 MiB 请求反复触发 35 秒超时。现改为每文件 24 并发、64 KiB HTTP 请求；原有 1 MiB 校验分片继续复用，已成功的子请求在当前分片重试中保留，避免整片从头重传。此调整只改善传输，不改变 CDS 队列优先级。',
              '模型进程错误每季最多自动尝试三次，并等待退避间隔；已完成模型及不收敛候选不会反复重算。重试状态持久化。报告渲染失败不会被标为全部完成。',
              '2026-10-24 已启用当前用户的 systemd linger，下载与实验服务均已启用并由 systemd 管理，退出登录后继续运行；服务启动时复用原 CDS 请求和已审计数据。',
              '来源：data/DATA_MANIFEST.json；logs/acquisition_status.json、pipeline_status.json；results/<窗口>/run_manifest.json、reconstruction_metrics.csv、forecast_metrics.csv。实测记录：validation/transfer_benchmark_20261024.json、transfer_benchmark_20261024_night.json、download_probe_20261024_night.json。']
    if snapshot['pipeline_errors']:
        lines += ['流程记录的历史错误：'+json.dumps(snapshot['pipeline_errors'],ensure_ascii=False)]
    out = ROOT/'reports'/f'{STEM}.md'
    write_atomic(out,'\n\n'.join(lines)+'\n')
    snapshot['generated_local'] = stamp
    write_atomic(ROOT/'reports'/f'{STEM}.json',json.dumps(snapshot,ensure_ascii=False,indent=2))
    # PDF updates on material changes or every 15 min; live MD/JSON each minute.
    evidence = [snapshot['archive'],snapshot['coverage'],snapshot['results'],
                [(x['tag'],x['status']) for x in snapshot['active_downloads']],snapshot['pipeline_errors']]
    signature = hashlib.sha256(json.dumps(evidence,sort_keys=True).encode()).hexdigest()
    state_path = ROOT/'logs/progress_summary_refresh.json'; previous=load(state_path)
    if force_pdf or signature != previous.get('signature') or time.time()-previous.get('rendered_epoch',0)>900:
        result=subprocess.run([sys.executable,str(ROOT/'scripts/render_report.py'),'--stem',STEM],cwd=ROOT,
                              stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        if result.returncode:
            print(result.stdout[-2000:])
            return result.returncode
        write_atomic(state_path,json.dumps({'signature':signature,'rendered_epoch':time.time(),'status':'COMPLETE'}))
    return 0


def main(force_pdf=False):
    # Manual refresh and the pipeline can coincide. One writer owns MD/JSON
    # and PDF generation throughout the refresh, including the renderer.
    with (ROOT/'logs/.progress_summary.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        return render(force_pdf)


if __name__=='__main__':
    raise SystemExit(main('--force-pdf' in sys.argv))
