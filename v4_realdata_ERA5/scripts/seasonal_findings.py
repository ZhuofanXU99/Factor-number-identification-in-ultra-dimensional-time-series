"""Concise conclusions from completed seasonal production artifacts."""
import csv
import json
from pathlib import Path

SEASONS = ('MAM', 'JJA', 'SON', 'DJF')
METHODS = {'cpca_ls': 'cPCA+LS', 'hope': 'cPCA+HOPE', 'eof': 'EOF'}


def read_csv(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def table(headers, rows):
    return '\n'.join(['| ' + ' | '.join(headers) + ' |',
                      '| ' + ' | '.join(['---'] * len(headers)) + ' |'] +
                     ['| ' + ' | '.join(map(str, row)) + ' |' for row in rows])


def completed_seasons(root):
    result = []
    for name in SEASONS:
        folder = Path(root) / 'results' / name
        path = folder / 'run_manifest.json'
        if not path.exists():
            continue
        manifest = json.loads(path.read_text())
        if manifest.get('status') != 'COMPLETE':
            continue
        result.append({'name': name, 'manifest': manifest,
                       'rank': json.loads((folder/'rank_diagnostics.json').read_text())['rank'],
                       'metrics': read_csv(folder/'reconstruction_metrics.csv'),
                       'layers': read_csv(folder/'reconstruction_by_level.csv')})
    return result


def findings(root):
    seasons = completed_seasons(root)
    if not seasons:
        return []
    lines = ['### 已完成季节的核心结论与固定 rank 比较',
             '下表均为去除确定性背景后的面积加权、样本内异常重建 R²。固定 rank 由预设 r<6 规则触发；表中较高 R² 不能直接证明预测更准，也没有据此重新选择 Log-ER rank。']
    rows = []
    for season in seasons:
        rank = int(season['rank']['rs'])
        by_key = {(int(x['rank']), x['algorithm']): x for x in season['metrics']}
        for r in sorted({int(x['rank']) for x in season['metrics']}):
            values = []
            for method in METHODS:
                item = by_key.get((r, method))
                if item is None:
                    values.append('无结果')
                elif item['status'] == 'SUCCESS':
                    values.append(f"{float(item['weighted_R2']):.4f}")
                elif item['status'] == 'SKIPPED_FIXED_RANK':
                    values.append('按方案跳过')
                else:
                    values.append(item['status'])
            rows.append([season['name'], str(r) + ('（自动）' if r == rank else '（固定）'), *values])
    lines += [table(['季节', 'rank', 'cPCA+LS', 'cPCA+HOPE', 'EOF'], rows)]
    for season in seasons:
        name, rr = season['name'], season['rank']
        rank = int(rr['rs'])
        auto = {x['algorithm']: x for x in season['metrics'] if x['rank_source'] == 'Log-ER'}
        lines += [f"**{name}：自动 r={rank}，状态 {rr['status']}，停止 lag={rr['stopLag']}，正/负分支={rr['count_plus']}/{rr['count_minus']}。**" +
                  ('扫描到最大 lag 后终止，尚未满足配对接受条件；不能把该值解释为已确认的物理因子数。' if rr['status'] == 'terminal' else '')]
        h = auto.get('hope')
        if h and h['status'] == 'SUCCESS':
            lines += [f"{name} 的 HOPE 在 {int(h['iterations'])} 次迭代后收敛，异常 R²={float(h['weighted_R2']):.4f}。收敛只说明满足算法停止条件，重建表现仍需与同窗口的 LS、EOF 实测比较。"]
        elif h:
            lines += [f"{name} 的 HOPE 状态为 {h['status']}；不将其诊断值当作成功模型的性能。"]
        for method in ('cpca_ls', 'eof'):
            good = [x for x in season['metrics'] if x['algorithm'] == method and x['status'] == 'SUCCESS']
            base = auto.get(method)
            if not good or not base or base['status'] != 'SUCCESS':
                continue
            last = max(good, key=lambda x: int(x['rank']))
            if int(last['rank']) > rank:
                gain = float(last['weighted_R2']) - float(base['weighted_R2'])
                lines += [f"{name} / {METHODS[method]} 从 r={rank} 到 r={last['rank']}，异常 R² 从 {float(base['weighted_R2']):.4f} 提升到 {float(last['weighted_R2']):.4f}（增加 {gain:.4f}）；加回背景后的总 R²={float(last['weighted_R2_with_background']):.4f}。这表明更大的表示空间可以保留更多季内异常。"]
            for selected in sorted({rank, int(last['rank'])}):
                levels = [x for x in season['layers'] if x['algorithm'] == method and
                          int(x['rank']) == selected and x['status'] == 'SUCCESS']
                if levels:
                    low = min(levels, key=lambda x: float(x['weighted_R2']))
                    high = max(levels, key=lambda x: float(x['weighted_R2']))
                    lines += [f"{name} / {METHODS[method]} / r={selected}：逐层 R² 最低在 {low['pressure_hpa']} hPa（{float(low['weighted_R2']):.4f}），最高在 {high['pressure_hpa']} hPa（{float(high['weighted_R2']):.4f}）。解释空间分量时需同时检查这些垂直层差异，不能仅看全区域平均。"]
    lines += ['同 rank 的 CP 与 EOF 约束不同：CP 分量是纬度、经度、压力向量的外积；EOF 允许完整三维载荷。CP 各层水平形态只能缩放或翻号，跨层相关接近 ±1 是结构约束，不能独立证明大气的垂直相干。EOF 的样本内优势也不能直接解释为更高的物理可信度。',
              '各季独立拟合；相同的 rank 或分量编号不代表跨季同一个模态。空间载荷与时间系数应联合阅读，MAM 的 2025 年 4–5 月和 2026 年 3 月在时间图中分段，不跨缺口连线或构造 lag pair。具体地图和系数极值见详细综述中的对应季节章节。']
    return lines
