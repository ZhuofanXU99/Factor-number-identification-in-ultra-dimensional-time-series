#!/usr/bin/env python3
"""Incremental delivery: code/docs/results/logs, no dependencies/huge raw blocks."""
from pathlib import Path
import zipfile
root=Path(__file__).resolve().parents[1];target=root.parent/'loger_cp_joint_calibrated.zip'
with zipfile.ZipFile(target,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
 for p in sorted(root.rglob('*')):
  if not p.is_file():continue
  rel=p.relative_to(root)
  if any(x in rel.parts for x in ['data','__pycache__','baseline_pilot']):continue
  if p.suffix in ['.bin','.tmp','.zip']:continue
  z.write(p,'loger_cp_joint/'+str(rel))
print(target)
