#!/usr/bin/env python3
"""Human-reviewable source and document manifest, including scripts/tests."""
from pathlib import Path
import hashlib
root=Path(__file__).resolve().parents[1]
files=[]
for folder in ['','+logercp','tests','scripts']:
 for p in (root/folder).glob('*'):
  if p.suffix in ['.m','.py','.md']: files.append(p)
for p in (root/'docs').glob('*'):
 if p.suffix in ['.md','.pdf']: files.append(p)
with (root/'SOURCE_SHA256SUMS.txt').open('w') as f:
 for p in sorted(files):f.write(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+str(p.relative_to(root))+'\n')
