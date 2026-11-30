"""Record and verify the source files used without writing to old trees."""
from pathlib import Path
import hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
PARENT=ROOT.parent
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(2**20),b''):h.update(b)
    return h.hexdigest()
def files():
    v4=PARENT/'v4_realdata_ERA5';v5=PARENT/'v5_realdata_ERA5';v6=PARENT/'v6_rankestimator'
    out=list(v4.glob('+eastasia/*.m'))+list((v4/'dependencies').rglob('*.m'))
    out += [v6/p for p in ['er_branch.m','scan_method.m','loger_branch_v6.m','+erv6/goe_pool.m','goe_top2_mex.c','goe_top2_mex.mexa64']]
    for s in ['DJF','MAM','JJA','SON']:
        out += [v4/f'results/{s}/{p}' for p in ['prepared.mat','rank_diagnostics.json','rank_path.csv','run_manifest.json','reconstruction_metrics.csv']]
        out += [v5/f'results/{s}/upper_rank/{p}' for p in ['reconstruction_metrics.csv','run_manifest.json']]
    return sorted(set(out))
target=ROOT/'validation/source_manifest.json'
if len(sys.argv)>1 and sys.argv[1]=='verify':
    original=json.loads(target.read_text());changed=[p for p,h in original.items() if sha(Path(p))!=h]
    assert not changed,changed
    print(f'Source immutability PASS: {len(original)} files')
else:
    assert not target.exists(),'Do not overwrite initial source manifest'
    target.write_text(json.dumps({str(p):sha(p) for p in files()},indent=2)+'\n')
    print(target)
