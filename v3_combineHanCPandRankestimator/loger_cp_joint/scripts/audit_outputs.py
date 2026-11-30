#!/usr/bin/env python3
"""Independent CSV audit (Python standard library; does not simulate data)."""
import csv, json, math, statistics, sys
from collections import defaultdict, Counter
from pathlib import Path

def read(p):
    with p.open(newline='') as f: return list(csv.DictReader(f))
def close(a,b):
    assert math.isclose(float(a),float(b),rel_tol=2e-12,abs_tol=2e-10),(a,b)
def audit(folder):
    root=Path(folder).resolve(); x=read(root/'joint_trials.csv'); su=read(root/'summary.csv')
    assert len({(r['jobId'],r['policy'],r['algorithm']) for r in x})==len(x)
    groups=defaultdict(list)
    for r in x:
        assert r['status'] in ['ok','nonconverged'],r
        for m in ['signalHS','covHS','angle','lagHS','signalHSRel','covHSRel']:
            assert math.isfinite(float(r[m])) and float(r[m])>=0
        if r['fitRank']!=r['trueRank']:
            assert float(r['angle'])==1 and math.isnan(float(r['angleMatched']))
        groups[r['setting'],r['policy'],r['algorithm']].append(r)
    for s in su:
        g=groups[s['setting'],s['policy'],s['algorithm']]
        assert len(g)==int(s['N'])
        assert sum(r['status']=='nonconverged' for r in g)==int(s['nonconvergedN'])
        for m in ['signalHS','covHS','angle','lagHS','signalHSRel','covHSRel']:
            vals=[float(r[m]) for r in g]
            close(statistics.mean(vals),s[m+'Mean'])
            if len(vals)>1: close(statistics.stdev(vals)/math.sqrt(len(vals)),s[m+'MCSE'])
    ids={r['jobId'] for r in x}; out={'status':'PASS','datasets':len(ids),'metricRows':len(x),
        'failedRows':0,'nonconvergedRows':sum(r['status']=='nonconverged' for r in x)}
    if (root/'rank_trials.csv').exists():
        ids={r['jobId'] for r in x if r['family']=='uhd'}
        ranks=read(root/'rank_trials.csv'); paths=read(root/'rank_paths.csv'); paired=read(root/'paired_vs_oracle.csv')
        assert len(ranks)==2*len(ids)
        assert len(paired)==4*len(ids)
        rr={(r['jobId'],r['variant']):r for r in ranks}
        fits={(r['jobId'],r['policy'],r['algorithm']):r for r in x}
        for r in ranks:
            for alg in ['cpca','hope']:
                row=fits[r['jobId'],'loger_'+r['variant'],alg]
                assert int(row['fitRank'])==int(r['rs'])
                assert int(r['correct'])==int(r['rs']==r['trueRank'])
        pg=defaultdict(list)
        for p in paths: pg[p['jobId'],p['variant']].append(p)
        for key,pp in pg.items():
            rank=rr[key]; H=len(pp); stop=int(rank['stopLag'])
            assert [int(p['lag']) for p in pp]==list(range(1,H+1))
            accepted=[p for p in pp if p['pairAccepted']=='1']
            if accepted:
                assert stop==int(accepted[0]['lag']) and rank['status']=='accepted'
                assert int(rank['rs'])==int(accepted[0]['rPlus'])==int(accepted[0]['rMinus'])
            else:
                assert stop==H and rank['status']=='terminal'
                a, b = int(pp[-1]['rPlus']), int(pp[-1]['rMinus'])
                mode = rank['rank_aggregation']
                assert int(rank['rs']) == {'min': min(a,b), 'avgceil': (a+b+1)//2, 'max': max(a,b)}[mode]
            assert sum(p['isStop']=='1' for p in pp)==1
        for r in paired:
            a=fits[r['jobId'],r['policy'],r['algorithm']]; b=fits[r['jobId'],'oracle',r['algorithm']]
            for m in ['signalHS','covHS','angle']:
                close(float(a[m])-float(b[m]),r[m+'PluginMinusOracle'])
                if r['rankCorrect']=='1': assert float(r[m+'PluginMinusOracle'])==0
        out['rankRows']=len(ranks);out['rankPathRows']=len(paths);out['pairedRows']=len(paired)
        out['accuracy']={v:sum(int(r['correct']) for r in ranks if r['variant']==v)/len(ids) for v in ['cal','infl']}
        # Count distinct fits, avoiding aliases such as oracle=fixed_R3.
        distinct={(r['jobId'],r['fitRank'],r['algorithm']):r for r in x}
        out['distinctFits']=len(distinct)
        out['distinctNonconvergedFits']=sum(r['status']=='nonconverged' for r in distinct.values())
    else:
        assert len(ids)==3000 and len(x)==6000
        old=read(root.parents[3]/'v2_HanCP/han_cp_reproduction/han_cp_reproduction/results/paper/trials.csv')
        legacy={r['seed']:r for r in old if r['group']=='2'}
        diffs=[abs(float(r['angleMatched'])-float(legacy[r['seed']][r['algorithm']])) for r in x]
        out['legacyMaxDifference']=max(diffs); assert max(diffs)<1e-6
    (root/'independent_audit.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2));return out
if __name__=='__main__':
    for folder in sys.argv[1:]: audit(folder)
