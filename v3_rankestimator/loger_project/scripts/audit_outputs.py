#!/usr/bin/env python3
"""Independent CSV recomputation and MAT/CSV cross-checks (no simulations)."""
import argparse
import csv
import json
import math
from collections import defaultdict
from pathlib import Path
from statistics import mean, stdev
import numpy as np
from scipy.io import loadmat

ROOT = Path(__file__).resolve().parents[1]

def read(folder, name):
    with (folder / (name + '.csv')).open(newline='') as f:
        return list(csv.DictReader(f))

def val(r, key):
    return float(r[key]) if r[key] else math.nan

def close(a, b):
    assert (math.isnan(a) and math.isnan(b)) or math.isclose(a, b, rel_tol=2e-11, abs_tol=2e-12), (a, b)

def array(x):
    return [x] if isinstance(x, dict) else list(x)

def audit(folder):
    profile = folder.name.split('_')[0]
    design = {'smoke': (1,7,5,1,39), 'paper': (4,3,100,1,999), 'stress': (2,5,200,2,999)}
    ns, nc, N, nm, B = design[profile]
    rep = read(folder,'replicates'); summary = read(folder,'summary'); paired = read(folder,'paired_ridges')
    paths = read(folder,'lag_paths'); cal = read(folder,'calibration'); maxima = read(folder,'calibration_maxima')
    sizes = {'replicates': ns*nc*N*nm*2, 'summary': ns*nc*nm*2, 'paired_ridges': ns*nc*nm,
             'lag_paths': ns*nc*N*nm*2*24, 'calibration': ns*nm, 'calibration_maxima': ns*nm*B}
    for name, rows in [('replicates',rep),('summary',summary),('paired_ridges',paired),('lag_paths',paths),('calibration',cal),('calibration_maxima',maxima)]:
        assert len(rows)==sizes[name], (name,len(rows),sizes[name])
    groups=defaultdict(list); indexed={}; pindexed=defaultdict(list)
    for r in rep:
        key=(r['group'],r['rep'],r['calibration'],r['variant']); assert key not in indexed; indexed[key]=r
        groups[(r['group'],r['calibration'],r['variant'])].append(r)
        c,s=map(int,r['group'].split('.')); seed=20261008+100000000+(s-1)*1000000+c*10000+int(r['rep'])
        assert int(r['seed'])==seed
        rank=val(r,'rs'); target=val(r,'rStrong')
        assert val(r,'correct')==(rank==target) and val(r,'under')==(rank<target) and val(r,'over')==(rank>target)
    assert all(len(x)==N and len({r['rep'] for r in x})==N for x in groups.values())
    for s in summary:
        x=groups[(s['group'],s['calibration'],s['variant'])]
        acc=mean(val(r,'correct') for r in x)
        expected={'N':N,'accuracy':acc,'accuracyMCSE':math.sqrt(acc*(1-acc)/N)}
        for field, source in [('meanRank','rs'),('meanStop','stopLag'),('underRate','under'),('overRate','over'),
                              ('allBranchesCorrectRate','allBranchesCorrect'),('anyGateOpenRate','anyGateOpen'),('boundHitRate','boundHit')]:
            expected[field]=mean(val(r,source) for r in x)
        expected['sdRank']=stdev(val(r,'rs') for r in x); expected['sdStop']=stdev(val(r,'stopLag') for r in x)
        for status in ['accepted','terminal']:
            selected=[r for r in x if r['status']==status]
            expected[status+'N']=len(selected); expected[status+'Rate']=len(selected)/N
            expected[status+'Accuracy']=mean(val(r,'correct') for r in selected) if selected else math.nan
        expected['degenerateRate']=sum(r['status']=='degenerate_input' for r in x)/N
        for k,v in expected.items(): close(val(s,k),v)
        close(sum(val(s,k) for k in ['accuracy','underRate','overRate']),1)
        close(sum(val(s,k) for k in ['acceptedRate','terminalRate','degenerateRate']),1)
    for p in paired:
        a=sorted(groups[(p['group'],p['calibration'],'cal')],key=lambda r:int(r['rep']))
        b=sorted(groups[(p['group'],p['calibration'],'infl')],key=lambda r:int(r['rep']))
        assert [r['seed'] for r in a]==[r['seed'] for r in b]
        for source, delta, se in [('correct','accuracyInflMinusCal','pairedAccuracyMCSE'),('rs','meanRankInflMinusCal','pairedRankMCSE')]:
            diff=[val(y,source)-val(x,source) for x,y in zip(a,b)]
            close(val(p,delta),mean(diff)); close(val(p,se),stdev(diff)/math.sqrt(N))
    maxgroups=defaultdict(list)
    for r in maxima: maxgroups[(r['sizeId'],r['method'])].append(r)
    for c in cal:
        rows=maxgroups[(c['sizeId'],c['method'])]; assert len({r['draw'] for r in rows})==B
        T=val(c,'T'); alpha=val(c,'alpha'); k=math.ceil((B+1)*(1-alpha))
        q=sorted(val(r,'maximum') for r in rows)[k-1]; floor=T**(-2/3)/2
        inflation=math.log(math.log(T+math.exp(math.e))); cc=max(q,floor)
        for field,target in [('B',B),('orderIndex',k),('q',q),('floor',floor),('inflation',inflation),('cCal',cc),('cInfl',cc*inflation),('exchangeabilityBound',(B+1-k)/(B+1))]:
            close(val(c,field),target)
        assert val(c,'matchingNoiseModel')==(c['method']=='actual')
    for p in paths: pindexed[(p['group'],p['rep'],p['calibration'],p['variant'])].append(p)
    for key,x in pindexed.items():
        r=indexed[key]; x.sort(key=lambda p:int(p['lag'])); assert [int(p['lag']) for p in x]==list(range(1,25))
        stop=int(r['stopLag']); assert sum(int(p['isStop']) for p in x)==1
        for p in x:
            h=int(p['lag']); assert int(p['isStop'])==(h==stop)
            assert int(p['usedForEstimation'])==(h<=stop) and int(p['postStopDiagnostic'])==(h>stop)
            assert int(p['pairAccepted'])==(val(p,'chi')<=.1)
            assert (val(p,'rPlus')>0)==(val(p,'scorePlus1')>val(r,'cT'))
            assert (val(p,'rMinus')>0)==(val(p,'scoreMinus1')>val(r,'cT'))
        open_event=any(max(val(p,'scorePlus1'),val(p,'scoreMinus1'))>val(r,'cT') for p in x)
        assert val(r,'anyGateOpen')==open_event
        accepts=[int(p['lag']) for p in x if int(p['pairAccepted'])]
        if accepts:
            assert r['status']=='accepted' and stop==min(accepts) and val(r,'rs')==val(x[stop-1],'rPlus')
        else:
            assert r['status']=='terminal' and stop==24
            a, b = val(x[-1],'rPlus'), val(x[-1],'rMinus')
            mode = r['rank_aggregation']
            expected = {'min': min(a,b), 'avgceil': (a+b+1)//2, 'max': max(a,b)}[mode]
            assert val(r,'rs') == expected
    # All replicate fields and summary fields compared against native MAT.
    mat=loadmat(folder/'experiment_results.mat',simplify_cells=True)['bundle']
    for csvrows, matrows in [(rep,array(mat['records'])),(summary,array(mat['summary'])),(paired,array(mat['paired']))]:
        assert len(csvrows)==len(matrows)
        for r,m in zip(csvrows,matrows):
            for k,v in r.items():
                mv=m[k]
                if isinstance(mv,str): assert v==mv,(k,v,mv)
                elif np.size(mv)==0: assert v==''
                else: close(float(v),float(mv))
    min_gate=math.inf; min_ratio=math.inf
    for p in array(mat['paths']):
        key=(p['group'],str(p['rep']),p['calibration'],p['variant']); cT=val(indexed[key],'cT')
        for h in array(p['path']):
            min_gate=min(min_gate,abs(h['scorePlus1']-cT),abs(h['scoreMinus1']-cT))
            for side in ['Plus','Minus']:
                ratios=np.asarray(h['ratios'+side]); rank=h['r'+side]
                expected=0 if h['score'+side+'1']<=cT else int(np.argmin(ratios))+1
                assert rank==expected
                if rank:
                    ordered=np.sort(ratios); min_ratio=min(min_ratio,float(ordered[1]-ordered[0]))
    # Do not sum shared spectral times across ridge/calibration rows.
    unique_samples={ (r['group'],r['rep']):r for r in rep }
    fallback=sum(int(r['fallbackCount']) for r in unique_samples.values())+sum(int(c['fallbackCount']) for c in cal)
    eigs=sum(int(r['eigsCount']) for r in unique_samples.values())+sum(int(c['eigsCount']) for c in cal)
    report={'status':'PASS','profile':profile,'rows':sizes,'independentDataSamples':len(unique_samples),
            'fallbackCount':fallback,'eigsLagSolves':eigs,'minGateDistance':min_gate,'minActiveRatioGap':min_ratio,
            'maxEigenResidual':max([val(r,'maxEigenResidual') for r in rep]+[val(c,'maxResidual') for c in cal]),
            'MCSE_scope':'conditional on the shared calibration batch'}
    (folder/'OUTPUT_AUDIT.json').write_text(json.dumps(report,indent=2)); print(json.dumps(report),flush=True)
    return report

if __name__=='__main__':
    parser=argparse.ArgumentParser(); parser.add_argument('folders',nargs='+',type=Path)
    args=parser.parse_args()
    for folder in args.folders: audit(folder.resolve())
