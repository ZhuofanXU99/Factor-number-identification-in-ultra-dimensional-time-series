"""Small behavioral checks for causality and multi-step AR forecasting."""
import numpy as np
from score_backtest import fit_ar,predict,origins,HORIZONS

rng=np.random.default_rng(20261102)
F=np.zeros((500,3));F[0]=[1,2,3]
for t in range(1,len(F)):F[t]=[.8,.4,-.3]*F[t-1]+rng.normal(0,.1,3)
ar=fit_ar(F[:300],1,.001);oo=np.array([310,330,350]);pred=predict(ar,F,oo)
for i,o in enumerate(oo):
    z=(F[o]-ar['mu'])/ar['scale']
    for h in range(1,25):
        z=ar['beta'][:,0]+ar['beta'][:,1]*z
        if h in HORIZONS:np.testing.assert_allclose(pred[i,HORIZONS.index(h)],z*ar['scale']+ar['mu'],rtol=1e-13,atol=1e-13)
for p in [1,24]:
    ar=fit_ar(F[:300],p,.01)
    for o in oo:
        bad=F.copy();bad[o+1:]=rng.normal(1000,100,size=bad[o+1:].shape)
        np.testing.assert_array_equal(predict(ar,F,np.array([o])),predict(ar,bad,np.array([o])))
assert len(origins(1128,1464))==52
assert len(origins(960,1128))==24
print('PASS: recursive AR, future-data perturbation invariance, common origins')
