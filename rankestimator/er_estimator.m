function [out,path,sp] = er_estimator(Q,d,T,H,xi,runLength,opts)
%ER_ESTIMATOR Bilateral ER1/ER3 from ONE common time Gram Q=Y'*Y.
% [out,path,sp]=er_estimator(Q,d,T,H,xi,1) gives ER1; K=3 gives ER3.
% xi is the GOE first-ratio LOWER-tail threshold, not epsilon=1-xi.
% All H lag counts are returned; terminal aggregation is max.
root=fileparts(mfilename('fullpath'));addpath(fullfile(root,'dependencies'));
if nargin<6,runLength=1;end
if nargin<7,opts=struct('rbar',8,'pairTol',.10);end
assert(ismember(runLength,[1 3]),'Use runLength 1 or 3.');
op=loger.options();op.rbar=opts.rbar+runLength;
sp=loger.spectra_gram(Q,d,T,H,op);sp.lower=sp.lowerMagnitude;
cal=struct('erXi',xi,'logC',NaN);method=sprintf('er%d',runLength);
[out,path]=scan_method(sp,method,1,cal,opts.rbar,opts.pairTol);
end
