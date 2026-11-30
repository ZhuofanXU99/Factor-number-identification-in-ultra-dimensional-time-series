function out = replay_path(path,old,rbar,pairTol,mode)
%REPLAY_PATH Validate archived diagnostics, then aggregate the actual stop.
% Full spectra are not reconstructed. Counts are independently checked from
% saved gates and ridge ratios; source provenance must also be checked.
if nargin<5, mode='max'; end
H=numel(path); assert(isequal([path.lag],1:H));
assert(sum([path.isStop])==1 && find([path.isStop])==old.stopLag);
assert(isequal(logical([path.usedForEstimation]),(1:H)<=old.stopLag));
assert(isequal(logical([path.postStopDiagnostic]),(1:H)>old.stopLag));
if strcmp(old.status,'degenerate_input')
    assert(old.rs==0); out=old; out.rank_aggregation=mode;
    out.estimator_version=loger.estimator_version(); out.count_plus=0; out.count_minus=0;
    return;
end
for h=1:H
    p=path(h);
    for edge={'Plus','Minus'}
        e=edge{1}; ratios=p.(['ratios',e]); score=p.(['score',e,'1']);
        assert(numel(ratios)==rbar && all(isfinite(ratios)) && all(ratios>0));
        if score<=old.cT, count=0; else, [~,count]=min(ratios); end
        assert(p.(['r',e])==count,'loger:ReplayCount','Gate/ratio disagrees with count.');
    end
    assert(p.pairAccepted==(p.chi<=pairTol));
    if p.rPlus~=p.rMinus, assert(isinf(p.chi) && ~p.pairAccepted); end
    if p.rPlus==0 && p.rMinus==0, assert(p.chi==0 && p.pairAccepted); end
    assert(p.boundHit==(p.rPlus==rbar || p.rMinus==rbar));
end
first=find([path.pairAccepted],1);
if isempty(first)
    assert(strcmp(old.status,'terminal') && old.stopLag==H);
else
    assert(strcmp(old.status,'accepted') && old.stopLag==first);
end
p=path(old.stopLag);
assert(old.rs==loger.aggregate_branches(p.rPlus,p.rMinus,'min'),'loger:LegacyMismatch','Legacy min mismatch.');
out=old; out.rs=loger.aggregate_branches(p.rPlus,p.rMinus,mode);
out.count_plus=p.rPlus; out.count_minus=p.rMinus;
out.accepted=strcmp(old.status,'accepted');
out.rank_aggregation=mode; out.estimator_version=loger.estimator_version();
assert(~out.accepted || p.rPlus==p.rMinus);
end
