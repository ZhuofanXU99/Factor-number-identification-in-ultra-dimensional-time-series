function audit = theory_path(a,phi,H,pairTol)
%THEORY_PATH Population branch counts, separately sorted positions and margins.
% a=beta.^2/(sqrt(2)*sigma2); this is not a finite-sample ridge calculation.
a=a(:); phi=phi(:); rs=sum(a>1);
t=struct('lag',0,'rPlus',0,'rMinus',0,'chi',Inf, ...
    'accepted',false,'wrongAccepted',false,'upper',[],'lowerMagnitude',[]);
path=repmat(t,1,H);
for h=1:H
    tp=a.*(1+phi.^h); tm=a.*(1-phi.^h);
    pp=tp(tp>1); mm=tm(tm>1);
    up=sort(pp+1./pp,'descend'); lo=sort(mm+1./mm,'descend');
    chi=Inf;
    if numel(up)==numel(lo)
        if isempty(up), chi=0; else, chi=max(abs(up-lo)); end
    end
    path(h)=struct('lag',h,'rPlus',numel(up),'rMinus',numel(lo), ...
        'chi',chi,'accepted',chi<=pairTol, ...
        'wrongAccepted',chi<=pairTol && numel(up)~=rs, ...
        'upper',up.','lowerMagnitude',lo.');
end
first=find([path.accepted],1);
if isempty(first), first=NaN; firstRank=NaN; else, firstRank=path(first).rPlus; end
audit=struct('rStrong',rs,'rTotal',numel(a),'path',path, ...
    'firstAcceptedLag',first,'firstAcceptedRank',firstRank, ...
    'identificationSatisfied',false,'hHit',NaN,'omegaPair',NaN, ...
    'boundaryStrength',any(a==1));
for hit=1:H
    p=path(hit);
    if p.rPlus~=rs || p.rMinus~=rs || ~(p.chi<pairTol), continue; end
    gaps=[pairTol,pairTol-p.chi];
    for h=1:hit-1
        q=path(h);
        if q.rPlus==q.rMinus && q.rPlus~=rs, gaps(end+1)=q.chi-pairTol; end %#ok<AGROW>
    end
    if min(gaps)>0
        audit.identificationSatisfied=~audit.boundaryStrength;
        audit.hHit=hit; audit.omegaPair=min(gaps)/2; break;
    end
end
end
