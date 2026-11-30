function [out,path] = scan_spectra(sp,cT,opts)
%SCAN_SPECTRA Apply the forward scan to cached edges; future lags are audits.
% Status: accepted, terminal (configured aggregation at H), or degenerate_input.
if nargin<3, opts=loger.options(); end
if ~isfield(opts,'rank_aggregation'), opts.rank_aggregation='max'; end
loger.validate_options(opts,sp.T);
validateattributes(cT,{'numeric'},{'scalar','real','finite','positive'});
H = sp.H;
template = struct('lag',0,'rPlus',0,'rMinus',0,'chi',Inf, ...
    'pairAccepted',false,'usedForEstimation',true,'isStop',false, ...
    'postStopDiagnostic',false,'boundHit',false, ...
    'scorePlus1',0,'scoreMinus1',0,'ratiosPlus',[],'ratiosMinus',[]);
path = repmat(template,1,H);
out = struct('rs',0,'stopLag',H,'status','terminal','accepted',false, ...
    'sigma2hat',sp.sigma2hat,'cT',cT,'gateMagnitude',2*exp(cT), ...
    'boundHit',false,'anyGateOpen',false,'scanSpectralSeconds',0, ...
    'auditSpectralSeconds',0,'fallbackCount',sp.fallbackCount, ...
    'eigsCount',sum(strcmp(sp.methods,'eigs')),'maxEigenResidual',0, ...
    'fallbackReasons','','rank_aggregation',opts.rank_aggregation, ...
    'estimator_version',loger.estimator_version(),'count_plus',0,'count_minus',0);
if isfield(sp,'eigenInfo') && ~isempty([sp.eigenInfo{:}])
    ei=[sp.eigenInfo{:}];
    out.maxEigenResidual=max([ei.maxResidual]);
    out.fallbackReasons=strjoin(unique({ei([ei.fallback]).reason}),';');
end
if sp.degenerate
    out.status='degenerate_input';
    for h=1:H, path(h).lag=h; end
    path(H).isStop=true;
    return;
end
for h=1:H
    [rp,ratp,Lp] = loger.count_branch(sp.upper(h,:),cT,opts.rbar);
    [rm,ratm,Lm] = loger.count_branch(sp.lowerMagnitude(h,:),cT,opts.rbar);
    chi = Inf;
    if rp==rm
        if rp==0, chi=0;
        else, chi=max(abs(sp.upper(h,1:rp)-sp.lowerMagnitude(h,1:rp))); end
    end
    p=template; p.lag=h; p.rPlus=rp; p.rMinus=rm; p.chi=chi;
    p.pairAccepted=chi<=opts.pairTol;
    p.boundHit=rp==opts.rbar || rm==opts.rbar;
    p.scorePlus1=Lp(1); p.scoreMinus1=Lm(1);
    p.ratiosPlus=ratp.'; p.ratiosMinus=ratm.';
    if ~out.accepted && p.pairAccepted
        out.accepted=true; out.status='accepted'; out.stopLag=h; out.rs=rp;
    end
    path(h)=p;
end
out.count_plus=path(out.stopLag).rPlus;
out.count_minus=path(out.stopLag).rMinus;
if ~out.accepted
    out.rs=loger.aggregate_branches(out.count_plus,out.count_minus,opts.rank_aggregation);
end
for h=1:H
    path(h).usedForEstimation=h<=out.stopLag;
    path(h).postStopDiagnostic=h>out.stopLag;
    path(h).isStop=h==out.stopLag;
end
out.boundHit=any([path(1:out.stopLag).boundHit]);
out.anyGateOpen=any([path.rPlus]>0 | [path.rMinus]>0);
out.scanSpectralSeconds=sum(sp.seconds(1:out.stopLag));
out.auditSpectralSeconds=sum(sp.seconds(out.stopLag+1:end));
end
