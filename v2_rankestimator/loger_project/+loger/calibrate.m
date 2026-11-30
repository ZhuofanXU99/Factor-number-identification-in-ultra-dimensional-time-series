function cal = calibrate(cfg,sizeId,method)
%CALIBRATE Independent joint-null maxima and log-scale order-statistic ridges.
% actual: one Gaussian time Gram matrix per draw, shared across all lags.
% goe_independent: H independent GOE matrices; labelled benchmark only.
loger.validate_config(cfg);
method=validatestring(method,{'actual','goe_independent'});
T=cfg.T_values(sizeId); dims=cfg.dimensions(sizeId,:); d=prod(dims);
H=cfg.H; B=cfg.nCal; signature=loger.run_signature(cfg);
checkpoint=fullfile(cfg.outputDir,sprintf('calibration_%s_s%d.mat',method,sizeId));
bundle=struct('signature',signature,'method',method,'sizeId',sizeId, ...
    'M',NaN(B,1),'seconds',zeros(B,1),'fallbacks',zeros(B,1),'diagnostics',{cell(B,1)});
if exist(checkpoint,'file')
    if ~cfg.resume, error('loger:ExistingRun','Choose a new outputDir for a fresh run.'); end
    prior=load(checkpoint,'bundle');
    if ~isfield(prior,'bundle') || ~isequaln(prior.bundle.signature,signature) || ...
            ~strcmp(prior.bundle.method,method) || prior.bundle.sizeId~=sizeId
        error('loger:CheckpointMismatch','Calibration configuration/source differs. Choose a new outputDir.');
    end
    bundle=prior.bundle;
end
oldRng=rng; cleanup=onCleanup(@()rng(oldRng)); %#ok<NASGU>
for b=1:B
    if isfinite(bundle.M(b)), continue; end
    [bundle.M(b),bundle.seconds(b),bundle.fallbacks(b),diagnostic]= ...
        loger.calibration_draw(cfg,sizeId,method,b);
    bundle.diagnostics{b}=diagnostic;
    if mod(b,cfg.checkpointEvery)==0 || b==B
        loger.save_atomic(checkpoint,bundle);
        if cfg.verbose, fprintf('Calibration %s, size %d: %d/%d\n',method,sizeId,b,B); end
    end
end
[q,k,bound]=loger.order_quantile(bundle.M,cfg.alpha); rv=loger.ridge_values(q,T);
diagnostics=[bundle.diagnostics{:}];
cal=struct('sizeId',sizeId,'T',T,'d',d,'H',H,'method',method, ...
    'B',B,'alpha',cfg.alpha,'orderIndex',k,'q',q,'exchangeabilityBound',bound, ...
    'floor',rv.floor,'inflation',rv.inflation,'cCal',rv.cCal,'cInfl',rv.cInfl, ...
    'matchingNoiseModel',strcmp(method,'actual'), ...
    'totalSeconds',sum(bundle.seconds),'fallbackCount',sum(bundle.fallbacks), ...
    'eigsCount',sum([diagnostics.eigsCount]), ...
    'maxResidual',max([diagnostics.maxResidual]), ...
    'fallbackReasons',strjoin(unique({diagnostics.fallbackReasons}),';'), ...
    'maxima',bundle.M);
bundle.cal=cal; loger.save_atomic(checkpoint,bundle);
end
