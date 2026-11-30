function Run_LogER_WorkUnit(outputDir,phase,s,c,first,last,method)
%RUN_LOGER_WORKUNIT One exclusive checkpoint, with original global indices.
% This changes scheduling only. Never slice cfg.T_values or cfg.cases.
maxNumCompThreads(1);
S=load(fullfile(outputDir,'configuration.mat'),'bundle'); cfg=S.bundle.cfg;
signature=loger.run_signature(cfg);
assert(isequaln(signature,S.bundle.signature),'loger:ConfigurationMismatch','Source changed.');
assert(ismember(phase,{'calibration','data'}));
if strcmp(phase,'calibration'), budget=cfg.nCal; else, budget=cfg.nRep; end
validateattributes(first,{'numeric'},{'integer','scalar','>=',1,'<=',budget});
validateattributes(last,{'numeric'},{'integer','scalar','>=',first,'<=',budget});
folder=fullfile(outputDir,'work_units',phase);
name=sprintf('%s_s%d_c%d_%s_%04d_%04d.mat',phase,s,c,method,first,last);
filename=fullfile(folder,name);
bundle=struct('signature',signature,'phase',phase,'sizeId',s,'caseId',c, ...
    'method',method,'first',first,'last',last,'done',false(1,budget));
if strcmp(phase,'calibration')
    bundle.M=NaN(cfg.nCal,1); bundle.seconds=zeros(cfg.nCal,1);
    bundle.fallbacks=zeros(cfg.nCal,1); bundle.diagnostics=cell(cfg.nCal,1);
else
    bundle.records=cell(1,cfg.nRep); bundle.paths=cell(1,cfg.nRep);
    bundle.spectra=cell(1,cfg.nRep); calibrations=cell(size(cfg.calibrationMethods));
    for m=1:numel(calibrations)
        f=fullfile(outputDir,sprintf('calibration_%s_s%d.mat',cfg.calibrationMethods{m},s));
        A=load(f,'bundle');
        assert(isequaln(A.bundle.signature,signature) && isfield(A.bundle,'cal'));
        calibrations{m}=A.bundle.cal;
    end
end
if exist(filename,'file')
    prior=load(filename,'bundle');
    assert(isequaln(prior.bundle.signature,signature)); bundle=prior.bundle;
end
for rep=first:last
    if bundle.done(rep), continue; end
    if strcmp(phase,'calibration')
        [bundle.M(rep),bundle.seconds(rep),bundle.fallbacks(rep),bundle.diagnostics{rep}]= ...
            loger.calibration_draw(cfg,s,method,rep);
    else
        [bundle.records{rep},bundle.paths{rep},sp]=loger.data_rep(cfg,s,c,rep,calibrations);
        if cfg.saveSpectra, bundle.spectra{rep}=sp; end
    end
    bundle.done(rep)=true;
    if mod(rep-first+1,cfg.checkpointEvery)==0 || rep==last
        loger.save_atomic(filename,bundle);
        fprintf('%s s%d c%d %s %d/%d\n',phase,s,c,method,rep,last);
    end
end
end
