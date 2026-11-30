function result = run_experiment(cfg)
%RUN_EXPERIMENT Same-data ridge comparisons with resumable independent draws.
% Every lag is calculated once per sample; stopping decisions use only prefixes.
% Reusing a calibration across replicates gives MC errors conditional on it.
loger.validate_config(cfg); signature=loger.run_signature(cfg);
if ~exist(cfg.outputDir,'dir'), mkdir(cfg.outputDir); end
configFile=fullfile(cfg.outputDir,'configuration.mat');
if exist(configFile,'file')
    if ~cfg.resume, error('loger:ExistingRun','Use a new outputDir for a fresh run.'); end
    prior=load(configFile,'bundle');
    if ~isfield(prior,'bundle') || ~isequaln(prior.bundle.signature,signature)
        error('loger:ConfigurationMismatch','Configuration or package source changed. Choose a new outputDir.');
    end
end
metadata=struct('signature',signature,'cfg',cfg,'matlabVersion',version, ...
    'computer',computer,'date',datestr(now,30));
loger.save_atomic(configFile,metadata);
runTimer=tic;
oldRng=rng; cleanup=onCleanup(@()rng(oldRng)); %#ok<NASGU>
allRecords={}; allPaths={}; allSpectra={}; allTheory={}; allCal={};
for s=1:numel(cfg.T_values)
    T=cfg.T_values(s); dims=cfg.dimensions(s,:); d=prod(dims);
    calibrations=cell(1,numel(cfg.calibrationMethods));
    for m=1:numel(calibrations)
        calibrations{m}=loger.calibrate(cfg,s,cfg.calibrationMethods{m});
        allCal{end+1}=calibrations{m}; %#ok<AGROW>
    end
    for c=1:numel(cfg.cases)
        design=cfg.cases(c); group=sprintf('%d.%d',c,s);
        audit=loger.theory_path(design.a,design.phi,cfg.H,cfg.estimator.pairTol);
        allTheory{end+1}=struct('group',group,'caseName',design.name,'sizeId',s,'audit',audit); %#ok<AGROW>
        checkpoint=fullfile(cfg.outputDir,sprintf('data_c%d_s%d.mat',c,s));
        bundle=struct('signature',signature,'caseId',c,'sizeId',s,'done',false(1,cfg.nRep), ...
            'records',{cell(1,cfg.nRep)},'paths',{cell(1,cfg.nRep)},'spectra',{cell(1,cfg.nRep)});
        if exist(checkpoint,'file')
            if ~cfg.resume, error('loger:ExistingRun','Use a new outputDir for a fresh run.'); end
            prior=load(checkpoint,'bundle');
            if ~isfield(prior,'bundle') || ~isequaln(prior.bundle.signature,signature) || ...
                    prior.bundle.caseId~=c || prior.bundle.sizeId~=s
                error('loger:CheckpointMismatch','Data checkpoint differs from this run.');
            end
            bundle=prior.bundle;
        end
        for rep=1:cfg.nRep
            if bundle.done(rep), continue; end
            [bundle.records{rep},bundle.paths{rep},sp]= ...
                loger.data_rep(cfg,s,c,rep,calibrations);
            if cfg.saveSpectra, bundle.spectra{rep}=sp; end
            bundle.done(rep)=true;
            if mod(rep,cfg.checkpointEvery)==0 || rep==cfg.nRep
                loger.save_atomic(checkpoint,bundle);
                if cfg.verbose, fprintf('Group %s (%s): %d/%d\n',group,design.name,rep,cfg.nRep); end
            end
        end
        allRecords=[allRecords,bundle.records]; allPaths=[allPaths,bundle.paths]; %#ok<AGROW>
        if cfg.saveSpectra, allSpectra=[allSpectra,bundle.spectra]; end %#ok<AGROW>
    end
end
result=struct('cfg',cfg,'metadata',metadata,'records',[allRecords{:}], ...
    'paths',[allPaths{:}],'calibrations',[allCal{:}],'theory',[allTheory{:}], ...
    'spectra',{allSpectra});
result.metadata.invocationSeconds=toc(runTimer);
[result.summary,result.paired]=loger.summarize(result.records);
loger.save_atomic(fullfile(cfg.outputDir,'experiment_results.mat'),result);
loger.export_results(result);
if cfg.verbose, fprintf('Completed. Results: %s\n',cfg.outputDir); end
end
