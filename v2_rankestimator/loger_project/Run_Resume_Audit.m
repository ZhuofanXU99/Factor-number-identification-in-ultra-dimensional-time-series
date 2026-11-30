function Run_Resume_Audit(mode,outputDir,referenceDir)
%RUN_RESUME_AUDIT Small fixed design used by actual process-kill checks.
maxNumCompThreads(1); cfg=loger.config('smoke');
cfg.T_values=64; cfg.dimensions=[12,14]; cfg.H=12; cfg.nCal=79; cfg.nRep=24;
catalog=loger.case_catalog(); cfg.cases=catalog([1,4]);
cfg.checkpointEvery=1; cfg.verbose=false; cfg.outputDir=outputDir;
switch mode
    case 'run'
        loger.run_experiment(cfg);
    case 'compare'
        A=load(fullfile(referenceDir,'experiment_results.mat'),'bundle');
        B=load(fullfile(outputDir,'experiment_results.mat'),'bundle');
        ignore={'generationSeconds','scanSpectralSeconds','auditSpectralSeconds'};
        assert(isequaln(rmfield(A.bundle.records,ignore),rmfield(B.bundle.records,ignore)));
        assert(isequaln(A.bundle.paths,B.bundle.paths));
        assert(isequal(A.bundle.calibrations.maxima,B.bundle.calibrations.maxima));
        fprintf('PASS: interrupted/resumed statistical fields, all paths and maxima identical.\n');
    case 'conflicts'
        bad=cfg; bad.alpha=.1; expect(bad,'loger:ConfigurationMismatch');
        bad=cfg; bad.resume=false; expect(bad,'loger:ExistingRun');
    case 'source_conflict'
        expect(cfg,'loger:ConfigurationMismatch');
    otherwise
        error('Unknown audit mode.');
end
end

function expect(cfg,id)
caught=false;
try, loger.run_experiment(cfg); catch err, caught=strcmp(err.identifier,id); end
assert(caught,'Expected configuration/source/resume conflict was not rejected.');
fprintf('PASS: rejected %s.\n',id);
end
