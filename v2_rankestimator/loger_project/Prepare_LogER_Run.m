function cfg = Prepare_LogER_Run(profile,outputDir)
%PREPARE_LOGER_RUN Freeze the full design before independent MATLAB workers.
if isstruct(profile), cfg=profile; else, cfg=loger.config(profile); end
cfg.outputDir=outputDir; loger.validate_config(cfg);
signature=loger.run_signature(cfg);
filename=fullfile(outputDir,'configuration.mat');
if exist(filename,'file')
    prior=load(filename,'bundle');
    assert(isequaln(prior.bundle.signature,signature),'loger:ConfigurationMismatch', ...
        'Configuration or package source differs.');
    if ~strcmp(prior.bundle.cfg.outputDir,outputDir)
        % Relocating an archive must not write through the old absolute path.
        metadata=prior.bundle; metadata.cfg.outputDir=outputDir;
        loger.save_atomic(filename,metadata);
    end
else
    metadata=struct('signature',signature,'cfg',cfg,'matlabVersion',version, ...
        'computer',computer,'date',datestr(now,30));
    loger.save_atomic(filename,metadata);
end
end
