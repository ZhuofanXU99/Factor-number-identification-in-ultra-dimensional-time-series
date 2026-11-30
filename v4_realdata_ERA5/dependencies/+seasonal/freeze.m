function freeze(c)
out=rmfield(c,{'project','processedRoot'});out.estimator_version=loger.estimator_version();out.preprocessing='separate seasonal intercept + scaled linear + 24h/12h sine/cosine, p=6';out.coefficient_primary='Han Algorithm 2: tensor product of per-mode duals';out.coefficient_secondary='postfit-LS: joint CP dictionary least squares, explicitly separate';out.native_reconstruction_not_forecast=true;out.formal_results_require_projection_audit=true;
era5exp.json_write(fullfile(c.root,'FROZEN_CONFIG.json'),out);
fs=[dir(fullfile(c.root,'+seasonal','*.m'));dir(fullfile(c.root,'Run_ERA5_Seasonal.m'))];hash=struct();for j=1:numel(fs),name=strrep(fs(j).name,'.','_');hash.(name)=loger.file_sha256(fullfile(fs(j).folder,fs(j).name));end
era5exp.json_write(fullfile(c.root,'SOURCE_SIGNATURES.json'),hash);
end
