function [key,meta]=calibration_key(c,n)
ds=seasonal.design(n);fs={'seasonal.design','seasonal.project_gram','seasonal.build_gh','seasonal.null_draw','loger.edge_eigenvalues','loger.wishart_gram','loger.gamma_rand','loger.log_scores','loger.count_branch','loger.scan_spectra','loger.aggregate_branches'};hashes=struct();for j=1:numel(fs),hashes.(strrep(fs{j},'.','_'))=loger.file_sha256(which(fs{j}));end
meta=struct('version',c.version,'N',n,'d',c.d,'H',c.H,'rbar',c.rbar,'pairTol',c.pairTol,'design_sha256',seasonal.digest(ds.D),'Q_sha256',seasonal.digest(ds.Q),'noise','exact iid Gaussian Bartlett Wishart','scale','trace(K)/d/(N-p)','Bcal',c.Bcal,'Bcheck',c.Bcheck,'Bpilot',c.Bpilot,'alpha',c.alpha,'seed',c.seed,'sources',hashes);key=seasonal.digest(jsonencode(meta));
end
