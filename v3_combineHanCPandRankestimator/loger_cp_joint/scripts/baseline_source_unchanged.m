% Verify dependency package text still matches the already-validated sources.
root=fileparts(fileparts(mfilename('fullpath')));addpath(root);deps=Setup_LogER_CP();
s=load(fullfile(root,'results','han','configuration.mat'),'bundle');sig=s.bundle.signature;
for j=1:size(sig.sources,1)
 name=sig.sources{j,1};
 if startsWith(name,'+loger/'), p=fullfile(deps.logerRoot,name);
 elseif startsWith(name,'+cpfm/'), p=fullfile(deps.hanRoot,name);
 else, continue; end
 assert(strcmp(fileread(p),sig.sources{j,2}),'Dependency source changed.');
end
fprintf('Dependency package source matches formal run snapshot.\n');
