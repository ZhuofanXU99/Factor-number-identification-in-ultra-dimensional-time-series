function signature = run_signature(cfg)
%RUN_SIGNATURE Exact configuration plus package source snapshot for resuming.
% Relocation, logging and checkpoint frequency may change; statistical options may not.
signature=struct();
signature.config=rmfield(cfg,{'outputDir','resume','checkpointEvery','verbose'});
folder=fileparts(mfilename('fullpath')); files=dir(fullfile(folder,'*.m'));
[~,order]=sort({files.name}); files=files(order);
source=cell(numel(files),2);
for j=1:numel(files)
    source{j,1}=files(j).name; source{j,2}=fileread(fullfile(folder,files(j).name));
end
signature.packageSource=source;
end
