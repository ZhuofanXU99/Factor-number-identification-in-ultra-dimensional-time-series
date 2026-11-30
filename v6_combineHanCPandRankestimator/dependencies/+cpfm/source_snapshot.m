function snapshot = source_snapshot()
%SOURCE_SNAPSHOT Exact MATLAB source text, for strict checkpoint provenance.
root=fileparts(fileparts(mfilename('fullpath')));
files=dir(fullfile(root,'**','*.m')); [~,p]=sort({files.name}); files=files(p);
snapshot=struct('path',{},'text',{});
for j=1:numel(files)
    path=fullfile(files(j).folder,files(j).name);
    snapshot(j).path=path(numel(root)+2:end); %#ok<AGROW>
    snapshot(j).text=fileread(path);
end
end
