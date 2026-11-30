% Read-only inspector for pilot/worker outputs.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root); deps=Setup_LogER_CP(); c=logercp.config('uhd',deps);
files=dir(fullfile(c.outputDir,'jobs','*.mat'));
for j=1:numel(files)
    s=load(fullfile(files(j).folder,files(j).name),'bundle'); b=s.bundle;
    disp(b.job); disp(b.rankRecords); disp(rmfield(b,{'rows','rankPaths','rankRecords','job'}));
    disp(struct2table(b.rows));
end
