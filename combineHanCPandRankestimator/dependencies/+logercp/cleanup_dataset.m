function cleanup_dataset(D)
%CLEANUP_DATASET Remove only this completed generated dataset's known files.
if ~strcmp(D.storage,'files') || ~exist(D.folder,'dir'), return; end
for b=1:numel(D.starts)
    p=fullfile(D.folder,sprintf('block_%05d.bin',b)); if exist(p,'file'), delete(p); end
end
p=fullfile(D.folder,'dataset.mat'); if exist(p,'file'), delete(p); end
entries=dir(D.folder); entries=entries(~ismember({entries.name},{'.','..'}));
if isempty(entries), rmdir(D.folder); end
end
