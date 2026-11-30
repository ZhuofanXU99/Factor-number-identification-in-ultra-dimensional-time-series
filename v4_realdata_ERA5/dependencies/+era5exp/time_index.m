function idx=time_index(c)
%TIME_INDEX Load the configured UTC time map.
% The normal experiment deliberately requires the complete archive index.
% A pilot may pass c.indexPath, which is a separately audited local index;
% this branch never changes the full-archive audit contract.
if isfield(c,'indexPath') && ~isempty(c.indexPath)
    p=c.indexPath;
else
    p=fullfile(c.processedRoot,'time_index.csv');
end
assert(isfile(p),'era5exp:Index','Missing time index %s.',p);
idx=readtable(p,'TextType','string','Delimiter',',','ReadVariableNames',true);
% Python writes RFC3339 timestamps with an explicit +00:00 suffix.  Give
% MATLAB the format explicitly; locale-dependent autodetection otherwise
% fails on some releases even though the file is valid.
idx.time=datetime(idx.time,'InputFormat','yyyy-MM-dd''T''HH:mm:ssXXX','TimeZone','UTC');
idx.file=cellstr(idx.file);
if ~isfield(c,'indexPath') || isempty(c.indexPath)
    assert(height(idx)==c.archiveHours,'era5exp:Index','Expected %d hours, got %d.',c.archiveHours,height(idx));
end
assert(all(diff(idx.time)==hours(1)),'era5exp:Index','UTC index not strictly hourly.');
end
