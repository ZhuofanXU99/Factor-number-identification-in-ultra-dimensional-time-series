function save_atomic(filename,bundle)
%SAVE_ATOMIC Write a MAT checkpoint to a temporary sibling then rename it.
folder=fileparts(filename); if ~exist(folder,'dir'), mkdir(folder); end
tmp=[tempname(folder),'.mat'];
save(tmp,'bundle','-v7');
[ok,msg]=movefile(tmp,filename,'f');
if ~ok, error('loger:CheckpointWrite','Checkpoint rename failed: %s',msg); end
end
