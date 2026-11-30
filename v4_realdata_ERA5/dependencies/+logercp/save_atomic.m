function save_atomic(path,bundle)
%SAVE_ATOMIC Save a small result/metadata structure as the variable bundle.
folder=fileparts(path); if ~exist(folder,'dir'), mkdir(folder); end
tmp=[tempname(folder),'.mat']; save(tmp,'bundle','-v7');
[ok,msg]=movefile(tmp,path,'f'); assert(ok,'logercp:Save','%s',msg);
end
