function atomic_save(path,bundle)
%ATOMIC_SAVE Same-filesystem rename of an entire checkpoint.
folder=fileparts(path); if ~exist(folder,'dir'),mkdir(folder);end
tmp=[tempname(folder) '.mat']; save(tmp,'bundle','-v7.3'); [ok,msg]=movefile(tmp,path,'f'); assert(ok,'era5exp:Write','%s',msg);
end
