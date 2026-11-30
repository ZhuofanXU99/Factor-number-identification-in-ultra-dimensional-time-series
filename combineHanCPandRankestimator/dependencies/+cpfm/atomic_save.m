function atomic_save(path,state)
%ATOMIC_SAVE Write temporary file, then replace checkpoint in the same folder.
folder=fileparts(path); if ~exist(folder,'dir'), mkdir(folder); end
temp=[tempname(folder),'.mat']; save(temp,'state','-v7');
[ok,msg]=movefile(temp,path,'f'); assert(ok,'cpfm:Save','%s',msg);
end
