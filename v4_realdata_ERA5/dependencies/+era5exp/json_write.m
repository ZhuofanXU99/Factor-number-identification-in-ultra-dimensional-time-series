function json_write(path,x)
%JSON_WRITE Atomic UTF-8 JSON metadata, without credentials.
folder=fileparts(path); if ~exist(folder,'dir'),mkdir(folder);end
tmp=tempname(folder); f=fopen(tmp,'w','n','UTF-8'); assert(f>0); fprintf(f,'%s\n',jsonencode(x,'PrettyPrint',true)); fclose(f); movefile(tmp,path,'f');
end
