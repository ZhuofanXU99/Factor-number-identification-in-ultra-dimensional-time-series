function s=signature(c)
%SIGNATURE Bind scientific configuration and all experiment/dependency code.
s=struct('config',c,'files',struct()); s.config=rmfield(c,{'stage'});
roots={c.projectRoot}; deps=era5exp.dependency_setup(); roots=[roots,{fullfile(deps.logerRoot,'+loger'),fullfile(deps.hanRoot,'+cpfm'),fullfile(deps.jointRoot,'+logercp')}];
items={};
for k=1:numel(roots)
 if k==1, files=[dir(fullfile(roots{k},'+era5exp','*.m'));dir(fullfile(roots{k},'Run_ERA5.m'));dir(fullfile(roots{k},'score_forecast.m'));dir(fullfile(roots{k},'scripts','*.py'))]; else,files=dir(fullfile(roots{k},'*.m'));end
 for j=1:numel(files), p=fullfile(files(j).folder,files(j).name); items{end+1}=[p ':' era5exp.hash_file(p)];end %#ok<AGROW>
end
s.sources=sort(items); s=rmfield(s,'files');
md=java.security.MessageDigest.getInstance('SHA-256'); md.update(uint8(jsonencode(s))); s.hash=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
