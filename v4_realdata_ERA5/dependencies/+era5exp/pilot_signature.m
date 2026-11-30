function sig=pilot_signature(c,stage)
% Scientific dependencies only; reporting edits do not invalidate a fit.
dep=era5exp.dependency_setup(); names={'center_gram','build_centered_gh','centered_spectra'};
if strcmp(stage,'model')
 names=[names,{'pilot_fit','pilot_run','pilot_signature','pilot_config','call_loger','call_cpca','call_hope','preprocess_window','extract_coefficients','forecast_ar','read_window','read_one','time_index','stream_from_netcdf'}];
end
items={};for j=1:numel(names),p=fullfile(c.projectRoot,'+era5exp',[names{j} '.m']);items{end+1}=[p ':' era5exp.hash_file(p)];end
roots={fullfile(dep.logerRoot,'+loger')};if strcmp(stage,'model'),roots=[roots,{fullfile(dep.hanRoot,'+cpfm'),fullfile(dep.jointRoot,'+logercp')}];end
for k=1:numel(roots),files=dir(fullfile(roots{k},'*.m'));for j=1:numel(files),p=fullfile(files(j).folder,files(j).name);items{end+1}=[p ':' era5exp.hash_file(p)];end,end
sig=struct('version','pilot720-v2','stage',stage,'d',c.d,'n',c.n,'T',c.T,'H',c.H,'rbar',c.rbar,'preprocessing',c.preprocessing,'variance','trace(Q)/(d*(n-1))','score','log(max(1,edge/2))','positive_floor',c.T^(-2/3)/2,'alpha',c.alpha,'B',c.nCal,'B_check',c.nCheck,'seed',c.seed,'calibration_seed_rule','seed+100000+b','check_seed_rule','seed+900000+b','solver',c.logerOptions,'sources',{sort(items)});
if strcmp(stage,'model'),sig.hCP=c.hCP;sig.ridge=c.ridge;sig.arOrder=c.arOrder;sig.hopeTol=c.hopeTol;sig.hopeMaxIter=c.hopeMaxIter;sig.hopeRcond=c.hopeRcond;end
md=java.security.MessageDigest.getInstance('SHA-256');md.update(uint8(jsonencode(sig)));sig.hash=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
