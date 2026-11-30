function run_loger_ratio_alpha()
[root,v4,~,c]=setup_paths();dest=fullfile(root,'loger_ratio_alpha');p=jsondecode(fileread(fullfile(dest,'protocol.json')));
for dir={'tables','calibration','results','figures','validation','reports'},if ~isfolder(fullfile(dest,dir{1})),mkdir(fullfile(dest,dir{1}));end,end
thresholds=struct([]);ranks=struct([]);paths=struct([]);sources=struct([]);sources0=struct([]);
sourceFiles={which('loger.count_branch'),which('loger.log_scores'),which('loger.order_quantile'),which('loger.scan_spectra'),which('scan_method'),which('loger_branch_v6'),which('eastasia.finalize_calibration'),which('eastasia.null_draw')};
for j=1:numel(sourceFiles),sources0=[sources0 struct('path',sourceFiles{j},'sha256',loger.file_sha256(sourceFiles{j}))];end %#ok<AGROW>
for ss=1:numel(p.seasons)
 name=p.seasons{ss};old=jsondecode(fileread(fullfile(v4,'results',name,'rank_diagnostics.json')));
 original=fullfile(v4,'cache',[name '_' old.calibration.key(1:12)],'calibration.mat');z=load(original,'M','cal');assert(strcmp(z.cal.key,old.calibration.key));assert(z.cal.Bcal==499&&z.cal.Bcheck==199&&numel(z.M)==698);
 M=z.M(:);calibration_M=M(1:499);check_M=M(500:end);key=z.cal.key;
 save(fullfile(dest,'calibration',[name '_pool.mat']),'calibration_M','check_M','key','original','-v7');
 sf=fullfile(root,'loger_full_search',name,'full_spectra.mat');z=load(sf,'sp');sp=z.sp;sp.lower=sp.lowerMagnitude;
 sources=[sources struct('season',name,'calibration_source',original,'calibration_sha256',loger.file_sha256(original),'spectra_source',sf,'spectra_sha256',loger.file_sha256(sf))]; %#ok<AGROW>
 for alpha=p.alpha'
  [bare,k,bound]=loger.order_quantile(calibration_M,alpha);floorValue=sp.T^(-2/3)/2;ct=max(bare,floorValue);
  if alpha==.05,assert(abs(ct-old.calibration.cT)<1e-15);end
  nopen=sum(check_M>ct);
  thresholds=[thresholds struct('season',name,'T',sp.T,'alpha',alpha,'Bcal',499,'order_index',k,'bare_quantile',bare,'positive_floor',floorValue,'cT',ct,'floor_active',floorValue>bare,'exchangeability_bound',bound,'Bcheck',199,'check_gate_open',nopen,'check_gate_rate',nopen/199)]; %#ok<AGROW>
  cal=struct('logC',ct,'erXi',NaN);[out,path]=scan_method(sp,'loger',1,cal,sp.T-1,c.pairTol);
  op=loger.options();op.rbar=sp.T-1;op.pairTol=c.pairTol;[originalOut,originalPath]=loger.scan_spectra(sp,ct,op);
  assert(originalOut.rs==out.rHat&&originalOut.stopLag==out.stopLag&&strcmp(originalOut.status,out.status));assert(isequal([originalPath.rPlus],[path.rPlus])&&isequal([originalPath.rMinus],[path.rMinus]));
  ranks=[ranks struct('season',name,'alpha',alpha,'cT',ct,'T',sp.T,'rbar',sp.T-1,'rank',out.rHat,'r_plus_stop',out.rPlusStop,'r_minus_stop',out.rMinusStop,'stop_lag',out.stopLag,'status',out.status,'chi_stop',path(out.stopLag).chi,'L_star',out.lowerDet,'U_star',out.upperDet)]; %#ok<AGROW>
  for h=1:numel(path),q=path(h);q.season=name;q.alpha=alpha;q.cT=ct;paths=[paths q];end %#ok<AGROW>
  fprintf('LOGER_ALPHA %s alpha=%.2f cT=%.10f rank=%d sides=%d,%d lag=%d %s\n',name,alpha,ct,out.rHat,out.rPlusStop,out.rMinusStop,out.stopLag,out.status);
 end
end
writetable(struct2table(thresholds),fullfile(dest,'tables','calibration_thresholds.csv'));writetable(struct2table(ranks),fullfile(dest,'tables','rank_summary.csv'));writetable(struct2table(paths),fullfile(dest,'tables','all_lag_paths.csv'));
era5exp.json_write(fullfile(dest,'validation','sources.json'),struct('data',sources,'code',sources0));era5exp.json_write(fullfile(dest,'validation','matlab_validation.json'),struct('status','PASS','settings',numel(ranks),'lag_records',numel(paths),'old_and_v6_selectors_agree',true,'alpha05_calibration_exact',true,'new_spectral_computations',0,'new_calibration_draws',0));
end
