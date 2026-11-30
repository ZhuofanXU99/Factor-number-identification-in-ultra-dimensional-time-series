function run_selectors()
[root,v4,~,c]=setup_paths();p=jsondecode(fileread(fullfile(root,'protocol.json')));
rows=struct([]);paths=struct([]);
for ss=1:numel(p.seasons)
 name=p.seasons{ss};folder=fullfile(root,'results',name);z=load(fullfile(folder,'spectra.mat'),'sp');sp=z.sp;sp.lower=sp.lowerMagnitude;
 old=jsondecode(fileread(fullfile(v4,'results',name,'rank_diagnostics.json')));
 tt=readtable(fullfile(root,'calibration',sprintf('T%d',sp.T),'thresholds.csv'));
 for cap=p.sensitivity.rbar'
  cal=struct('logC',old.calibration.cT,'erXi',NaN);
  [out,path]=scan_method(sp,'loger',1,cal,cap,c.pairTol);
  [row,pr]=format_output(name,sp,out,path,cap,0,.05);rows=[rows row];paths=[paths pr]; %#ok<AGROW>
  for j=1:height(tt)
   cal.erXi=tt.xi(j);[out,path]=scan_method(sp,'er3',1,cal,cap,c.pairTol);
   [row,pr]=format_output(name,sp,out,path,cap,tt.m(j),tt.alpha(j));rows=[rows row];paths=[paths pr]; %#ok<AGROW>
   if cap==p.main.rbar && tt.m(j)==p.calibration.m && abs(tt.alpha(j)-p.main.alpha)<1e-12
    main=struct('rank',out,'path',path,'settings',p.main,'m',tt.m(j),'T',sp.T,'xi',tt.xi(j),'source','v6_rankestimator/er_branch.m and scan_method.m');
    save(fullfile(folder,'er3_rank.mat'),'main','-v7');
    era5exp.json_write(fullfile(folder,'er3_rank.json'),main);
    writetable(struct2table(path),fullfile(folder,'er3_rank_path.csv'));
    fprintf('MAIN_ER3 %s rank=%d stop=%d status=%s branches=%d,%d no_plateau=%d\n',name,out.rHat,out.stopLag,out.status,out.rPlusStop,out.rMinusStop,out.anyNoPlateau);
   end
  end
 end
end
writetable(struct2table(rows),fullfile(root,'tables','rank_sensitivity.csv'));
writetable(struct2table(paths),fullfile(root,'tables','all_lag_paths.csv'));
end
function [row,pr]=format_output(name,sp,out,path,cap,m,alpha)
s=path(out.stopLag);
row=struct('season',name,'method',out.method,'T',sp.T,'rbar',cap,'m',m,'alpha',alpha,'xi',out.xi,'log_c',out.c,'rank',out.rHat,'stop_lag',out.stopLag,'status',out.status,'r_plus_stop',out.rPlusStop,'r_minus_stop',out.rMinusStop,'plus_status_stop',s.branchStatusPlus,'minus_status_stop',s.branchStatusMinus,'stop_no_plateau',strcmp(s.branchStatusPlus,'no_plateau_cap')||strcmp(s.branchStatusMinus,'no_plateau_cap'),'any_no_plateau',out.anyNoPlateau,'n_no_plateau_branches',sum(strcmp({path.branchStatusPlus},'no_plateau_cap'))+sum(strcmp({path.branchStatusMinus},'no_plateau_cap')),'L_star',out.lowerDet,'U_star',out.upperDet);
pr=path;
for h=1:numel(path),pr(h).season=name;pr(h).method=out.method;pr(h).rbar=cap;pr(h).m=m;pr(h).alpha=alpha;end
end
