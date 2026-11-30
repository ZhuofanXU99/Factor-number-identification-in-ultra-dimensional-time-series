function run_loger_full_search()
[root,v4,~,c]=setup_paths();outroot=fullfile(root,'loger_full_search');
p=jsondecode(fileread(fullfile(outroot,'protocol.json')));summary=struct([]);allpaths=struct([]);branchrows=struct([]);audits=struct([]);
for si=1:numel(p.seasons)
 name=p.seasons{si};folder=fullfile(outroot,name);if ~isfolder(folder),mkdir(folder);end
 timer=tic;old=jsondecode(fileread(fullfile(v4,'results',name,'rank_diagnostics.json')));
 file=fullfile(folder,'full_spectra.mat');
 if isfile(file),z=load(file,'sp');sp=z.sp;
 else
  z=load(fullfile(v4,'results',name,'prepared.mat'),'D','bg','signature');D=z.D;bg=z.bg;input_signature=z.signature;
  [a,~]=eastasia.pairs(D.time,1,c.H);T=numel(a);
  sp=struct('T',T,'H',c.H,'d',D.d,'sigma2hat',old.spectra.sigma2hat,'upper',zeros(c.H,T),'lowerMagnitude',zeros(c.H,T),'seconds',zeros(c.H,1),'methods',{repmat({'full'},c.H,1)},'fallbackCount',0,'eigenInfo',{{}},'degenerate',false);
  for h=1:c.H
   t=tic;G=eastasia.build_gh(D.Q,D.d,D.time,c.H,h,bg.design.Q);ev=sort(eig(G),'descend');sp.upper(h,:)=ev';sp.lowerMagnitude(h,:)=-ev(end:-1:1)';sp.seconds(h)=toc(t);
  end
  save(file,'sp','input_signature','-v7');
 end
 z=load(fullfile(root,'results',name,'spectra.mat'),'sp');err=max(abs(sp.upper(:,1:132)-z.sp.upper),[],'all');err=max(err,max(abs(sp.lowerMagnitude(:,1:132)-z.sp.lowerMagnitude),[],'all'));assert(err<1e-8);
 sp.lower=sp.lowerMagnitude;cal=struct('logC',old.calibration.cT,'erXi',NaN);
 caps=[p.caps_for_diagnostics' sp.T-1];
 for cap=caps
  [out,path]=scan_method(sp,'loger',1,cal,cap,c.pairTol);
  o=loger.options();o.rbar=cap;o.pairTol=c.pairTol;[original,op]=loger.scan_spectra(sp,cal.logC,o);
  assert(original.rs==out.rHat&&original.stopLag==out.stopLag&&strcmp(original.status,out.status));assert(isequal([path.rPlus],[op.rPlus])&&isequal([path.rMinus],[op.rMinus]));
  row=struct('season',name,'T',sp.T,'rbar',cap,'full_search',cap==sp.T-1,'rank',out.rHat,'r_plus_stop',out.rPlusStop,'r_minus_stop',out.rMinusStop,'stop_lag',out.stopLag,'status',out.status,'L_star',out.lowerDet,'U_star',out.upperDet,'cT',cal.logC);
  summary=[summary row]; %#ok<AGROW>
  for h=1:c.H
   pp=path(h);pp.season=name;pp.rbar=cap;pp.full_search=cap==sp.T-1;allpaths=[allpaths pp]; %#ok<AGROW>
  end
  if cap==sp.T-1
   writetable(struct2table(path),fullfile(folder,'rank_path.csv'));era5exp.json_write(fullfile(folder,'rank.json'),out);
  end
 end
 for h=1:c.H
  for edge={'upper','lowerMagnitude'}
   x=sp.(edge{1})(h,:);[r,L,ratio,status]=loger_branch_v6(x,cal.logC,sp.T-1);
   nabove=sum(x>2);informativeCap=min(max(1,nabove),sp.T-1);
   [r2,~,~,~]=loger_branch_v6(x,cal.logC,informativeCap);assert(r==r2);
   [r16,~,ratio16]=loger_branch_v6(x,cal.logC,16);
   other=ratio;other(r)=Inf;second=min(other);
   branchrows=[branchrows struct('season',name,'lag',h,'edge',edge{1},'rank_full',r,'rank_cap16',r16,'n_positive_eigenvalues',sum(x>0),'n_above_log_edge2',nabove,'ratio_full',ratio(r),'ratio_cap16',min(ratio16),'second_ratio',second,'minimizer_margin',second-ratio(r),'x_at_winner',x(r),'x_after_winner',x(r+1),'L_at_winner',L(r),'L_after_winner',L(r+1),'L_first',L(1),'winner_at_edge2_crossing',r==nabove,'gate_status',status)]; %#ok<AGROW>
  end
 end
 audit=struct('season',name,'status','PASS','full_spectrum_count',sp.T,'candidate_count',sp.T-1,'cached_first132_max_abs_error',err,'old_and_v6_selectors_agree',true,'full_search_equals_informative_edge_search',true,'seconds',toc(timer));audits=[audits audit]; %#ok<AGROW>
 era5exp.json_write(fullfile(folder,'audit.json'),audit);
 fprintf('FULL_LOGER %s rank=%d sides=%d,%d lag=%d status=%s T=%d seconds=%.1f\n',name,out.rHat,out.rPlusStop,out.rMinusStop,out.stopLag,out.status,sp.T,toc(timer));
end
writetable(struct2table(summary),fullfile(outroot,'rank_summary.csv'));writetable(struct2table(allpaths),fullfile(outroot,'all_lag_paths.csv'));writetable(struct2table(branchrows),fullfile(outroot,'branch_diagnostics.csv'));era5exp.json_write(fullfile(outroot,'matlab_audit.json'),audits);
end
