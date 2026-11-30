function fit_updated(season)
[root,c,p]=updated_setup();meta=jsondecode(fileread(fullfile(root,'cache',season,'metadata.json')));v6=fileparts(root);
for pp={'fullseason','early','late'}
 phase=pp{1};folder=fullfile(root,'results',season,phase);if ~isfolder(folder),mkdir(folder);end
 if isfile(fullfile(folder,'complete.json')),fprintf('CACHED %s %s\n',season,phase);continue;end
 timer=tic;n=meta.n;offset=0;if ~strcmp(phase,'fullseason'),n=672;if strcmp(phase,'late'),offset=meta.n-n;end,end
 time=datetime(meta.start_unix+(offset+(0:n-1)')*3600,'ConvertFrom','posixtime','TimeZone','UTC');des=eastasia.design(time);
 fid=fopen(meta.binary_path,'r','ieee-le');assert(fseek(fid,offset*c.d*4,'bof')==0);[X,count]=fread(fid,[c.d,n],'single=>double');fclose(fid);assert(count==c.d*n);
 starts=1:c.blockRows:c.d;counts=min(c.blockRows,c.d-starts+1);Q=zeros(n);background=zeros(c.d,6);energy=zeros(c.d,1);centered_energy=energy;
 for b=1:numel(starts)
  ix=starts(b)+(0:counts(b)-1);raw=X(ix,:);centered_energy(ix)=sum((raw-mean(raw,2)).^2,2);z=raw*des.Q;background(ix,:)=z/des.R';res=raw-z*des.Q';X(ix,:)=res;Q=Q+res'*res;energy(ix)=sum(res.^2,2);
 end
 Q=(Q+Q')/2;orth=norm(Q*des.Q,'fro')/max(1,norm(Q,'fro'));assert(orth<1e-10);rank_value=17;rank_rows=struct([]);paths=struct([]);logrows=struct([]);logpaths=struct([]);cap=0;
 if strcmp(phase,'fullseason')
  T=n-24;sp=struct('T',T,'H',24,'upper',zeros(24,T),'lower',zeros(24,T),'degenerate',false,'sigma2hat',trace(Q)/(c.d*(n-6)),'fallbackCount',0,'methods',{repmat({'full'},24,1)},'seconds',zeros(24,1));
  for h=1:24,G=eastasia.build_gh(Q,c.d,time,24,h,des.Q);ev=sort(eig(G),'descend');sp.upper(h,:)=ev';sp.lower(h,:)=-ev(end:-1:1)';end
  calfile=fullfile(v6,'calibration',sprintf('T%d',T),'pool.mat');z=load(calfile,'eta');sorted=sort(z.eta);assert(numel(sorted)==99999);cap=min([sum(sp.upper>0,2);sum(sp.lower>0,2)])-4;
  for alpha=[.05 .005 .001]
   xi=sorted(ceil(99999*alpha));[rank,path]=scan_method(sp,'er3',1,struct('erXi',xi),cap,.1);assert(~rank.anyNoPlateau&&~rank.anyConfirmedAtCap);
   row=struct('season',season,'T',T,'alpha',alpha,'xi',xi,'rank',rank.rHat,'positive',rank.rPlusStop,'negative',rank.rMinusStop,'stopLag',rank.stopLag,'status',rank.status,'Lstar',rank.lowerDet,'Ustar',rank.upperDet,'search_cap',cap);rank_rows=[rank_rows row];
   for h=1:24,path(h).season=season;path(h).alpha=alpha;end;paths=[paths path];if alpha==.05,rank_value=rank.rHat;end
  end
  % A continuous 92-day MAM has the same null geometry as continuous JJA.
  % Absolute calendar origin cancels in the six-column design and lag pairs.
  calSeason=season;design_error=0;
  if strcmp(season,'MAM')
   jt=datetime(2025,6,1,'TimeZone','UTC')+hours((0:n-1)');jd=eastasia.design(jt);design_error=max(abs(jd.D-des.D),[],'all');assert(design_error<1e-12);[a,b]=eastasia.pairs(time,1,24);[aa,bb]=eastasia.pairs(jt,1,24);assert(isequal(a,aa)&&isequal(b,bb));calSeason='JJA';
  end
  logpool=fullfile(v6,'loger_ratio_alpha','calibration',[calSeason '_pool.mat']);z=load(logpool,'calibration_M','check_M');rlog=NaN;
  for alpha=[.01 .05 .1 .2]
   [bare,k,bound]=loger.order_quantile(z.calibration_M,alpha);ct=max(bare,T^(-2/3)/2);
   for lc=[16 T-1]
    [lr,lp]=scan_method(sp,'loger',1,struct('logC',ct),lc,.1);
    op=loger.options();op.rbar=lc;op.pairTol=.1;sp.lowerMagnitude=sp.lower;[rr,~]=loger.scan_spectra(sp,ct,op);assert(rr.rs==lr.rHat);
    logrows=[logrows struct('season',season,'alpha',alpha,'T',T,'rbar',lc,'rank',lr.rHat,'r_plus_stop',lr.rPlusStop,'r_minus_stop',lr.rMinusStop,'stop_lag',lr.stopLag,'status',lr.status,'cT',ct,'calibration_season',calSeason,'design_equivalence_error',design_error,'order_index',k,'check_gate_rate',mean(z.check_M>ct))];
    for h=1:24,lp(h).season=season;lp(h).alpha=alpha;lp(h).rbar=lc;end;logpaths=[logpaths lp];
    if alpha==.05&&lc==16,rlog=lr.rHat;end
   end
  end
  save(fullfile(folder,'selection.mat'),'sp','rank_rows','paths','cap','logrows','logpaths','calfile','logpool','-v7');
  writetable(struct2table(rank_rows),fullfile(folder,'rank.csv'));writetable(struct2table(paths),fullfile(folder,'paths.csv'));writetable(struct2table(logrows),fullfile(folder,'loger.csv'));writetable(struct2table(logpaths),fullfile(folder,'loger_paths.csv'));
  ranks=unique([8 16 17 24 rank_value rlog]);
 else,ranks=17;end
 R=max(ranks);fprintf('SELECTED %s %s rank=%d R=%d %.1fs\n',season,phase,rank_value,R,toc(timer));
 D=struct('storage','memory','dims',c.dims,'d',c.d,'n',n,'time',time,'Q',Q,'starts',starts,'counts',counts,'Y',X);
 [E,L]=eig(Q);[lambda,ix]=sort(diag(L),'descend');lambda=lambda(1:R);E=E(:,ix(1:R));eof_basis=X*(E./sqrt(lambda)');clear E L ix;
 o=cpfm.options(struct('h',1,'gramFloor',0,'recoverSignal',false));cp=eastasia.cpca(D,R,o,c.memoryMiB);cp_basis=cpfm.basis(cp.A);Gcp=cp_basis'*cp_basis;assert(rcond(Gcp)>1e-10);
 cp_cross=cp_basis'*X;eof_scores=eof_basis'*X;w=era5exp.weights(c.latitude,c.dims);w=w(:);weighted_energy=w'*energy;
 time_unix=posixtime(time);design=des.D;reference_origin=posixtime(des.reference.origin);reference_center=des.reference.center;reference_scale=des.reference.scale;dims=c.dims;latitude=c.latitude;longitude=c.longitude;pressure=c.pressure;
 save(fullfile(folder,'model.mat'),'eof_basis','cp_basis','background','eof_scores','cp_cross','Gcp','time_unix','design','reference_origin','reference_center','reference_scale','rank_value','dims','latitude','longitude','pressure','weighted_energy','lambda','-v7.3');save(fullfile(folder,'cp_factors.mat'),'cp','-v7');
 rows=struct([]);sse_all=zeros(c.d,2,numel(ranks));normal=0;
 for j=1:numel(ranks)
  r=ranks(j);
  for ai=1:2
   algs={'cpca_ls','eof'};alg=algs{ai};if ai==1,V=cp_basis(:,1:r);F=Gcp(1:r,1:r)\cp_cross(1:r,:);normal=max(normal,norm(Gcp(1:r,1:r)*F-cp_cross(1:r,:),'fro')/norm(cp_cross(1:r,:),'fro'));else,V=eof_basis(:,1:r);F=eof_scores(1:r,:);end
   sse=zeros(c.d,1);for b=1:numel(starts),ix=starts(b)+(0:counts(b)-1);err=X(ix,:)-V(ix,:)*F;sse(ix)=sum(err.^2,2);end;sse_all(:,ai,j)=sse;
   row=struct('season',season,'phase',phase,'algorithm',alg,'rank',r,'n',n,'R2',1-sum(sse)/sum(energy),'weighted_R2',1-w'*sse/(w'*energy),'weighted_RMSE_K',sqrt(w'*sse/n),'backgroundWeightedR2',1-w'*energy/(w'*centered_energy),'weighted_R2_with_background',1-w'*sse/(w'*centered_energy));rows=[rows row];
   if ai==2,assert(abs(row.R2-sum(lambda(1:r))/trace(Q))<1e-9);end
  end
 end
 snapshotIndex=floor(n/2)+1;snapshot=X(:,snapshotIndex);save(fullfile(folder,'diagnostics.mat'),'energy','centered_energy','sse_all','ranks','snapshot','snapshotIndex','time_unix','-v7');writetable(struct2table(rows),fullfile(folder,'reconstruction.csv'));
 audit=struct('status','PASS','season',season,'phase',phase,'n',n,'rank',rank_value,'max_fitted_rank',R,'raw_sha256',meta.raw_sha256,'background_orthogonality',orth,'eof_orthogonality',norm(eof_basis'*eof_basis-eye(R),'fro'),'normal_residual',normal,'protocol_sha256',loger.file_sha256(fullfile(root,'protocol.json')),'seconds',toc(timer));era5exp.json_write(fullfile(folder,'complete.json'),audit);
 fprintf('FIT_COMPLETE %s %s %.1fs\n',season,phase,toc(timer));clear X D eof_basis cp_basis background V F cp;
end
end
