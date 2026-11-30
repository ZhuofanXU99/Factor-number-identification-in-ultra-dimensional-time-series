function Run_EastAsia(name,c)
if nargin<2,c=eastasia.config();end;folder=fullfile(c.root,'results',name);if ~isfolder(folder),mkdir(folder);end
lock=seasonal.acquire_lock(folder); %#ok<NASGU>
assert(strcmp(jsondecode(fileread(fullfile(c.root,'validation','selftest.json'))).status,'PASS'));
[D,bg,inputSignature]=eastasia.prepare(c,name);cal=eastasia.finalize_calibration(c,name);pilot=strcmp(name,'PILOT720');
sources={'Run_EastAsia','eastasia.cpca','eastasia.hope','eastasia.sym_lag','eastasia.pairs','eastasia.spectra','era5exp.extract_coefficients','era5exp.forecast_ar','logercp.stream_scores'};src=struct();for j=1:numel(sources),src.(strrep(sources{j},'.','_'))=loger.file_sha256(which(sources{j}));end
signature=seasonal.digest(jsonencode(struct('input',inputSignature,'calibration',cal.key,'sources',src,'config',c)));mf=fullfile(folder,'run_manifest.json');
if isfile(mf),prev=jsondecode(fileread(mf));assert(strcmp(prev.signature,signature));if strcmp(prev.status,'COMPLETE'),return;end;end
manifest=struct('status','RUNNING','name',name,'signature',signature,'input_signature',inputSignature,'calibration_key',cal.key,'sources',src,'N',D.n,'dims',D.dims,'forecast',pilot,'holdout_2026_04_used',false,'coefficient_hope','original product of mode duals','coefficient_cpca_ls','joint conditional least squares; not CP-ALS','eof','unweighted EOF; weighted scoring reported separately','threads',c.threads,'AR_order',c.arOrder,'AR_ridge',c.ridge);era5exp.json_write(mf,manifest);timer=tic;
rf=fullfile(folder,'rank.mat');if isfile(rf),z=load(rf);rank=z.rank;else
 sp=eastasia.spectra(D.Q,c.d,D.time,c.H,bg.design.Q,c.rbar);o=loger.options();o.rbar=c.rbar;o.pairTol=c.pairTol;[rank,path]=loger.scan_spectra(sp,cal.cT,o);save(rf,'rank','sp','path','cal');era5exp.json_write(fullfile(folder,'rank_diagnostics.json'),struct('rank',rank,'spectra',sp,'path',path,'calibration',cal));writetable(struct2table(rmfield(path,{'ratiosPlus','ratiosMinus'})),fullfile(folder,'rank_path.csv'));end
ranks=rank.rs;if rank.rs<6,ranks=unique([rank.rs c.fixedRanks],'stable');end
fprintf('RANK %s %d %s lag=%d counts=(%d,%d)\n',name,rank.rs,rank.status,rank.stopLag,rank.count_plus,rank.count_minus);
D.Y=zeros(D.d,D.n);for b=1:numel(D.starts),ix=D.starts(b)+(0:D.counts(b)-1);assert(strcmp(loger.file_sha256(fullfile(D.folder,sprintf('block_%05d.bin',b))),D.block_sha256{b}));D.Y(ix,:)=logercp.read_block(D,b);end;D.storage='memory';
futureBG=[];if pilot,fd=eastasia.design(D.time(end)+hours(c.horizons'),bg.design.reference);futureBG=bg.coefficients*fd.D';end
% EOF and cPCA share the same residuals and dimensions. All predictions frozen
% before any future target values are read, including high-rank sensitivity.
eoffile=fullfile(folder,'eof_basis.mat');if ~isfile(eoffile)
 t=tic;R=max(ranks);[T,L]=eig((D.Q+D.Q')/2);[lambda,ii]=sort(diag(L),'descend');lambda=lambda(1:R);T=T(:,ii(1:R));V=D.Y*(T./sqrt(lambda)');F=sqrt(lambda).*T';orthogonality=norm(V'*V-eye(R),'fro');assert(orthogonality<1e-8);fit_seconds=toc(t);save(eoffile,'V','F','lambda','orthogonality','fit_seconds','signature','-v7.3');clear T L;
else,z=load(eoffile);assert(strcmp(z.signature,signature));V=z.V;F=z.F;fit_seconds=z.fit_seconds;end
for r=ranks
 rd=fullfile(folder,sprintf('r%02d',r));if ~isfolder(rd),mkdir(rd);end;file=fullfile(rd,'eof.mat');if isfile(file),continue;end
 m=base('eof',r,rank.rs);m.status='SUCCESS';m.fit_seconds=fit_seconds;m.scores=F(1:r,:);if pilot,[m.future_coefficients,m.ar]=era5exp.forecast_ar(m.scores,c.arOrder,c.horizons,c.ridge);m.predictions=V(:,1:r)*m.future_coefficients(:,c.horizons)+futureBG;end;save(file,'m','signature','-v7.3');
end
clear V F z;
% Leading cPCA directions are nested: compute the largest requested basis once.
cpfile=fullfile(folder,'cpca_basis.mat');if ~isfile(cpfile)
 t=tic;o=cpfm.options(struct('h',c.hCP,'tol',c.hopeTol,'maxIter',c.hopeMaxIter,'gramFloor',0,'recoverSignal',false));cp=eastasia.cpca(D,max(ranks),o,c.memoryMiB);cp.fit_seconds=toc(t);save(cpfile,'cp','signature','-v7.3');else,z=load(cpfile);assert(strcmp(z.signature,signature));cp=z.cp;end
for r=ranks
 file=fullfile(folder,sprintf('r%02d',r),'cpca_ls.mat');if isfile(file),continue;end
 m=base('cpca_ls',r,rank.rs);m.A=cellfun(@(a)a(:,1:r),cp.A,'UniformOutput',false);m.status='SUCCESS';m.fit_seconds=cp.fit_seconds;
 try,[m.scores,info]=era5exp.extract_coefficients(D,m.A);m.dictionary_rcond=info.rcond;V=cpfm.basis(m.A);rhs=V'*D.Y;G=V'*V;m.ls_normal_residual=norm(G*m.scores-rhs,'fro')/max(1,norm(rhs,'fro'));assert(m.ls_normal_residual<1e-9);if pilot,[m.future_coefficients,m.ar]=era5exp.forecast_ar(m.scores,c.arOrder,c.horizons,c.ridge);m.predictions=V*m.future_coefficients(:,c.horizons)+futureBG;end
 catch ME,m.status='COEFFICIENT_FAILED';m.failure_reason=[ME.identifier ': ' ME.message];end
 save(file,'m','signature','-v7.3');fprintf('FIT %s cpca_ls r=%d %s\n',name,r,m.status);
end
clear V rhs G;
for r=ranks
 file=fullfile(folder,sprintf('r%02d',r),'hope.mat');if isfile(file),continue;end
 m=base('hope',r,rank.rs);
 if r~=rank.rs,m.status='SKIPPED_FIXED_RANK';m.failure_reason='User authorized skipping fixed-rank HOPE';
 elseif r>min(c.dims),m.status='INCOMPATIBLE_RANK';m.failure_reason='Original HOPE requires all mode loadings full column rank; pressure dimension is 12';
 elseif r==0,m.status='ZERO_RANK_NOT_APPLICABLE';
 else
  if ~isfield(D,'mode'),D=logercp.cache_dataset(D,'cached',c.memoryMiB);end
  initial=struct('A',{cellfun(@(a)a(:,1:r),cp.A,'UniformOutput',false)});t=tic;
  try
   [fit,info]=eastasia.hope(D,initial,c);m.A=fit.A;m.details=info;m.iterations=fit.iterations;m.converged=fit.converged;m.failure_reason=fit.failureReason;
   if strcmp(fit.status,'ok'),m.status='SUCCESS';elseif strcmp(fit.status,'nonconverged'),m.status='NONCONVERGED';else,m.status='HOPE_FAILED';end
   if any(strcmp(m.status,{'SUCCESS','NONCONVERGED'}))
    B=cellfun(@(a)cpfm.dual(a,0),m.A,'UniformOutput',false);m.scores=logercp.stream_scores(D,B);m.dictionary_rcond=rcond(cpfm.basis(m.A)'*cpfm.basis(m.A));
    if pilot,[m.future_coefficients,m.ar]=era5exp.forecast_ar(m.scores,c.arOrder,c.horizons,c.ridge);m.predictions=cpfm.basis(m.A)*m.future_coefficients(:,c.horizons)+futureBG;end
   end
  catch ME,m.status='HOPE_FAILED';m.failure_reason=[ME.identifier ': ' ME.message];end
  m.fit_seconds=toc(t);
 end
 save(file,'m','signature','-v7.3');fprintf('FIT %s hope r=%d %s\n',name,r,m.status);
end
if isfield(D,'mode'),D=rmfield(D,'mode');end
freeze=struct('signature',signature,'ranks',ranks,'targets_read',false,'pilot',pilot,'automatic_rank',rank.rs,'timestamp_utc',char(datetime('now','TimeZone','UTC')));era5exp.json_write(fullfile(folder,'predictions_frozen.json'),freeze);
truth=[];if pilot
 idx=readtable(c.indexPath,'TextType','string','Delimiter',',','ReadVariableNames',true);idx.time=datetime(idx.time,'InputFormat','yyyy-MM-dd''T''HH:mm:ssXXX','TimeZone','UTC');truth=zeros(D.d,numel(c.horizons));for j=1:numel(c.horizons),ix=find(idx.time==D.time(end)+hours(c.horizons(j)));assert(isscalar(ix));x=era5exp.read_one(c,idx.file{ix},idx.file_index(ix));truth(:,j)=x(:);end
end
w=era5exp.weights(c.latitude,c.dims);w=w(:);rows=struct([]);layers=struct([]);forecasts=struct([]);
for r=ranks
 for algorithm={'cpca_ls','hope','eof'}
  rd=fullfile(folder,sprintf('r%02d',r));z=load(fullfile(rd,[algorithm{1} '.mat']),'m');m=z.m;
  [row,lr,fr,detail]=evaluate(c,D,bg,m,w,truth,eoffile,pilot);rows=[rows row];layers=[layers lr];forecasts=[forecasts fr]; %#ok<AGROW>
  save(fullfile(rd,[algorithm{1} '_diagnostics.mat']),'detail','-v7');
  fprintf('METRIC %s %s r=%d R2=%.6f wR2=%.6f %s\n',name,algorithm{1},r,row.R2,row.weighted_R2,row.status);
 end
 writetable(struct2table(rows),fullfile(folder,'reconstruction_metrics.csv'));if ~isempty(layers),writetable(struct2table(layers),fullfile(folder,'reconstruction_by_level.csv'));end;if pilot,writetable(struct2table(forecasts),fullfile(folder,'forecast_metrics.csv'));end
end
% Background/sample arrays for interpretation plotting, without huge residuals.
background=rmfield(bg,{'coefficients','mean','energy','centered_energy','design','time'});background.time_unix=posixtime(bg.time);background.design=bg.design.D;save(fullfile(folder,'background_plot_data.mat'),'background','-v7');
manifest.status='COMPLETE';manifest.rank=rank.rs;manifest.ranks=ranks;manifest.rank_status=rank.status;manifest.elapsed_seconds=toc(timer);manifest.peak_MiB=seasonal.peak_memory();era5exp.json_write(mf,manifest);fprintf('COMPLETE %s %.1fs\n',name,manifest.elapsed_seconds);
end
function m=base(algorithm,r,automatic)
m=struct('algorithm',algorithm,'rank',r,'rank_source','fixed','status','','failure_reason','','A',{{}},'scores',[],'future_coefficients',[],'predictions',[],'ar',struct('unstable',false),'details',struct(),'iterations',0,'converged',false,'fit_seconds',0,'dictionary_rcond',NaN,'ls_normal_residual',NaN);if r==automatic,m.rank_source='Log-ER';end
end
function [row,layers,forecasts,detail]=evaluate(c,D,bg,m,w,truth,eoffile,pilot)
row=struct('dataset',bg.name,'algorithm',m.algorithm,'rank',m.rank,'rank_source',m.rank_source,'status',m.status,'score_role','successful_fit','R2',NaN,'weighted_R2',NaN,'RMSE_K',NaN,'weighted_RMSE_K',NaN,'R2_with_background',NaN,'weighted_R2_with_background',NaN,'iterations',m.iterations,'converged',m.converged,'fit_seconds',m.fit_seconds,'dictionary_rcond',m.dictionary_rcond,'ls_normal_residual',m.ls_normal_residual,'residual_acf1',NaN,'residual_acf24',NaN,'AR_unstable',m.ar.unstable,'failure_reason',m.failure_reason);layers=struct([]);forecasts=struct([]);detail=struct();
available=any(strcmp(m.status,{'SUCCESS','NONCONVERGED'}));if strcmp(m.status,'NONCONVERGED'),row.score_role='nonconverged_diagnostic';elseif ~available,row.score_role='unavailable';end
if available
 if strcmp(m.algorithm,'eof'),z=load(eoffile,'V');V=z.V(:,1:m.rank);else,V=cpfm.basis(m.A);end
 sse=zeros(D.d,1);for b=1:numel(D.starts),ix=D.starts(b)+(0:D.counts(b)-1);err=D.Y(ix,:)-V(ix,:)*m.scores;sse(ix)=sum(err.^2,2);end
 row.R2=1-sum(sse)/sum(bg.energy);row.weighted_R2=1-w'*sse/(w'*bg.energy);row.RMSE_K=sqrt(sum(sse)/(D.d*D.n));row.weighted_RMSE_K=sqrt(w'*sse/D.n);row.R2_with_background=1-sum(sse)/sum(bg.centered_energy);row.weighted_R2_with_background=1-w'*sse/(w'*bg.centered_energy);
 if ~strcmp(m.algorithm,'hope'),assert(row.R2>=-1e-8&&row.R2<=1+1e-9);end
 sample=unique(round(linspace(1,D.d,400)));E=D.Y(sample,:)-V(sample,:)*m.scores;[a,b]=eastasia.pairs(D.time,1);row.residual_acf1=rowcorr(E(:,a),E(:,b));[a,b]=eastasia.pairs(D.time,24);row.residual_acf24=rowcorr(E(:,a),E(:,b));np=prod(c.dims(1:2));
 for k=1:12,ix=(k-1)*np+(1:np);layers=[layers struct('dataset',bg.name,'algorithm',m.algorithm,'rank',m.rank,'status',m.status,'pressure_hpa',c.pressure(k),'R2',1-sum(sse(ix))/sum(bg.energy(ix)),'weighted_R2',1-w(ix)'*sse(ix)/(w(ix)'*bg.energy(ix)),'RMSE_K',sqrt(mean(sse(ix))/D.n))];end %#ok<AGROW>
 R=min(3,m.rank);scale=std(m.scores,1,2);stdscores=m.scores(1:R,:)./max(scale(1:R),eps);maps=reshape(V(:,1:R).*scale(1:R)',[c.dims R]);
 detail=struct('scores',m.scores,'A',{m.A},'component_std_scores',stdscores,'component_maps_K',maps,'sse',reshape(sse,c.dims),'energy',reshape(bg.energy,c.dims),'sample_rows',bg.sample_rows,'sample_observed',D.Y(bg.sample_rows,:),'sample_reconstruction',V(bg.sample_rows,:)*m.scores,'latitude',c.latitude,'longitude',c.longitude,'pressure',c.pressure,'time_unix',posixtime(D.time));
end
if pilot
 for j=1:numel(c.horizons)
  h=c.horizons(j);p=D.Y(:,end)+bg.coefficients*bg.design.D(end,:)';prev=D.n+h-24;s24=D.Y(:,prev)+bg.coefficients*bg.design.D(prev,:)';fd=eastasia.design(D.time(end)+hours(h),bg.design.reference);bpred=bg.coefficients*fd.D';
  f=struct('dataset',bg.name,'algorithm',m.algorithm,'rank',m.rank,'rank_source',m.rank_source,'status',m.status,'score_role',row.score_role,'horizon',h,'RMSE_K',NaN,'MAE_K',NaN,'persistence_RMSE_K',sqrt(w'*((p-truth(:,j)).^2)),'seasonal_naive24_RMSE_K',sqrt(w'*((s24-truth(:,j)).^2)),'background_only_RMSE_K',sqrt(w'*((bpred-truth(:,j)).^2)),'ratio_persistence',NaN,'AR_unstable',m.ar.unstable);
  if available,e=m.predictions(:,j)-truth(:,j);f.RMSE_K=sqrt(w'*(e.^2));f.MAE_K=w'*abs(e);f.ratio_persistence=f.RMSE_K/f.persistence_RMSE_K;detail.predictions=m.predictions;detail.truth=truth;end;forecasts=[forecasts f]; %#ok<AGROW>
 end
end
end
function r=rowcorr(a,b)
a=a-mean(a,2);b=b-mean(b,2);v=sum(a.*b,2)./sqrt(sum(a.^2,2).*sum(b.^2,2));r=mean(v(isfinite(v)));
end
