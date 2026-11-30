function run_reconstruction()
[root,v4,~,c]=setup_paths();p=jsondecode(fileread(fullfile(root,'protocol.json')));
allrows=struct([]);alllayers=struct([]);audits=struct([]);
for ss=1:numel(p.seasons)
 name=p.seasons{ss};folder=fullfile(root,'results',name);src=fullfile(v4,'results',name);timer=tic;
 z=load(fullfile(folder,'er3_rank.mat'));rER=z.main.rank.rHat;
 old=jsondecode(fileread(fullfile(src,'rank_diagnostics.json')));rLog=old.rank.rs;
 sens=readtable(fullfile(root,'tables','rank_sensitivity.csv'));
 wide=sens(strcmp(sens.season,name)&strcmp(sens.method,'er3')&sens.rbar==128&sens.m==p.calibration.m&abs(sens.alpha-p.main.alpha)<1e-12,:);assert(height(wide)==1);rWide=wide.rank;
 mf=fullfile(folder,'reconstruction_manifest.json');
 if isfile(mf)
  prev=jsondecode(fileread(mf));
  if strcmp(prev.status,'COMPLETE')
   z=load(fullfile(folder,'reconstruction_tables.mat'));allrows=[allrows z.rows];alllayers=[alllayers z.layers];audits=[audits z.audit];continue %#ok<AGROW>
  end
 end
 era5exp.json_write(mf,struct('status','RUNNING','season',name,'ER3_rank',rER,'LogER_rank',rLog));
 z=load(fullfile(src,'prepared.mat'),'D','bg','signature');D=z.D;bg=z.bg;input_signature=z.signature;
 ranks=unique([rER,rLog,17,rWide]);R=max(ranks);
 D.Y=zeros(D.d,D.n);block_hashes_verified=0;
 for b=1:numel(D.starts)
  fn=fullfile(D.folder,sprintf('block_%05d.bin',b));assert(strcmp(loger.file_sha256(fn),D.block_sha256{b}));
  ix=D.starts(b)+(0:D.counts(b)-1);D.Y(ix,:)=logercp.read_block(D,b);block_hashes_verified=block_hashes_verified+1;
 end
 D.storage='memory';gram_energy_error=abs(sum(D.Y(:).^2)-trace(D.Q))/trace(D.Q);assert(gram_energy_error<1e-10);
 fprintf('DATA_VERIFIED %s %d blocks energy_error=%.3g\n',name,block_hashes_verified,gram_energy_error);
 t=tic;[VV,LL]=eig((D.Q+D.Q')/2);[lambda,ii]=sort(diag(LL),'descend');lambda=lambda(1:R);VV=VV(:,ii(1:R));
 V=D.Y*(VV./sqrt(lambda)');F=sqrt(lambda).*VV';eof_seconds=toc(t);
 orthogonality=norm(V'*V-eye(R),'fro');assert(orthogonality<1e-8);
 save(fullfile(folder,'eof_basis.mat'),'V','F','lambda','orthogonality','input_signature','-v7.3');clear VV LL ii;
 t=tic;o=cpfm.options(struct('h',c.hCP,'tol',c.hopeTol,'maxIter',c.hopeMaxIter,'gramFloor',0,'recoverSignal',false));
 cp=eastasia.cpca(D,R,o,c.memoryMiB);cp_seconds=toc(t);save(fullfile(folder,'cpca_basis.mat'),'cp','input_signature','-v7');
 U=cpfm.basis(cp.A);cross=U'*D.Y;G=U'*U;
 w=era5exp.weights(c.latitude,c.dims);w=w(:);rows=struct([]);layers=struct([]);maxnormal=0;maxeoferror=0;
 for r=ranks
  rd=fullfile(folder,sprintf('r%03d',r));if ~isfolder(rd),mkdir(rd);end
  for alg={'cpca_ls','eof'}
   m=struct('algorithm',alg{1},'rank',r,'status','SUCCESS','A',{{}},'scores',[],'fit_seconds',0,'dictionary_rcond',NaN,'ls_normal_residual',NaN);
   if strcmp(alg{1},'eof'),basis=V(:,1:r);m.scores=F(1:r,:);m.fit_seconds=eof_seconds;
   else,m.A=cellfun(@(a)a(:,1:r),cp.A,'UniformOutput',false);basis=U(:,1:r);m.dictionary_rcond=rcond(G(1:r,1:r));assert(m.dictionary_rcond>=1e-10);m.scores=G(1:r,1:r)\cross(1:r,:);m.fit_seconds=cp_seconds;
    m.ls_normal_residual=norm(G(1:r,1:r)*m.scores-cross(1:r,:),'fro')/max(1,norm(cross(1:r,:),'fro'));assert(m.ls_normal_residual<1e-9);maxnormal=max(maxnormal,m.ls_normal_residual);
   end
   sse=zeros(D.d,1);
   for b=1:numel(D.starts),ix=D.starts(b)+(0:D.counts(b)-1);err=D.Y(ix,:)-basis(ix,:)*m.scores;sse(ix)=sum(err.^2,2);end
   row=struct('season',name,'algorithm',alg{1},'rank',r,'status',m.status,'R2',1-sum(sse)/sum(bg.energy),'weighted_R2',1-w'*sse/(w'*bg.energy),'RMSE_K',sqrt(sum(sse)/(D.d*D.n)),'weighted_RMSE_K',sqrt(w'*sse/D.n),'R2_with_background',1-sum(sse)/sum(bg.centered_energy),'weighted_R2_with_background',1-w'*sse/(w'*bg.centered_energy),'fit_seconds',m.fit_seconds,'dictionary_rcond',m.dictionary_rcond,'ls_normal_residual',m.ls_normal_residual);
   if strcmp(alg{1},'eof'),ee=abs(row.R2-sum(lambda(1:r))/trace(D.Q));assert(ee<1e-9);maxeoferror=max(maxeoferror,ee);end
   rows=[rows row]; %#ok<AGROW>
   np=prod(c.dims(1:2));
   for k=1:12,ix=(k-1)*np+(1:np);layers=[layers struct('season',name,'algorithm',alg{1},'rank',r,'pressure_hpa',c.pressure(k),'R2',1-sum(sse(ix))/sum(bg.energy(ix)),'weighted_R2',1-w(ix)'*sse(ix)/(w(ix)'*bg.energy(ix)),'weighted_RMSE_K',sqrt(w(ix)'*sse(ix)/(sum(w(ix))*D.n)))];end %#ok<AGROW>
   energy=bg.energy;latitude=c.latitude;longitude=c.longitude;pressure=c.pressure;dims=c.dims;time_unix=posixtime(D.time);
   save(fullfile(rd,[alg{1} '.mat']),'m','input_signature','-v7');
   save(fullfile(rd,[alg{1} '_diagnostics.mat']),'sse','energy','latitude','longitude','pressure','dims','time_unix','-v7');
   fprintf('FIT %s %s r=%d R2=%.6f wR2=%.6f\n',name,alg{1},r,row.R2,row.weighted_R2);
  end
 end
 % Preserve the original HOPE rank restriction. Reuse the frozen fit only
 % when ER3 selects exactly the already-fitted baseline rank.
 hope=struct('season',name,'rank',rER,'algorithm','hope','status','','reason','');
 if rER>min(c.dims),hope.status='INCOMPATIBLE_RANK';hope.reason='Original HOPE requires full column rank in every mode; pressure dimension is 12.';
 elseif rER==rLog,hope.status='REUSED_BASELINE';hope.reason=fullfile(src,sprintf('r%02d',rLog),'hope.mat');
 elseif rER==0,hope.status='ZERO_RANK_NOT_APPLICABLE';
 else
  initial=struct('A',{cellfun(@(a)a(:,1:rER),cp.A,'UniformOutput',false)});
  [fit,info]=eastasia.hope(D,initial,c);hope.status=fit.status;hope.reason=fit.failureReason;save(fullfile(folder,'hope_fit.mat'),'fit','info','-v7.3');
 end
 era5exp.json_write(fullfile(folder,'hope_status.json'),hope);
 audit=struct('season',name,'status','PASS','block_hashes_verified',block_hashes_verified,'gram_energy_relative_error',gram_energy_error,'eof_orthogonality',orthogonality,'max_eof_energy_identity_error',maxeoferror,'max_ls_normal_residual',maxnormal,'input_signature',input_signature);
 writetable(struct2table(rows),fullfile(folder,'reconstruction_metrics.csv'));writetable(struct2table(layers),fullfile(folder,'reconstruction_by_level.csv'));
 save(fullfile(folder,'reconstruction_tables.mat'),'rows','layers','audit','-v7');era5exp.json_write(fullfile(folder,'reconstruction_audit.json'),audit);
 allrows=[allrows rows];alllayers=[alllayers layers];audits=[audits audit]; %#ok<AGROW>
 era5exp.json_write(mf,struct('status','COMPLETE','season',name,'ER3_rank',rER,'ER3_expanded_rank',rWide,'LogER_rank',rLog,'fixed_comparator_rank',17,'input_signature',input_signature,'elapsed_seconds',toc(timer)));
 fprintf('RECONSTRUCTION_COMPLETE %s %.1fs\n',name,toc(timer));clear D bg V U basis cross G;
end
writetable(struct2table(allrows),fullfile(root,'tables','reconstruction_metrics.csv'));writetable(struct2table(alllayers),fullfile(root,'tables','reconstruction_by_level.csv'));
era5exp.json_write(fullfile(root,'validation','reconstruction_audit.json'),audits);
end
