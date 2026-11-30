function models=fit_pair(c,D,folder,rank)
r=rank.rs;files={'model_cpca.mat','model_hope.mat'};models=cell(1,2);
for m=1:2
 file=fullfile(folder,files{m});
 if isfile(file),z=load(file);model=z.model;assert(model.rank==r);models{m}=model;continue;end
 model=struct('algorithm','','rank',r,'status','','failure_reason','','A',{{}},'details',struct(),'iterations',0,'converged',false,'fit_seconds',0);t=tic;
 if m==1
  model.algorithm='cPCA';try,[fit,info]=era5exp.call_cpca(D,r,c);model.A=fit.A;model.details=info;model.status='SUCCESS';if r==0,model.status='ZERO_RANK';end;catch ME,model.status='CPCA_FAILED';model.failure_reason=[ME.identifier ': ' ME.message];end
 else
  model.algorithm='HOPE';cp=models{1};model.initialA=cp.A;
  if r==0,model.A=cp.A;model.status='ZERO_RANK_NOT_APPLICABLE';
  elseif r>min(D.dims),model.status='INCOMPATIBLE_RANK';model.failure_reason='Automatic rank exceeds minimum mode dimension; no truncation';
  elseif ~strcmp(cp.status,'SUCCESS'),model.status='INITIALIZATION_FAILED';model.failure_reason=cp.failure_reason;
  else
   try,[fit,info]=era5exp.call_hope(D,struct('A',{cp.A}),c);model.A=fit.A;model.details=info;model.iterations=fit.iterations;model.converged=fit.converged;
    if strcmp(fit.status,'ok'),model.status='SUCCESS';elseif strcmp(fit.status,'nonconverged'),model.status='NONCONVERGED';else,model.status='HOPE_FAILED';model.failure_reason=fit.failureReason;end
   catch ME,model.status='HOPE_FAILED';model.failure_reason=[ME.identifier ': ' ME.message];end
  end
 end
 model.fit_seconds=toc(t);if ~isempty(model.A)&&~any(strcmp(model.status,{'HOPE_FAILED','CPCA_FAILED','INITIALIZATION_FAILED','INCOMPATIBLE_RANK'})),model=seasonal.recover(D,model,c);else,model.scores=[];model.postfit_scores=[];model.native_status='UNAVAILABLE';model.postfit_status='UNAVAILABLE';end
 save(file,'model','-v7.3');models{m}=model;fprintf('FIT %s rank=%d %s %.1fs\n',model.algorithm,r,model.status,model.fit_seconds);
 if m==2&&isfield(model.details,'change'),tr=table((1:model.iterations)',model.details.change,'VariableNames',{'iteration','projector_distance'});for k=1:3,tr.(sprintf('mode%d_rcond',k))=model.details.modeRcond(2:end,k);tr.(sprintf('mode%d_subspace',k))=model.details.subspaceChange(:,k);end;writetable(tr,fullfile(folder,'hope_trace.csv'));end
end
end
