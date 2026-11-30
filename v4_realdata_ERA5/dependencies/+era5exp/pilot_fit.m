function fit=pilot_fit(D,c,cal)
% Training-only interface; no future targets or data paths are accepted.
t0=tic;[rank,rd]=era5exp.call_loger(D,c,cal);rankSeconds=toc(t0);r=rank.r_s;
fprintf('Log-ER: r_s=%d status=%s stop lag=%d boundHit=%d\n',r,rank.status,rank.stopLag,rank.boundHit);
base=struct('method','','status','','failure_reason','','A',{{}},'initialA',{{}},'rank',r,'converged',NaN,'iterations',NaN,'details',struct(),'scores',[],'ar',struct(),'future_coefficients',[],'coefficient_info',struct(),'mode_rcond',[],'fit_seconds',0,'predict_seconds',0,'native_predictions',{{}},'native_available',false);
m=repmat(base,1,2);m(1).method='loger_cpca_ar';m(2).method='loger_cpca_hope_ar';
if strcmp(rank.status,'degenerate_input')
 for j=1:2,m(j).status='DEGENERATE_INPUT';m(j).failure_reason='Zero variance Gram';end
elseif r==0
 for j=1:2,m(j).status='VALID_ZERO_RANK';m(j).native_predictions={D.mu,D.mu};m(j).native_available=true;end
else
 t=tic;
 try
  [cp,ci]=era5exp.call_cpca(D,r,c);m(1).A=cp.A;m(1).status='SUCCESS';m(1).details=ci;m(1).fit_seconds=toc(t);m(2).initialA=cp.A;
 catch ME,m(1).status='CPCA_FAILED';m(1).failure_reason=[ME.identifier ': ' ME.message];m(1).fit_seconds=toc(t);end
 if strcmp(m(1).status,'SUCCESS')
  t=tic;
  try
   [ho,hi]=era5exp.call_hope(D,cp,c);assert(isequaln(cp.A,m(1).A),'era5pilot:Mutation','HOPE changed cPCA input');
   m(2).A=ho.A;m(2).details=hi;
   if isfield(ho,'converged'),m(2).converged=ho.converged;end
   if isfield(ho,'iterations'),m(2).iterations=ho.iterations;end
   switch ho.status
    case 'ok',m(2).status='SUCCESS';
    case 'rank_incompatible',m(2).status='INCOMPATIBLE_RANK';m(2).failure_reason=sprintf('r_s=%d exceeds smallest mode dimension %d',r,min(D.dims));
    case 'nonconverged',m(2).status='NONCONVERGED';m(2).failure_reason='Maximum 100 iterations; original projector-distance tolerance not met';
    otherwise,m(2).status='HOPE_FAILED';m(2).failure_reason=ho.failureReason;
   end
  catch ME,m(2).status='HOPE_FAILED';m(2).failure_reason=[ME.identifier ': ' ME.message];end
  m(2).fit_seconds=toc(t);
 else,m(2).status='INITIALIZATION_FAILED';m(2).failure_reason=m(1).failure_reason;
 end
 for j=1:2
  if ~isempty(m(j).A),m(j).mode_rcond=cellfun(@(a)rcond(a'*a),m(j).A);end
  if ~strcmp(m(j).status,'SUCCESS'),continue;end
  t=tic;
  try
   [m(j).scores,m(j).coefficient_info]=era5exp.extract_coefficients(D,m(j).A);
   [fc,m(j).ar]=era5exp.forecast_ar(m(j).scores,c.arOrder,c.horizons,c.ridge);m(j).future_coefficients=fc;
   V=cpfm.basis(m(j).A);
   for qi=1:numel(c.horizons),p=reshape(V*fc(:,c.horizons(qi)),D.dims)+D.mu;assert(all(isfinite(p(:))));m(j).native_predictions{qi}=p;end
   m(j).native_available=true;
  catch ME,m(j).status='COEFFICIENT_OR_AR_FAILED';m(j).failure_reason=[ME.identifier ': ' ME.message];end
  m(j).predict_seconds=toc(t);
 end
end
fit=struct('rank',rank,'rankDiag',rd,'models',m,'rank_seconds',rankSeconds,'fit_total_seconds',toc(t0),'maximum_observation_time_used',c.origin,'fit_calls',struct('loger',1,'cpca',double(r>0),'hope',double(r>0&&~strcmp(m(1).status,'CPCA_FAILED'))),'cpca_initial_unchanged',true);
end
