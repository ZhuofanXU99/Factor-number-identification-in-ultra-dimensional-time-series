function [out,info]=hope(D,initial,c)
%CALL_HOPE Original ISO update order with strict, unfloored full-rank duals.
% Conditional rcond is checked at every mode update; no pseudo inverse.
A=initial.A;r=size(A{1},2);K=numel(A);out=initial;
if r==0,info=struct('status','zero_rank');return;end
if r>min(D.dims),out.status='rank_incompatible';info=struct('status',out.status);return;end
B=cell(1,K); minRC=Inf; maxResidual=0; changes=zeros(c.hopeMaxIter,1); converged=false;
modeRcond=nan(c.hopeMaxIter+1,K); subspaceChange=nan(c.hopeMaxIter,K);
permutationChange=nan(c.hopeMaxIter,K); failureReason='';it=0;
o=cpfm.options(struct('h',c.hCP,'gramFloor',0,'recoverSignal',false));
try
for k=1:K,[B{k},rc]=dual(A{k},c.hopeRcond);minRC=min(minRC,rc);modeRcond(1,k)=rc;end
for it=1:c.hopeMaxIter
 old=A;
 for k=1:K
  Z=logercp.stream_project(D,B,k); fresh=A{k};dk=D.dims(k);
  for i=1:r
   z=Z((i-1)*dk+(1:dk),:);[a,~,ei]=cpfm.leading_eigen(eastasia.sym_lag(z,c.hCP,D.time),1,o);maxResidual=max(maxResidual,ei.residual);
   if a'*old{k}(:,i)<0,a=-a;end;fresh(:,i)=a;
  end
  A{k}=fresh;modeRcond(it+1,k)=rcond(A{k}'*A{k});[B{k},rc]=dual(A{k},c.hopeRcond);minRC=min(minRC,rc);
 end
 for k=1:K,for i=1:r,changes(it)=max(changes(it),cpfm.projector_distance(A{k}(:,i),old{k}(:,i)));end,end
 for k=1:K
  qa=orth(A{k});qb=orth(old{k});subspaceChange(it,k)=norm(qa*qa'-qb*qb',2);
  % Diagnostic only: best sign/permutation-invariant direction matching.
  % It never changes the original componentwise stopping rule.
  if r<=6
   pp=perms(1:r);best=Inf;
   for z=1:size(pp,1),err=0;for j=1:r,err=max(err,cpfm.projector_distance(A{k}(:,j),old{k}(:,pp(z,j))));end;best=min(best,err);end
   permutationChange(it,k)=best;
  end
 end
 if isfield(c,'verbose')&&c.verbose&&(mod(it,10)==0||it==1),fprintf('HOPE iteration %d: change=%.6g min rcond=%.6g\n',it,changes(it),minRC);end
 if changes(it)<=c.hopeTol,converged=true;break;end
end
catch ME,failureReason=[ME.identifier ': ' ME.message];end
out=struct('A',{A},'B',{B},'rank',r,'status','ok','converged',converged,'iterations',it,'change',changes(1:it),'minRcond',minRC,'maxResidual',maxResidual,'modeRcond',modeRcond(1:it+1,:),'subspaceChange',subspaceChange(1:it,:),'permutationChange',permutationChange(1:it,:),'failureReason',failureReason);
if ~converged,out.status='nonconverged';end;info=rmfield(out,{'A','B'});
if ~isempty(failureReason),out.status='failed';info.status='failed';end
end
function [B,rc]=dual(A,threshold)
rc=rcond(A'*A);assert(rc>=threshold,'era5exp:ModeCondition','HOPE mode Gram rcond=%g below %g.',rc,threshold);B=cpfm.dual(A,0);
end
