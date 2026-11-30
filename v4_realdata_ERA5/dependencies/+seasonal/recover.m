function model=recover(D,model,c)
r=model.rank;A=model.A;model.scores=[];model.postfit_scores=[];model.native_status='UNAVAILABLE';model.postfit_status='UNAVAILABLE';model.native_reason='';model.postfit_reason='';
if r==0,model.scores=zeros(0,D.n);model.postfit_scores=model.scores;model.native_status='ZERO_RANK';model.postfit_status='ZERO_RANK';model.B=A;return;end
% Normalize and coordinate signs before computing any coefficients.
for k=1:3,for j=1:r,a=A{k}(:,j);a=a/norm(a);[~,ix]=max(abs(a));if a(ix)<0,a=-a;end;A{k}(:,j)=a;end,end
model.A=A;model.mode_rcond=cellfun(@(a)rcond(a'*a),A);
try
 assert(r<=min(D.dims),'seasonal:NativeRank','Native mode duals unavailable for rank > smallest mode');assert(all(model.mode_rcond>=c.hopeRcond),'seasonal:NativeCondition','Native mode dual is ill conditioned');
 B=cellfun(@(a)cpfm.dual(a,0),A,'UniformOutput',false);V=cpfm.basis(B);scores=zeros(r,D.n);for b=1:numel(D.starts),ix=D.starts(b)+(0:D.counts(b)-1);scores=scores+V(ix,:)'*logercp.read_block(D,b);end
 model.scores=scores;model.B=B;model.native_status='AVAILABLE';model.weights=sqrt(mean(scores.^2,2));model.factors=scores./max(model.weights,realmin);
catch ME,model.native_reason=[ME.identifier ': ' ME.message];end
try,[model.postfit_scores,model.postfit_info]=era5exp.extract_coefficients(D,A);model.postfit_status='AVAILABLE';catch ME,model.postfit_reason=[ME.identifier ': ' ME.message];end
end
