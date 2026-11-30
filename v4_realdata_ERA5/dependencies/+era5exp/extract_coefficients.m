function [scores,info]=extract_coefficients(D,A)
%EXTRACT_COEFFICIENTS Exact conditional LS; no dictionary regularization.
r=size(A{1},2);G=ones(r);for k=1:numel(A),G=G.*(A{k}'*A{k});end
if r==0,scores=zeros(0,D.n);info=struct('status','zero_rank','rcond',NaN);return;end
rc=rcond(G);assert(rc>=1e-10,'era5exp:DictionaryCondition','CP dictionary Gram is ill-conditioned.');
V=cpfm.basis(A);cross=zeros(r,D.n);
for b=1:numel(D.starts),ix=D.starts(b)+(0:D.counts(b)-1);cross=cross+V(ix,:)'*logercp.read_block(D,b);end
scores=G\cross;info=struct('status','ok','rcond',rc);
end
