function fit=fit_eof(D,r)
%FIT_EOF Temporal Gram PCA, lifted to d space, no d-by-d covariance.
if r==0,fit=struct('U',zeros(D.d,0),'scores',zeros(0,D.n),'rank',0,'status','zero_rank');return;end
[V,L]=eig((D.Q+D.Q')/2);[l,ix]=sort(diag(L),'descend');assert(r<=sum(l>D.n*eps(max(1,l(1)))),'era5exp:EOFRank','Requested EOF rank exceeds numerical rank.');V=V(:,ix(1:r));l=l(1:r);U=zeros(D.d,r);C=V./sqrt(l)';
for b=1:numel(D.starts),ii=D.starts(b)+(0:D.counts(b)-1);U(ii,:)=logercp.read_block(D,b)*C;end
fit=struct('U',U,'scores',sqrt(l).*V','rank',r,'dims',D.dims,'status','ok');
end
