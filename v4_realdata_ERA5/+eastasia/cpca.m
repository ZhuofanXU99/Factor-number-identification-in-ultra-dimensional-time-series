function out = cpca(D,r,o,memoryMiB)
%STREAM_CPCA Algorithm 1 by an exact temporal-Gram reduction, no d-by-d matrix.
% Y J Y' and Q=Y'Y give M=sqrt(L)*V'*J*V*sqrt(L); lift via Y*V/L^.5.
K=numel(D.dims); A=cell(1,K);
for k=1:K, A{k}=zeros(D.dims(k),r); end
if r==0, out=struct('A',{A},'eigenvalues',[],'eigInfo',struct); return; end
working=8*(D.d*r+4*max(D.counts)*D.n+8*D.n^2+3*D.d)/1024^2;
assert(working<memoryMiB,'logercp:Memory','cPCA working estimate %.0f MiB exceeds cap.',working);
Q=(D.Q+D.Q.')/2; [V,L]=eig(Q); l=real(diag(L));
cut=D.n*eps(max(1,max(l)));
assert(min(l)>=-100*cut,'logercp:Gram','Time Gram has a substantial negative eigenvalue.');
keep=l>cut; V=V(:,keep); l=l(keep); assert(numel(l)>=r);
n=D.n; [a,b]=eastasia.pairs(D.time,o.h); J=sparse(a,b,1/(2*numel(a)),n,n); J=J+J.';
W=bsxfun(@times,V,sqrt(l).'); M=W.'*J*W; M=(M+M.')/2;
[Z,lambda,info]=cpfm.leading_eigen(M,r,o);
assert(lambda(end)>0,'logercp:PositiveSpectrum', ...
    'Requested rank reaches nonpositive spectrum; ambient null directions are not identified.');
C=bsxfun(@rdivide,V,sqrt(l).')*Z;
U=zeros(D.d,r);
for b=1:numel(D.starts)
    idx=D.starts(b)+(0:D.counts(b)-1); U(idx,:)=logercp.read_block(D,b)*C;
end
for j=1:r
    U(:,j)=U(:,j)/norm(U(:,j));
    for k=1:K
        [a,~,~]=svd(cpfm.mode_unfold(U(:,j),D.dims,k),'econ'); A{k}(:,j)=a(:,1);
    end
end
E=J*Q*C-C*diag(lambda);
liftResidual=sqrt(max(0,trace(E.'*Q*E)))/max(1,norm(lambda));
assert(liftResidual<=max(1e-7,100*o.eigTol),'logercp:EigenResidual','Bad lifted cPCA residual.');
info.liftResidual=liftResidual; info.retainedGramRank=numel(l);
out=struct('A',{A},'eigenvalues',lambda,'eigInfo',info);
end
