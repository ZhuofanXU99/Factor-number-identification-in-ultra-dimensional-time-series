function [U,lambda,info] = leading_eigen(S,r,o,n)
%LEADING_EIGEN Largest ALGEBRAIC eigenvalues, never largest magnitude/SVD.
if nargin<4, n=size(S,1); end
assert(r>=1 && r<=n && r==fix(r),'cpfm:Rank','Invalid eigenvector count.');
isop=isa(S,'function_handle');
info=struct('flag',0,'denseFallback',false,'residual',NaN);
if ~isop && (n<=o.denseThreshold || r>=n-1)
    [V,L]=eig((S+S.')/2); [z,ix]=sort(real(diag(L)),'descend');
    U=V(:,ix(1:r)); lambda=z(1:r);
else
    eo=struct('issym',true,'isreal',true,'tol',o.eigTol,'maxit',o.eigMaxIter);
    eo.v0=sin((1:n)'*sqrt(2)); eo.v0=eo.v0/norm(eo.v0);
    eo.p=min(n,max(20,2*r+4)); flag=1; fail='';
    try
        if isop, [U,L,flag]=eigs(S,n,r,'largestreal',eo);
        else, [U,L,flag]=eigs(S,r,'largestreal',eo); end
    catch ME
        fail=ME.message;
    end
    if flag~=0
        assert(n<=o.denseFallbackLimit,'cpfm:Eigensolver', ...
            'eigs failed, and dense fallback exceeds limit: %s',fail);
        if isop, S=S(eye(n)); isop=false; end
        [V,L]=eig((S+S.')/2); [z,ix]=sort(real(diag(L)),'descend');
        U=V(:,ix(1:r)); lambda=z(1:r); info.denseFallback=true;
    else
        [lambda,ix]=sort(real(diag(L)),'descend'); U=U(:,ix);
    end
    info.flag=flag;
end
U=real(U);
for j=1:r
    U(:,j)=U(:,j)/norm(U(:,j));
    [~,a]=max(abs(U(:,j))); if U(a,j)<0, U(:,j)=-U(:,j); end
end
if isop, SU=S(U); else, SU=S*U; end
info.residual=norm(SU-U*diag(lambda),'fro')/max(1,norm(SU,'fro'));
assert(info.residual<=max(1e-7,100*o.eigTol),'cpfm:Eigensolver','Large eigen residual.');
end
