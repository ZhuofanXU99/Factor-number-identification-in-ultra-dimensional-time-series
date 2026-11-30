function out = cpca(X,r,userOptions)
%CPCA Han et al. (2024), Algorithm 1, single positive lag.
if nargin<3, userOptions=struct; end
o=cpfm.options(userOptions); D=cpfm.prepare(X);
validateattributes(r,{'numeric'},{'scalar','integer','nonnegative','<=',D.d});
assert(o.h<D.T,'cpfm:Lag','h must be smaller than T.');
A=cell(1,D.K); for k=1:D.K, A{k}=zeros(D.dims(k),r); end
if r==0
    out=struct('A',{A},'eigenvalues',[],'eigInfo',struct,'options',o); return;
end
if strcmp(o.backend,'dense') || D.d<=o.denseThreshold || r>=D.d-1
    S=cpfm.sym_lag(D.vec,o.h);
else
    n=D.T-o.h; L=D.vec(:,1:n); R=D.vec(:,1+o.h:end);
    S=@(v) (L*(R.'*v)+R*(L.'*v))/(2*n);
end
[U,lambda,eigInfo]=cpfm.leading_eigen(S,r,o,D.d);
for i=1:r
    for k=1:D.K
        [v,~,~]=svd(cpfm.mode_unfold(U(:,i),D.dims,k),'econ');
        A{k}(:,i)=v(:,1);
    end
end
out=struct('A',{A},'eigenvalues',lambda,'eigInfo',eigInfo,'options',o);
end
