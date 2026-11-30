function [A,modes] = loadings(dims,r)
%LOADINGS Dense modewise orthonormal CP loadings, first tensor mode fastest.
validateattributes(dims,{'numeric'},{'vector','integer','positive','finite'});
validateattributes(r,{'numeric'},{'scalar','integer','nonnegative','finite'});
if any(dims<r), error('loger:ModeSize','Each mode dimension must be >= r.'); end
if r==0, A=zeros(prod(dims),0); modes=cell(1,numel(dims)); return; end
modes=cell(1,numel(dims));
for k=1:numel(dims)
    [Ak,Rk]=qr(randn(dims(k),r),0); s=sign(diag(Rk)); s(s==0)=1;
    modes{k}=bsxfun(@times,Ak,s.');
end
A=modes{1};
for k=2:numel(dims)
    next=zeros(size(A,1)*dims(k),r);
    for j=1:r, next(:,j)=kron(modes{k}(:,j),A(:,j)); end
    A=next;
end
end
