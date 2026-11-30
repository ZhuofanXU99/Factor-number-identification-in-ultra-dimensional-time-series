function [V,coords] = basis_rows(A,indices,dims,skipMode)
%BASIS_ROWS Selected rows of a CP basis; first mode varies fastest.
if nargin<4, skipMode=0; end
indices=double(indices(:)); r=size(A{1},2); K=numel(dims);
assert(all(indices>=1 & indices<=prod(dims)));
coords=zeros(numel(indices),K); V=ones(numel(indices),r); stride=1;
for k=1:K
    coords(:,k)=mod(floor((indices-1)/stride),dims(k))+1; stride=stride*dims(k);
    if k~=skipMode, V=V.*A{k}(coords(:,k),:); end
end
end
