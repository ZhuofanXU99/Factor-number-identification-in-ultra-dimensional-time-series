function fit=t3rank(pos,k,v,dim,K,cn)
% Form the nonzero part of the vertical stack of matricized hard-thresholded
% cross covariances. Its squared singular values equal the spectrum in (9).
q=floor(min(dim)/2); fit.lambda=zeros(q+1,3);
[I,J,H]=ind2sub(dim,pos(:)); ijh=[I,J,H];
for j=1:3
    rest=setdiff(1:3,j);
    rr=ijh(:,j)+(k(:)-1)*dim(j);
    cc=ijh(:,rest(1))+dim(rest(1))*(ijh(:,rest(2))-1);
    [~,~,ridx]=unique(rr); [~,~,cidx]=unique(cc);
    if ~isempty(pos)
        A=sparse(ridx,cidx,v(:)); assert(nnz(A)==numel(v))
        if size(A,2)<=size(A,1), M=full(A'*A); else, M=full(A*A');end
        lam=sort(eig((M+M')/2),'descend');
        l=min(q+1,numel(lam));fit.lambda(1:l,j)=max(0,lam(1:l));
    end
end
L=log1p(fit.lambda);
fit.ratios=(L(2:end,:)+cn)./(L(1:end-1,:)+cn);
[~,fit.modes]=min(fit.ratios,[],1); fit.rank=max(fit.modes);
fit.kept=accumarray(k(:),1,[K,1]); fit.allZero=isempty(v);
fit.ties=sum(fit.ratios==min(fit.ratios,[],1),1);
assert(all(isfinite(fit.ratios(:))))
end
