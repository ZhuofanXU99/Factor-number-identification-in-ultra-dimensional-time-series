function Z = stream_project(D,B,k)
%STREAM_PROJECT All component mode-k contractions from the same fixed data.
% Blocks of dk rows in Z correspond to components, each with n time columns.
r=size(B{1},2); dk=D.dims(k); Z=zeros(dk*r,D.n);
if r==0, return; end
if isfield(D,'mode')
    others=[1:k-1,k+1:numel(D.dims)];
    V=cpfm.basis(B(others));
    P=V.'*D.mode{k};
    Z=reshape(permute(reshape(P,[r dk D.n]),[2 1 3]),dk*r,D.n);
    return;
end
for b=1:numel(D.starts)
    idx=D.starts(b)+(0:D.counts(b)-1);
    [weights,coord]=logercp.basis_rows(B,idx,D.dims,k);
    ri=bsxfun(@plus,coord(:,k),(0:r-1)*dk);
    ci=repmat((1:numel(idx))',1,r);
    P=sparse(ri(:),ci(:),weights(:),dk*r,numel(idx));
    Z=Z+P*logercp.read_block(D,b);
end
end
