function U = basis(A)
%BASIS Column i = kron(a_iK,...,a_i1), consistent with MATLAB vec.
assert(iscell(A) && ~isempty(A),'cpfm:Basis','A must be a nonempty cell array.');
r=size(A{1},2); U=ones(1,r);
for k=1:numel(A)
    assert(size(A{k},2)==r,'cpfm:Basis','All modes need the same column count.');
    V=zeros(size(U,1)*size(A{k},1),r);
    for i=1:r, V(:,i)=kron(A{k}(:,i),U(:,i)); end
    U=V;
end
end
