function Y = mode_product(X,L,k)
%MODE_PRODUCT Multiply axis k by L; preserve all other axes (including time).
s=size(X); p=[k,1:k-1,k+1:numel(s)];
assert(size(L,2)==s(k),'cpfm:Shape','Incompatible mode product.');
v=s(p); Z=L*reshape(permute(X,p),s(k),[]); v(1)=size(L,1);
Y=ipermute(reshape(Z,v),p);
end
