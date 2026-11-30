function G = cp_gram(A,B)
%CP_GRAM Gram/cross-Gram of CP basis columns without ambient tensors.
assert(numel(A)==numel(B)); G=ones(size(A{1},2),size(B{1},2));
for k=1:numel(A), G=G.*(A{k}.'*B{k}); end
end
