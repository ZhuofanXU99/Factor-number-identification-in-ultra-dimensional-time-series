function M = mode_unfold(u,dims,k)
%MODE_UNFOLD Matricize a single spatial tensor, retaining ascending other axes.
K=numel(dims); assert(numel(u)==prod(dims),'cpfm:Shape','Incorrect tensor size.');
M=reshape(permute(reshape(u,dims),[k,1:k-1,k+1:K]),dims(k),[]);
end
