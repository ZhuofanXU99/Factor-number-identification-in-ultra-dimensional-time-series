function D = cache_dataset(D,backend,memoryMiB)
%CACHE_DATASET Exact mode matricizations of stored data; no random draws.
if strcmp(backend,'files'), return; end
K=numel(D.dims);
% Include original Y, all K matricizations and one permutation temporary.
required=8*((K+2)*D.d*D.n+4*max(D.counts)*D.n)/1024^2;
assert(required<memoryMiB,'logercp:Memory', ...
    'Cached backend needs %.0f MiB; use files or raise memoryMiB.',required);
Y=zeros(D.d,D.n);
for b=1:numel(D.starts)
    idx=D.starts(b)+(0:D.counts(b)-1); Y(idx,:)=logercp.read_block(D,b);
end
D.mode=cell(1,K); X=reshape(Y,[D.dims D.n]);
for k=1:K
    others=[1:k-1,k+1:K];
    D.mode{k}=reshape(permute(X,[others,k,K+1]),[],D.dims(k)*D.n);
end
end
