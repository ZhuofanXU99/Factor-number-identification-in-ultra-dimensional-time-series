function D = prepare(X)
%PREPARE Time is the last axis. Cache contractions; no sample demeaning.
if isstruct(X) && isfield(X,'cpfmPrepared') && X.cpfmPrepared
    D=X; return;
end
validateattributes(X,{'double'},{'real','finite','nonempty'});
s=size(X); K=numel(s)-1;
assert(K>=2 && all(s>=2),'cpfm:Shape', ...
    'Use a real double array [d1,...,dK,T], K>=2 and every dimension>=2.');
D=struct('cpfmPrepared',true,'dims',s(1:K),'K',K,'T',s(end), ...
    'd',prod(s(1:K)),'vec',reshape(X,[],s(end)),'mode',{cell(1,K)});
for k=1:K
    others=[1:k-1,k+1:K];
    D.mode{k}=reshape(permute(X,[others,k,K+1]),[],s(k)*D.T);
end
end
