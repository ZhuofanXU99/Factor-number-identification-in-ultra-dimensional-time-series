function scores = stream_scores(D,B)
%STREAM_SCORES Recover w*f through the full product of current mode duals.
r=size(B{1},2); scores=zeros(r,D.n); if r==0, return; end
if isfield(D,'mode')
    k=numel(D.dims); Z=logercp.stream_project(D,B,k);
    for i=1:r, scores(i,:)=B{k}(:,i).'*Z((i-1)*D.dims(k)+(1:D.dims(k)),:); end
    return;
end
for b=1:numel(D.starts)
    idx=D.starts(b)+(0:D.counts(b)-1);
    V=logercp.basis_rows(B,idx,D.dims);
    scores=scores+V.'*logercp.read_block(D,b);
end
end
