function [out,trace] = stream_hope(D,A,o)
%STREAM_HOPE Exact Algorithm 2 update order, using block contractions.
% Uses dependency dual/eigen/lag/projector functions, without modifying +cpfm.
trace={}; K=numel(D.dims); r=size(A{1},2); B=cell(1,K); nFloored=0; minGram=Inf;
for k=1:K
    norms=sqrt(sum(A{k}.^2,1)); assert(all(norms>0));
    A{k}=bsxfun(@rdivide,A{k},norms);
    [B{k},g]=cpfm.dual(A{k},o.gramFloor);
    if r>0, minGram=min(minGram,g.minEigenvalue); end
    nFloored=nFloored+g.nFloored;
end
changes=zeros(o.maxIter,1); converged=(r==0); it=0; maxResidual=0;
for it=1:o.maxIter
    if r==0, it=0; break; end
    old=A;
    for k=1:K
        Z=logercp.stream_project(D,B,k); fresh=A{k}; dk=D.dims(k);
        for i=1:r
            z=Z((i-1)*dk+(1:dk),:);
            [v,~,ei]=cpfm.leading_eigen(cpfm.sym_lag(z,o.h),1,o);
            maxResidual=max(maxResidual,ei.residual);
            if v.'*old{k}(:,i)<0, v=-v; end
            fresh(:,i)=v;
        end
        A{k}=fresh; [B{k},g]=cpfm.dual(A{k},o.gramFloor);
        minGram=min(minGram,g.minEigenvalue); nFloored=nFloored+g.nFloored;
        if nargout>1, trace{it,k}=A; end %#ok<AGROW>
    end
    for k=1:K
        for i=1:r, changes(it)=max(changes(it),cpfm.projector_distance(A{k}(:,i),old{k}(:,i))); end
    end
    if changes(it)<=o.tol, converged=true; break; end
end
if r==0, minGram=NaN; end
% Final mode contraction already uses the final duals of all other modes.
scores=zeros(r,D.n);
for i=1:r, scores(i,:)=B{K}(:,i).'*Z((i-1)*D.dims(K)+(1:D.dims(K)),:); end
out=struct('A',{A},'B',{B},'scores',scores,'weights',sqrt(mean(scores.^2,2)), ...
    'converged',converged,'iterations',it,'change',changes(1:it), ...
    'nFloored',nFloored,'minGramEigenvalue',minGram,'maxResidual',maxResidual);
end
