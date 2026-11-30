function out = hope(X,initial,userOptions)
%HOPE Algorithm 2 (ISO), with supplied cPCA warm start.
% Update all components of a mode, then its dual. New duals used by later modes.
if nargin<3, userOptions=struct; end
o=cpfm.options(userOptions); D=cpfm.prepare(X);
if isstruct(initial), A=initial.A; else, A=initial; end
assert(iscell(A) && numel(A)==D.K,'cpfm:Shape','Invalid initial loading cells.');
r=size(A{1},2);
assert(r<=min(D.dims),'cpfm:Rank','HOPE requires r<=min(dims); rank is not clipped.');
assert(o.h<D.T,'cpfm:Lag','h must be smaller than T.');
B=cell(1,D.K); minGram=Inf; nFloored=0;
for k=1:D.K
    assert(isequal(size(A{k}),[D.dims(k),r]) && all(isfinite(A{k}(:))), ...
        'cpfm:Shape','Invalid loading shape or nonfinite values.');
    if r>0
        norms=sqrt(sum(A{k}.^2,1)); assert(all(norms>0),'cpfm:ZeroLoading','Zero loading.');
        A{k}=bsxfun(@rdivide,A{k},norms);
    end
    [B{k},g]=cpfm.dual(A{k},o.gramFloor);
    if r>0, minGram=min(minGram,g.minEigenvalue); end
    nFloored=nFloored+g.nFloored;
end
change=zeros(o.maxIter,1); oneStep=A; converged=(r==0); m=0;
projectedEigenvalues=nan(D.K,r);
if r>0
    for m=1:o.maxIter
        old=A;
        for k=1:D.K
            fresh=A{k};
            for i=1:r
                Z=cpfm.project_mode(D,B,i,k);
                [a,lambda]=cpfm.leading_eigen(cpfm.sym_lag(Z,o.h),1,o);
                if a.'*old{k}(:,i)<0, a=-a; end
                fresh(:,i)=a; projectedEigenvalues(k,i)=lambda;
            end
            A{k}=fresh;
            [B{k},g]=cpfm.dual(A{k},o.gramFloor);
            minGram=min(minGram,g.minEigenvalue); nFloored=nFloored+g.nFloored;
        end
        for k=1:D.K
            for i=1:r
                change(m)=max(change(m),cpfm.projector_distance(A{k}(:,i),old{k}(:,i)));
            end
        end
        if m==1, oneStep=A; end
        if change(m)<=o.tol, converged=true; break; end
    end
end
out=cpfm.recover(D,A,B,o.recoverSignal);
if r==0, minGram=NaN; end
out.A=A; out.B=B; out.oneStepA=oneStep; out.iterations=m;
out.converged=converged; out.change=change(1:m); out.minGramEigenvalue=minGram;
out.nFloored=nFloored; out.projectedEigenvalues=projectedEigenvalues; out.options=o;
end
