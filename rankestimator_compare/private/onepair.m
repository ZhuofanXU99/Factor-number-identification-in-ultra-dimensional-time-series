function [res,elapsed,P,Echeck]=onepair(z,b,rho,edge,validate)
s0=tic; P=design_t3(z,rho); s=study_sample(1,z,b);
assert(s.n==P.n && s.d==P.d && norm(s.w.^2-P.w2)<1e-10)
n=P.n; d=P.d; K=P.K; V=P.V;
if rho>0
    [~,F]=sample_signal(s,1,rho);
    assert(norm(F-P.H*s.F,'fro')<1e-12)
    s.F=F;
end
assert(isscalar(edge) && edge>0)
% Common random support inside a prespecified coarse region. Random orientation
% on its two-dimensional complement fixes the sums but not the individual loads.
geom=s.stream(21); e=ones(3,1)/sqrt(3); u=P.h/sqrt(3);
U=[e,null(e')]; W=[u,null(u')];
A=cell(3,2); rows=zeros(3,3);
for j=1:3
    rows(:,j)=sort(randperm(geom,P.b(j),3))';
    [q,r]=qr(randn(geom,2,2),0); q=q*diag(sign(diag(r)));
    a=U*blkdiag(1,q)*W';
    A{j,1}=a; A{j,2}=a*P.C;
    assert(max(abs(a'*ones(3,1)-P.h))<1e-12)
    assert(norm(a'*a-eye(3),'fro')<1e-12 && norm(A{j,2}'*A{j,2}-P.C'*P.C,'fro')<1e-12)
    assert(all(abs([a(:);reshape(A{j,2},[],1)])>1e-12))
end
[i,j,l]=ndgrid(1:P.b(1),1:P.b(2),1:P.b(3));
block=sub2ind(P.dim,i(:),j(:),l(:));
[i,j,l]=ndgrid(rows(:,1),rows(:,2),rows(:,3));
ids=sub2ind(P.b,i(:),j(:),l(:));
outside=true(d,1);outside(block)=false;outidx=find(outside);clear outside
noiseSeed=900000000+s.key; rngE=RandStream('mt19937ar','Seed',noiseSeed);
E=randn(rngE,n,V); Y=cell(1,2);
Z=zeros(n,2*K); xi=zeros(n,2); signal=s.w.*s.F;
for a=1:2
    B=zeros(27,3);
    for h=1:3,B(:,h)=kron(A{3,a}(:,h),kron(A{2,a}(:,h),A{1,a}(:,h)));end
    assert(norm(B'*B-(A{1,a}'*A{1,a}).^3,'fro')<1e-11 && nnz(B)==81)
    Y{a}=E;Y{a}(:,ids)=E(:,ids)+signal'*B';
    % Estimator sees only observations in the coarse box, not support or loadings.
    xi(:,a)=P.amp*sum(Y{a},2)/sqrt(V);
    v=xi(:,a)-mean(xi(:,a));
    for k=1:K
        x=[zeros(k,1);v(1:n-k)]/(n-k);
        Z(:,(a-1)*K+k)=x-mean(x);
    end
end
% (8) at each lag for every observed coordinate, including pure noise.
% A shared time Gram gives both ER3 fits without writing any data tensor.
step=16384; nb=ceil(numel(outidx)/step);
hits=cell(nb+1,2); Q0=zeros(n); t=tic;
for a=1:2,hits{1,a}=kept(block,Y{a}'*Z(:,(a-1)*K+(1:K)),P.delta);end
if validate, dense=zeros(n,d);end
tPrep=toc(s0);
for q=1:nb
    jj=outidx(1+(q-1)*step:min(q*step,numel(outidx)));
    N=randn(rngE,n,numel(jj));
    if validate,dense(:,jj)=N;end
    Q0=Q0+N*N'; cc=N'*Z;
    hits{q+1,1}=kept(jj,cc(:,1:K),P.delta);
    hits{q+1,2}=kept(jj,cc(:,K+1:end),P.delta);
end
tStream=toc(t);clear N cc
res=struct([]); Echeck=[];
for a=1:2
    Q=Q0+Y{a}*Y{a}'; tt=tic;
    [er,lag]=er_estimator(Q,d,P.T,24,edge,3,struct('rbar',8,'pairTol',.1));erSec=toc(tt);
    tt=tic; H=vertcat(hits{:,a}); logfit=t3rank(H(:,1),H(:,2),H(:,3),P.dim,K,P.ridge); rankSec=toc(tt);
    if validate
        dense(:,block)=Y{a};
        Echeck(a,:)=validate_dense(dense,block,xi(:,a),P,H,logfit,Q,er,edge);
    end
    res(a).g=a+4;res(a).er=er;res(a).lag=lag;res(a).logfit=logfit;res(a).erSec=erSec;
    res(a).rankSec=rankSec;res(a).traceQ=trace(Q);res(a).hits=H;
    assert(isfinite(er.rHat) && numel(lag)==24 && all(logfit.kept<=d))
end
elapsed=toc(s0);
end
function H=kept(pos,C,delta)
[i,j]=find(abs(C)>=delta);
if isempty(i),H=zeros(0,3);else,H=[reshape(pos(i),[],1),j,C(sub2ind(size(C),i,j))];end
end
