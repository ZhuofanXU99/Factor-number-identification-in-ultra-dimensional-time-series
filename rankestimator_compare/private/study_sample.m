function s=study_sample(c,z,b)
% Exact Gaussian CP model shared across geometries and correlation conditions.
dimsTable=[40 80 120;80 160 240;160 320 480;320 640 960];
theta=[2.4 2.2 2;2.4 2.2 .76;2.4 .76 .62];
phi=[.65 -.35 .20;.65 -.35 -.88;.65 -.88 .45];
s.dims=dimsTable(z,:); s.d=prod(s.dims); s.T=160*2^(z-1); s.n=s.T+24;
s.caseId=c; s.sizeId=z; s.rep=b; s.key=1000000*z+10000*c+b;
s.stream=@(tag) RandStream('Threefry','Seed',s.key+100000000*tag);
s.idx=[1:3 5:9 11:12]; p=numel(s.idx);
U=.4*eye(3)+.6*ones(3); mixing=chol(U);
k=s.stream(1); sp=s.stream(2); s.A=cell(3,1); gram=ones(12);
for j=1:3
    dj=s.dims(j); [D,R]=qr(randn(k,dj,3),0); D=D.*sign(diag(R))';
    h=ceil(sqrt(dj)); ii=sort(randperm(sp,dj,h));
    [F,R]=qr(randn(sp,h,3),0); S=zeros(dj,3); S(ii,:)=F.*sign(diag(R))';
    M=[D,D*mixing,S,S*mixing]; s.A{j}=M; gram=gram.*(M'*M);
end
s.chol=chol(gram(s.idx,s.idx)); s.coords=s.chol'\gram(s.idx,:);
assert(norm(s.coords'*s.coords-gram,'fro')<1e-10)
u=s.stream(3); U=zeros(3,s.n); U(:,1)=randn(u,3,1); w=phi(c,:)';
for t=2:s.n
    U(:,t)=w.*U(:,t-1)+sqrt(1-w.^2).*randn(u,3,1);
end
s.F=U; s.w=sqrt(sqrt(2)*theta(c,:)'*sqrt(s.d/s.T));
s.Z=randn(s.stream(4),p,s.n);
r=s.stream(5); s.B=triu(randn(r,s.n),1);
% Marsaglia--Tsang gamma sampler for the exact Bartlett chi-square diagonal.
a=((s.d-p)-(0:s.n-1))/2-1/3; gam=zeros(size(a)); idx=1:s.n; rngGamma=s.stream(6);
while ~isempty(idx)
    x=randn(rngGamma,1,numel(idx)); u=rand(rngGamma,1,numel(idx)); v=(1+x./sqrt(9*a(idx))).^3;
    ok=v>0 & log(u)<0.5*x.^2+a(idx).*(1-v+log(max(v,realmin)));
    gam(idx(ok))=a(idx(ok)).*v(ok); idx=idx(~ok);
end
s.B(1:s.n+1:end)=sqrt(2*gam);
s.Qbase=s.B'*s.B;
end
