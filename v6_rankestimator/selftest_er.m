function selftest_er
c=erv6.config;rng(730010,'twister');xi=.98;rbar=8;
ths={[.50 .60 .70 .99 .995 .998 .999 .999 .999 .999 .999], ...
 [.50 .99 .70 .99 .995 .998 .999 .999 .999 .999 .999], ...
 [.99 .99 .70 .99 .995 .998 .999 .999 .999 .999 .999]};
expected=[3 3;1 3;0 3];
for i=1:3
 x=100*cumprod([1 ths{i}]);assert(er_branch(x,xi,8,1)==expected(i,1));assert(er_branch(x,xi,8,3)==expected(i,2));
end
assert(er_branch(100*cumprod([1 repmat(.99,1,11)]),xi,8,3)==0);
[r,st]=er_branch(100*cumprod([1 repmat(.5,1,8) .99 .99 .99]),xi,8,3);assert(r==8 && strcmp(st,'confirmed_at_cap'));
[r,st]=er_branch(2.^-(0:11),.5,8,3);assert(r==8 && strcmp(st,'no_plateau_cap'));
assert(loger_branch_v6(2*ones(1,9),.01,8)==0);
assert(loger_branch_v6(2*exp([.06 .03 0 0]),.04,3)==2);
assert(loger_branch_v6([3 3 3 2 2 2 2 2 2],.01,8)==3);
x=2*exp([.04 .02 0 0]);L=log1p(max(x(1)/2-1,0));assert(loger_branch_v6(x,L,3)==0);
for q=1:500
 x=sort(2+8*rand(12,1),'descend'); cs=[.001 .01 .03 .1 .3];rc=arrayfun(@(z)loger_branch_v6(x,z,8),cs);assert(all(diff(rc)<=0));
 xx=[.7 .8 .9 .95 .99];e1=arrayfun(@(z)er_branch(x,z,8,1),xx);e3=arrayfun(@(z)er_branch(x,z,8,3),xx);
 assert(all(diff(e1)>=0) && all(diff(e3)>=0) && all(e3>=e1));
end
B=999;assert(isequal((B+1)-floor((B+1)./c.den),[950 995 999]));assert(isequal(ceil(500./c.den),[25 3 1]));
% Explicit Gram formula, orientation and variance scaling.
Y=randn(60,32);Q=Y'*Y;T=28;h=3;s=trace(Q)/(60*32);
G=loger.build_gh(Q,60,T,h,s);S=Y(:,h+(1:T))'*Y(:,1:T)/60;Bh=diag(ones(T-h,1),h);
Gref=sqrt(60/(2*T))/s*(S+S'-s*(Bh+Bh'));assert(norm(G-Gref,'fro')<1e-12);
assert(norm(G-loger.build_gh(49*Q,60,T,h,49*s),'fro')<1e-12);
% Scan tests: zero, unequal, H acceptance and terminal max.
sp=struct('upper',[4 2*ones(1,11);4 3 2*ones(1,10)],'lower',[3 2*ones(1,11);4 3 2*ones(1,10)]);
cal=struct('logC',.01,'erXi',.98);[o,p]=scan_method(sp,'loger',1,cal,8,.1);assert(o.stopLag==2 && o.accepted && o.rHat==2);
sp.lower(2,1)=3.5;[o,~]=scan_method(sp,'loger',1,cal,8,.1);assert(~o.accepted && o.rHat==2);
sp.upper=2*ones(2,12);sp.lower=sp.upper;[o,~]=scan_method(sp,'loger',1,cal,8,.1);assert(o.rHat==0 && o.stopLag==1);
sp.degenerate=true;[o,p]=scan_method(sp,'loger',1,cal,8,.1);assert(o.rHat==0 && o.stopLag==2 && all(isinf([p.chi])));
% Exact tridiagonal eigenvalues against dense eig on identical entries.
n=24;m=2500;aa=sqrt(2/n)*randn(n,m);bb=sqrt(2*loger.gamma_rand(repmat((n-1:-1:1)'/2,1,m))/n);
e=goe_top2_mex(aa,bb);
for j=1:5,ed=sort(eig(diag(aa(:,j))+diag(bb(:,j),1)+diag(bb(:,j),-1)),'descend');assert(max(abs(ed(1:2)-e(:,j)))<1e-12);end
ed=zeros(2,m);off=zeros(m,1);diagv=off;
for j=1:m,Z=randn(n);W=(Z+Z')/sqrt(2*n);a=sort(eig(W),'descend');ed(:,j)=a(1:2);off(j)=W(1,2);diagv(j)=W(1,1);end
assert(abs(var(off)*n-1)<.1 && abs(var(diagv)*n/2-1)<.1);
eta=e(2,:)./e(1,:);etad=ed(2,:)./ed(1,:);
ks=ks2(eta,etad);assert(ks<.07 && max(abs(mean(e,2)-mean(ed,2)))<.04);
% Wishart versus explicit iid Gaussian: diagonal and off-diagonal moments.
m=3000;n=6;df=30;wx=zeros(m,2);wz=wx;
for j=1:m,W=loger.wishart_gram(n,df);Z=randn(df,n);D=Z'*Z;wx(j,:)=[W(1,1) W(1,2)];wz(j,:)=[D(1,1) D(1,2)];end
assert(abs(mean(wx(:,1))-df)<.5 && abs(mean(wz(:,1))-df)<.5);
assert(abs(var(wx(:,2))/df-1)<.12 && ks2(wx(:,1),wz(:,1))<.07);
report=struct('passed',true,'propertySpectra',500,'goeDistributionDraws',2500,'wishartDistributionDraws',m,'goeKS',ks,'tridiagonalTopMeans',mean(e,2),'denseGOETopMeans',mean(ed,2),'date',datestr(now));
if ~exist(fullfile(c.root,'validation'),'dir'),mkdir(fullfile(c.root,'validation'));end
save(fullfile(c.root,'validation','selftests.mat'),'report');
fprintf('All scientific self-tests passed; dense vs tridiagonal GOE KS=%.4f.\n',ks);
end
function d=ks2(x,y)
x=sort(x(:));y=sort(y(:));z=sort([x;y]);fx=sum(x<=z',1)/numel(x);fy=sum(y<=z',1)/numel(y);d=max(abs(fx-fy));
end
