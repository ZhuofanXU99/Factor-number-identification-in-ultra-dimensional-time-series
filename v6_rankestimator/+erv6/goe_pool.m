function out=goe_pool(T,batch,seedbase,count)
% One fixed independent batch; exact tridiagonal GOE distribution.
seed=seedbase+T*1000+batch;rng(seed,'twister');tic;
a=sqrt(2/T)*randn(T,count);
b=sqrt(2*loger.gamma_rand(repmat((T-1:-1:1)'/2,1,count))/T);
if exist('goe_top2_mex','file')==3
 ev=goe_top2_mex(a,b);
else
 ev=zeros(2,count); v0=ones(T,1)/sqrt(T);
 for j=1:count
  W=spdiags(a(:,j),0,T,T)+sparse(1:T-1,2:T,b(:,j),T,T)+sparse(2:T,1:T-1,b(:,j),T,T);
  [V,D,flag]=eigs(W,2,'largestreal',struct('tol',1e-11,'maxit',4000,'v0',v0));
  assert(flag==0 && norm(W*V-V*D,'fro')/max(1,norm(W,'fro'))<1e-9);
  ev(:,j)=sort(diag(D),'descend');
 end
end
out=struct('eta',ev(2,:)./ev(1,:),'top2',ev,'seed',seed,'T',T,'seconds',toc,'generator','exact_beta1_tridiagonal');
end
