function z=null_draw(n,d,H,seed)
rng(seed,'twister');t=tic;des=seasonal.design(n);W=loger.wishart_gram(n,d);K=seasonal.project_gram(W,des.Q);o=loger.options();o.eigenMethod='eigs';up=zeros(H,1);lo=up;res=up;fallback=false(H,1);
for h=1:H
 G=seasonal.build_gh(K,d,H,h,des.Q);[up(h),lo(h),ei]=loger.edge_eigenvalues(G,1,o);res(h)=ei.maxResidual;fallback(h)=ei.fallback;
end
z=struct('M',max(loger.log_scores([up;lo])),'up',up,'lo',lo,'seconds',toc(t),'maxResidual',max(res),'fallbackCount',sum(fallback),'seed',seed,'sigma2hat',trace(K)/(d*(n-des.p)));
end
