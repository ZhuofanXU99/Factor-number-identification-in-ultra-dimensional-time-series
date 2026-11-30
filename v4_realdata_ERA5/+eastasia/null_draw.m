function z=null_draw(c,name,seed)
rng(seed,'twister');t=tic;time=eastasia.times(name);des=eastasia.design(time);W=loger.wishart_gram(numel(time),c.d);K=seasonal.project_gram(W,des.Q);o=loger.options();o.eigenMethod='eigs';up=zeros(c.H,1);lo=up;res=up;fallback=false(c.H,1);
for h=1:c.H,G=eastasia.build_gh(K,c.d,time,c.H,h,des.Q);[up(h),lo(h),ei]=loger.edge_eigenvalues(G,1,o);res(h)=ei.maxResidual;fallback(h)=ei.fallback;end
z=struct('M',max(loger.log_scores([up;lo])),'up',up,'lo',lo,'seconds',toc(t),'maxResidual',max(res),'fallbackCount',sum(fallback),'seed',seed,'sigma2hat',trace(K)/(c.d*(numel(time)-des.p)));
end
