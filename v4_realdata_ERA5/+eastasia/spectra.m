function sp=spectra(K,d,time,H,Q,rbar)
[a,~]=eastasia.pairs(time,1,H);T=numel(a);o=loger.options();o.rbar=rbar;o.eigenMethod='eigs';if numel(time)>1024,o.eigenMethod='full';end;loger.validate_options(o,T);
sp=struct('T',T,'H',H,'d',d,'sigma2hat',trace(K)/(d*(numel(time)-size(Q,2))),'upper',zeros(H,rbar+1),'lowerMagnitude',zeros(H,rbar+1),'seconds',zeros(H,1),'methods',{cell(H,1)},'fallbackCount',0,'eigenInfo',{cell(H,1)},'degenerate',false);
if sp.sigma2hat==0,assert(all(K(:)==0));sp.degenerate=true;sp.methods(:)={'degenerate'};return;end
for h=1:H,t=tic;G=eastasia.build_gh(K,d,time,H,h,Q);[up,lo,ei]=loger.edge_eigenvalues(G,rbar+1,o);sp.upper(h,:)=up';sp.lowerMagnitude(h,:)=lo';sp.eigenInfo{h}=ei;sp.seconds(h)=toc(t);sp.methods{h}=ei.method;sp.fallbackCount=sp.fallbackCount+ei.fallback;end
end
