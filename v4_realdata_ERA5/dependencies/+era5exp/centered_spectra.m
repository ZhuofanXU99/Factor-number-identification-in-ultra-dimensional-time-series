function sp=centered_spectra(Q,d,H,c)
%CENTERED_SPECTRA All lag edges using shared centered Gram and variance.
n=size(Q,1); T=n-H; o=loger.options(); o.rbar=c.rbar; o.eigenMethod=c.eigenMethod; loger.validate_options(o,T);
sp=struct('T',T,'H',H,'d',d,'sigma2hat',trace(Q)/(d*(n-1)),'upper',zeros(H,o.rbar+1),'lowerMagnitude',zeros(H,o.rbar+1),'seconds',zeros(H,1),'methods',{cell(H,1)},'fallbackCount',0,'eigenInfo',{cell(H,1)},'degenerate',false);
if sp.sigma2hat==0,assert(all(Q(:)==0));sp.degenerate=true;sp.methods(:)={'degenerate'};return;end
for h=1:H
 ticH=tic; G=era5exp.build_centered_gh(Q,d,H,h);
 [up,lo,ei]=loger.edge_eigenvalues(G,o.rbar+1,o);sp.upper(h,:)=up';sp.lowerMagnitude(h,:)=lo';sp.eigenInfo{h}=ei;sp.seconds(h)=toc(ticH);sp.methods{h}=ei.method;sp.fallbackCount=sp.fallbackCount+double(ei.fallback);
end
end
