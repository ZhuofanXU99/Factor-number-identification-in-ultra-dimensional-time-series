function sp=spectra(Q,d,T,H,k)
if nargin<5,k=12;end
if k==1
 % Calibration requests only the two extremes. The imported spectra wrapper
 % requires rbar>=1; call its audited edge solver directly with k=1.
 sig=trace(Q)/(d*(T+H));assert(isfinite(sig) && sig>0);
 sp=struct('upper',zeros(H,1),'lower',zeros(H,1),'eigenInfo',{cell(H,1)},'fallbackCount',0,'sigma2hat',sig);
 op=loger.options();
 for h=1:H
  G=loger.build_gh(Q,d,T,h,sig);
  [u,l,ei]=loger.edge_eigenvalues(G,1,op);
  sp.upper(h)=u;sp.lower(h)=l;sp.eigenInfo{h}=ei;
  sp.fallbackCount=sp.fallbackCount+double(ei.fallback);
 end
 return
end
op=loger.options();op.rbar=max(1,k-1);
sp=loger.spectra_gram(Q,d,T,H,op);sp.lower=sp.lowerMagnitude;
end
