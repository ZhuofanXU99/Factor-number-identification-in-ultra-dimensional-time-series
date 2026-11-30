function [out,path,sp] = estimate_gram(Q,d,T,H,cT,opts)
%ESTIMATE_GRAM Estimate the strong-factor count from a time Gram matrix.
if nargin<6, opts=loger.options(); end
sp = loger.spectra_gram(Q,d,T,H,opts);
[out,path] = loger.scan_spectra(sp,cT,opts);
end
