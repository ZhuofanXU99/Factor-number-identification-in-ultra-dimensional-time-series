function [Q,info] = simulate_gram(dims,T,H,beta,phi,sigma2,backend,memoryMiB)
%SIMULATE_GRAM Gaussian orthogonal CP model, exact in distribution.
% beta=[] and phi=[] generate pure noise. Weights=beta*(d/T)^(1/4).
% bartlett_exact never allocates an ambient d-by-(T+H) tensor matrix.
% direct generates dense modewise loadings and the ambient observation matrix.
if nargin<7, backend='bartlett_exact'; end
if nargin<8, memoryMiB=1024; end
validateattributes(dims,{'numeric'},{'vector','nonempty','integer','positive','finite'});
validateattributes(T,{'numeric'},{'scalar','integer','>=',2,'finite'});
validateattributes(H,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(sigma2,{'numeric'},{'scalar','real','positive','finite'});
validateattributes(memoryMiB,{'numeric'},{'scalar','real','positive','finite'});
if ~isnumeric(beta) || ~isreal(beta) || any(~isfinite(beta(:))) || any(beta(:)<=0)
    error('loger:Beta','Nonempty beta must have strictly positive finite entries.');
end
if numel(beta)~=numel(phi) || any(dims<numel(beta))
    error('loger:FactorSize','Check beta, phi and mode dimensions.');
end
backend=validatestring(backend,{'bartlett_exact','direct'});
d=prod(double(dims)); n=T+H; r=numel(beta);
if ~isfinite(d) || d>flintmax, error('loger:DimensionOverflow','d must be an exact integer.'); end
if strcmp(backend,'direct'), bytes=8*(3*d*n+5*n*n+3*d*r+4*r*n);
else, bytes=8*(8*n*n+4*r*n); end
if bytes>memoryMiB*1024^2
    error('loger:MemoryGuard','Estimated per-call memory %.1f MiB exceeds the guard.',bytes/1024^2);
end
F=loger.factors(n,phi); w=double(beta(:))*(d/T)^0.25;
S=bsxfun(@times,w,F);
if strcmp(backend,'bartlett_exact')
    C=S+sqrt(sigma2)*randn(r,n);
    Q=C.'*C+sigma2*loger.wishart_gram(n,d-r);
else
    A=loger.loadings(dims,r);
    Y=A*S+sqrt(sigma2)*randn(d,n); Q=Y.'*Y;
end
Q=(Q+Q.')/2;
info=struct('d',d,'n',n,'r',r,'backend',backend, ...
    'estimatedWorkingMiB',bytes/1024^2,'distributionExact',true);
end
