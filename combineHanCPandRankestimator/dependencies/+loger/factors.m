function F = factors(n,phi)
%FACTORS Independent stationary, unit-variance Gaussian AR(1) factor paths.
validateattributes(n,{'numeric'},{'scalar','integer','positive','finite'});
if ~isnumeric(phi) || ~isreal(phi) || any(~isfinite(phi(:))) || any(abs(phi(:))>=1)
    error('loger:Phi','AR coefficients must be finite and have magnitude <1.');
end
phi=double(phi(:)); r=numel(phi); F=zeros(r,n);
if r==0, return; end
F(:,1)=randn(r,1); innovation=sqrt(1-phi.^2);
for t=2:n, F(:,t)=phi.*F(:,t-1)+innovation.*randn(r,1); end
end
