function q = quantiles(x,p)
%QUANTILES Linear interpolated empirical quantiles; no Statistics Toolbox.
x=sort(x(isfinite(x))); n=numel(x); q=nan(size(p));
if n==0, return; end
for j=1:numel(p)
    z=1+(n-1)*p(j); a=floor(z); b=ceil(z);
    q(j)=x(a)+(z-a)*(x(b)-x(a));
end
end
