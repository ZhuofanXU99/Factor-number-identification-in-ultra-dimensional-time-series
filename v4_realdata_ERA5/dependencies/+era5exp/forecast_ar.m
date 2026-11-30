function [future,info]=forecast_ar(scores,p,horizons,ridge)
%FORECAST_AR Standardize training-only coefficients; mean-loss slope ridge.
% Minimize ||y-D*beta||^2/N + ridge*||beta_lag||^2; intercept unpenalized.
[r,n]=size(scores);assert(n>p);future=zeros(r,max(horizons));info=struct('status','ok','p',p,'ridge',ridge,'unstable',false,'constantCount',0,'mean',zeros(r,1),'scale',zeros(r,1),'beta',nan(p+1,r),'constant',false(r,1));
for j=1:r
 mu=mean(scores(j,:));sd=std(scores(j,:),1);info.mean(j)=mu;info.scale(j)=sd;
 if sd<=eps(max(1,max(abs(scores(j,:))))),future(j,:)=mu;info.constantCount=info.constantCount+1;info.constant(j)=true;continue;end
 z=(scores(j,:)-mu)/sd;y=z(p+1:n)';D=ones(n-p,p+1);
 for k=1:p,D(:,k+1)=z(p+1-k:n-k)';end
 R=diag([0;ones(p,1)]);beta=(D'*D/(n-p)+ridge*R)\(D'*y/(n-p));
 info.beta(:,j)=beta;
 info.unstable=info.unstable || any(abs(roots([1;-beta(2:end)]))>=1);
 hist=z;
 for h=1:max(horizons),hist(end+1)=beta(1)+beta(2:end)'*hist(end:-1:end-p+1)';future(j,h)=mu+sd*hist(end);end %#ok<AGROW>
end
assert(all(isfinite(future(:))),'era5exp:ARNonfinite','AR forecasts nonfinite.');
end
