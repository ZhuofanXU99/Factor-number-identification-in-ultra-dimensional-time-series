function out = table1_er3(X,xi)
%TABLE1_ER3 Forward ER3 on one Table 1 draw, columns in time order.
validateattributes(X,{'double'},{'real','finite','2d','nrows',400});
validateattributes(xi,{'double'},{'real','finite','scalar','>',0,'<',1});
n = size(X,2);
assert(ismember(n,[400,800]),'Expected 400 or 800 observations.');
H = 24;
T = n-H;
Q = X.'*X;
[fit,~,sp] = er_estimator(Q,400,T,H,xi,3,struct('rbar',8,'pairTol',0.10));
out = struct('rank',fit.rHat,'lag',fit.stopLag,'status',char(fit.status), ...
             'sigma2',sp.sigma2hat);
end
