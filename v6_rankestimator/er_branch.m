function [r,status,theta] = er_branch(x,xi,rbar,runLength)
%ER_BRANCH Traditional eigen-ratio estimator with K consecutive confirmations.
% x contains descending positive edge magnitudes.  Candidate k is accepted
% when theta(k+1),...,theta(k+K) are all strictly larger than xi.
if nargin < 3, rbar = 8; end
if nargin < 4, runLength = 1; end
validateattributes(xi,{'numeric'},{'real','finite','scalar','>=',0,'<=',1});
validateattributes(rbar,{'numeric'},{'scalar','integer','nonnegative'});
validateattributes(runLength,{'numeric'},{'scalar','integer','positive'});
x = double(x(:));
need = rbar + runLength + 1;
assert(numel(x) >= need,'er_branch:Length','Need rbar+runLength+1 edge values.');
assert(all(isfinite(x(1:need))) && all(x(1:need)>0), ...
    'er_branch:insufficient_positive_edge_values','ER requires finite positive edge magnitudes.');
assert(all(diff(x(1:need)) <= 1e-12*max(1,x(1))), ...
    'er_branch:Order','Edge magnitudes must be descending.');
theta = x(2:need)./x(1:need-1);
r = rbar; status = 'no_plateau_cap';
for k = 0:rbar
    if all(theta(k+1:k+runLength) > xi)
        r = k;
        if k == rbar
            status = 'confirmed_at_cap';
        else
            status = 'confirmed';
        end
        return
    end
end
end
