function [r,L,ratios,status] = loger_branch_v6(x,c,rbar)
%LOGER_BRANCH_V6 Current bilateral edge-normalized Log-ER branch.
if nargin < 3, rbar = 8; end
validateattributes(c,{'numeric'},{'real','finite','scalar','positive'});
validateattributes(rbar,{'numeric'},{'scalar','integer','positive'});
x = double(x(:));
assert(numel(x) >= rbar+1,'loger_branch_v6:Length','Too few edge values.');
assert(all(isfinite(x(1:rbar+1))));
assert(all(diff(x(1:rbar+1)) <= 1e-12*max(1,x(1))));
L = log1p(max(x(1:rbar+1)/2-1,0));
ratios = (L(2:end)+c)./(L(1:end-1)+c);
if L(1) <= c
    r = 0; status = 'gate_closed';
    return
end
[~,j] = min(ratios); r = j; status = 'argmin';
end
