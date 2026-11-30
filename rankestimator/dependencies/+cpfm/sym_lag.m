function S = sym_lag(Y,h)
%SYM_LAG Equations (6) and Algorithm 1: uncentered, denominator T-h.
assert(h>=1 && h<size(Y,2) && h==fix(h),'cpfm:Lag','Require 1<=h<T.');
n=size(Y,2)-h; C=(Y(:,1:n)*Y(:,1+h:end).')/n;
S=(C+C.')/2;
end
