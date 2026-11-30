function G = build_gh(Q,d,T,h,sigma2)
%BUILD_GH Feasible lag matrix from Q=Y'*Y. sigma2 is a VARIANCE.
% Uses T observations in both overlapping windows, at every lag h.
validateattributes(Q,{'numeric'},{'2d','square','real','finite'});
validateattributes(d,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(T,{'numeric'},{'scalar','integer','>=',2,'finite'});
validateattributes(h,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(sigma2,{'numeric'},{'scalar','real','positive','finite'});
if size(Q,1)<T+h, error('loger:GramSize','Need at least T+h time points.'); end
C = double(Q(h+(1:T),1:T))/d;
G = C+C.';
if h<T
    u = sub2ind([T,T],(1:T-h)',(h+1:T)');
    v = sub2ind([T,T],(h+1:T)',(1:T-h)');
    G(u) = G(u)-sigma2;
    G(v) = G(v)-sigma2;
end
G = (sqrt(d/(2*T))/sigma2)*G;
G = (G+G.')/2;
if any(~isfinite(G(:))), error('loger:Overflow','Nonfinite lag matrix.'); end
end
