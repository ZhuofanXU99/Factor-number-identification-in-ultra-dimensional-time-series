function sp = spectra_gram(Q,d,T,H,opts)
%SPECTRA_GRAM Compute all lag edges with ONE estimated variance.
% Q must be a positive-semidefinite time Gram matrix; no centering is done.
% The API checks size, symmetry and diagonal signs, not a full PSD factorization.
if nargin<5, opts=loger.options(); end
loger.validate_options(opts,T);
validateattributes(H,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(d,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(Q,{'numeric'},{'real','finite','square'});
if size(Q,1)~=T+H, error('loger:GramSize','Q must have order T+H.'); end
Q = double(Q);
if norm(Q-Q.','fro')>1e-10*max(1,norm(Q,'fro')) || any(diag(Q)<0)
    error('loger:InvalidGram','Q must be symmetric with nonnegative diagonal.');
end
sigma2hat = trace(Q)/(d*(T+H));
sp = struct('T',T,'H',H,'d',d,'sigma2hat',sigma2hat, ...
    'upper',zeros(H,opts.rbar+1),'lowerMagnitude',zeros(H,opts.rbar+1), ...
    'seconds',zeros(H,1),'methods',{cell(H,1)},'fallbackCount',0, ...
    'eigenInfo',{cell(H,1)},'degenerate',false);
if sigma2hat==0
    if any(Q(:)~=0), error('loger:InvalidGram','Zero trace but nonzero Gram matrix.'); end
    sp.degenerate = true; sp.methods(:)={'degenerate'}; return;
end
if ~isfinite(sigma2hat) || sigma2hat<0
    error('loger:InvalidVariance','Invalid estimated variance.');
end
for h=1:H
    tStart = tic;
    G = loger.build_gh(Q,d,T,h,sigma2hat);
    [up,lo,ei] = loger.edge_eigenvalues(G,opts.rbar+1,opts);
    sp.upper(h,:) = up.'; sp.lowerMagnitude(h,:) = lo.';
    sp.eigenInfo{h}=ei;
    sp.seconds(h) = toc(tStart); sp.methods{h} = ei.method;
    sp.fallbackCount = sp.fallbackCount+double(ei.fallback);
end
end
