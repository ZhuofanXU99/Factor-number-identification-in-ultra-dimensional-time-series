function [upper,lowerMagnitude,info] = edge_eigenvalues(G,k,opts)
%EDGE_EIGENVALUES Largest k eigenvalues and negated smallest k, both descending.
% EIGS convergence and residuals are checked; a failed solve uses full EIG.
% A deterministic start vector keeps spectral computations out of the RNG.
if nargin<3, opts=loger.options(); end
validateattributes(G,{'numeric'},{'real','finite','square'});
n = size(G,1);
validateattributes(k,{'numeric'},{'scalar','integer','>=',1,'<=',n});
if norm(G-G.','fro')>1e-10*max(1,norm(G,'fro'))
    error('loger:Symmetry','G must be symmetric.');
end
G = (double(G)+double(G).')/2;
info = struct('method','full','fallback',false,'reason','','maxResidual',0);
useFull = strcmp(opts.eigenMethod,'full') || k>=n-1 || ...
    (strcmp(opts.eigenMethod,'auto') && n<=opts.denseCutoff);
if ~useFull
    v0 = sin((1:n)'*sqrt(2))+cos((1:n)'*sqrt(3));
    v0 = v0/norm(v0);
    eo = struct('tol',opts.eigTol,'maxit',opts.eigMaxIter, ...
        'v0',v0,'disp',0,'p',min(n,max(2*k+12,32)));
    try
        [Vp,Dp,fp] = eigs(G,k,'largestreal',eo);
        [Vm,Dm,fm] = eigs(G,k,'smallestreal',eo);
        ep = diag(Dp); em = diag(Dm);
        scale = max(1,norm(G,'fro'));
        rp = sqrt(sum(abs(G*Vp-Vp*Dp).^2,1))/scale;
        rm = sqrt(sum(abs(G*Vm-Vm*Dm).^2,1))/scale;
        info.maxResidual = max([rp,rm]);
        if fp~=0 || fm~=0 || ~isreal(ep) || ~isreal(em) || ...
                any(~isfinite([ep;em])) || info.maxResidual>max(1e-9,10*opts.eigTol)
            error('loger:EigsResidual','EIGS failed convergence/residual checks.');
        end
        upper = sort(ep,'descend'); lowerMagnitude = sort(-em,'descend');
        info.method = 'eigs';
        return;
    catch err
        info.fallback = true; info.reason = err.message;
    end
end
ev = sort(eig(G),'descend');
upper = ev(1:k); lowerMagnitude = -ev(end:-1:end-k+1);
end
