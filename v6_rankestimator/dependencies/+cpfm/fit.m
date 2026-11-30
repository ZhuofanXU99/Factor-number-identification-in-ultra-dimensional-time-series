function out = fit(X,rankSpec,userOptions)
%FIT Data -> supplied rank/rank callback -> cPCA -> ISO/HOPE.
% Callback contract: rhat=rankFcn(X,context). Context never contains truth.
if nargin<3, userOptions=struct; end
o=cpfm.options(userOptions); D=cpfm.prepare(X);
if isa(rankSpec,'function_handle')
    ctx=struct('dims',D.dims,'T',D.T,'h',o.h,'vecOrder','MATLAB-column-major');
    r=rankSpec(X,ctx);
else
    r=rankSpec;
end
validateattributes(r,{'numeric'},{'scalar','finite','integer','nonnegative','<=',min(D.dims)});
c=cpfm.cpca(D,r,o); out=cpfm.hope(D,c,o);
out.rank=r; out.cpca=c;
end
