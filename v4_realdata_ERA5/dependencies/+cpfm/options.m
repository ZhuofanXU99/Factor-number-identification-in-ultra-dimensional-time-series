function o = options(user)
%OPTIONS Numerical choices; unspecified choices are explicit, not paper facts.
o = struct('h',1,'tol',1e-6,'maxIter',200,'gramFloor',0.1, ...
    'eigTol',1e-10,'eigMaxIter',2000,'denseThreshold',256, ...
    'denseFallbackLimit',2000,'backend','operator','recoverSignal',true);
if nargin == 0 || isempty(user), return; end
assert(isstruct(user) && isscalar(user),'cpfm:Options','Options must be a scalar struct.');
names = fieldnames(user);
for j=1:numel(names)
    assert(isfield(o,names{j}),'cpfm:Options','Unknown option: %s',names{j});
    o.(names{j}) = user.(names{j});
end
validateattributes(o.h,{'numeric'},{'scalar','integer','positive'});
validateattributes(o.tol,{'numeric'},{'scalar','positive','finite'});
validateattributes(o.maxIter,{'numeric'},{'scalar','integer','positive'});
validateattributes(o.gramFloor,{'numeric'},{'scalar','nonnegative','finite','<',1});
validateattributes(o.eigTol,{'numeric'},{'scalar','positive','finite'});
validateattributes(o.eigMaxIter,{'numeric'},{'scalar','integer','positive'});
validateattributes(o.denseThreshold,{'numeric'},{'scalar','integer','positive'});
validateattributes(o.denseFallbackLimit,{'numeric'},{'scalar','integer','positive'});
assert(any(strcmp(o.backend,{'operator','dense'})),'cpfm:Options','Invalid backend.');
validateattributes(o.recoverSignal,{'logical','numeric'},{'scalar','binary'});
end
