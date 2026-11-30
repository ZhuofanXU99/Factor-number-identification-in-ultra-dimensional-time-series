function [X,truth] = simulate(s,seed)
%SIMULATE Section 5.2. Independent AR(1), innovation variance 1, no normalization.
% psi, AR start and burn-in are explicit reconstruction choices.
saved=rng; restore=onCleanup(@()rng(saved)); %#ok<NASGU>
rng(seed,'twister');
required={'dims','r','T','w','delta','phi','psi','arStart','burnIn'};
for j=1:numel(required), assert(isfield(s,required{j}),'cpfm:Config','Missing %s',required{j}); end
validateattributes(s.T,{'numeric'},{'scalar','integer','>=',2});
validateattributes(s.burnIn,{'numeric'},{'scalar','integer','nonnegative'});
assert(numel(s.phi)==s.r && all(abs(s.phi)<1),'cpfm:AR','Invalid AR coefficients.');
[A,delta]=cpfm.generate_loadings(s.dims,s.r,s.delta);
phi=s.phi(:); n=s.T+s.burnIn; F=zeros(s.r,n);
switch s.arStart
    case 'stationary', F(:,1)=randn(s.r,1)./sqrt(1-phi.^2);
    case 'zero', F(:,1)=0;
    otherwise, error('cpfm:AR','Unknown AR start.');
end
for t=2:n, F(:,t)=phi.*F(:,t-1)+randn(s.r,1); end
F=F(:,s.burnIn+1:end); w=s.w(:);
if isscalar(w), w=repmat(w,s.r,1); end
assert(numel(w)==s.r && all(w>=0),'cpfm:Signal','Invalid strengths.');
signal=cpfm.basis(A)*bsxfun(@times,w,F);
E=randn([s.dims,s.T]); psi=s.psi;
if isscalar(psi), psi=repmat(psi,1,numel(s.dims)); end
assert(numel(psi)==numel(s.dims),'cpfm:Noise','psi length must be K.');
for k=1:numel(s.dims)
    if psi(k)~=0, E=cpfm.mode_product(E,cpfm.equicorr_sqrt(s.dims(k),psi(k)),k); end
end
X=reshape(signal,[s.dims,s.T])+E;
truth=struct('A',{A},'factors',F,'simulationWeights',w,'actualDelta',delta, ...
    'signal',reshape(signal,[s.dims,s.T]));
end
