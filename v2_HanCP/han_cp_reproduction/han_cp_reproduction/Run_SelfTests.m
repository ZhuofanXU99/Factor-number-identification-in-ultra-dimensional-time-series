function report = Run_SelfTests()
%RUN_SELFTESTS Algebraic tests and independent Python fixtures. Requires MATLAB.
root=fileparts(mfilename('fullpath')); addpath(root); rng(523,'twister');
report=struct('matlabVersion',version,'passed',false);
o=cpfm.options(struct('gramFloor',0));
% Indefinite matrix: largest magnitude would return the wrong direction.
[v,l]=cpfm.leading_eigen(diag([3 1 -10]),1,o);
assert(abs(l-3)<1e-12 && abs(v(1))>1-1e-12);
% Uncentered lag, denominator and operator identity.
Y=randn(15,27); L=Y(:,1:end-1); R=Y(:,2:end); V=randn(15,3);
assert(norm(cpfm.sym_lag(Y,1)*V-(L*(R.'*V)+R*(L.'*V))/52,'fro')<1e-11);
% Exact dual, regularized dual and sign-invariant error.
A=randn(8,3); A=bsxfun(@rdivide,A,sqrt(sum(A.^2,1)));
B=cpfm.dual(A,0); assert(norm(A.'*B-eye(3),'fro')<1e-11);
[~,g]=cpfm.dual([A(:,1),A(:,1)],0.1); assert(g.nFloored==1);
assert(cpfm.projector_distance(A(:,1),-A(:,1))<1e-7);
% Loading permutation must be common to all modes.
truth={eye(3,2),eye(4,2)}; swap={truth{1}(:,[2 1]),truth{2}(:,[2 1])};
assert(cpfm.loading_error(swap,truth)<1e-7);
bad={truth{1}(:,[2 1]),truth{2}}; assert(cpfm.loading_error(bad,truth)>.99);
assert(isnan(cpfm.loading_error({truth{1}(:,1),truth{2}(:,1)},truth)));
% Near-parallel directions must retain sub-sqrt(eps) angles.
angle=1e-10;
assert(abs(cpfm.projector_distance([1;0],[cos(angle);sin(angle)])-angle)<1e-20);
% Independent exhaustive matching detects shared-variable recursion errors.
worstMatch=0;
for trial=1:40
    a={randn(5,3),randn(6,3)}; b={randn(5,3),randn(6,3)};
    C=zeros(3);
    for i=1:3
        for j=1:3
            for k=1:2
                u=a{k}(:,j)/norm(a{k}(:,j)); v=b{k}(:,i)/norm(b{k}(:,i));
                C(i,j)=max(C(i,j),norm(u*u.'-v*v.',2));
            end
        end
    end
    pp=perms(1:3); target=Inf;
    for j=1:size(pp,1), target=min(target,max(C(sub2ind([3 3],1:3,pp(j,:))))); end
    [value,p]=cpfm.loading_error(a,b);
    assert(numel(unique(p))==3);
    assert(abs(max(C(sub2ind([3 3],1:3,p)))-target)<1e-12);
    worstMatch=max(worstMatch,abs(value-target));
end
assert(worstMatch<1e-12); report.matchingMaxError=worstMatch;
list=cpfm.jobs(cpfm.config('paper'));
assert(numel(list)==4100 && numel(unique([list.seed]))==4100);
for K=[2 3]
    path=fullfile(root,'tests',sprintf('fixture_K%d.mat',K)); assert(exist(path,'file')==2);
    z=load(path); D=cpfm.prepare(z.X); A=cell(1,K); expected=cell(1,K); one=cell(1,K); full=cell(1,K);
    contractionError=0;
    for k=1:K
        A{k}=z.(sprintf('truth%d',k)); expected{k}=z.(sprintf('cpca%d',k));
        one{k}=z.(sprintf('one%d',k)); full{k}=z.(sprintf('hope%d',k));
    end
    % A direct tensor-loop contraction is compared against the cached contraction.
    B=cellfun(@(x)cpfm.dual(x,0),A,'UniformOutput',false);
    for k=1:K
        direct=zeros(D.dims(k),D.T);
        for t=1:D.T
            for coord=1:D.dims(k)
                total=0;
                for j=1:D.d
                    subs=cell(1,K); [subs{:}]=ind2sub(D.dims,j);
                    if subs{k}~=coord, continue; end
                    weight=1;
                    for ell=[1:k-1,k+1:K], weight=weight*B{ell}(subs{ell},1); end
                    total=total+D.vec(j,t)*weight;
                end
                direct(coord,t)=total;
            end
        end
        cached=cpfm.project_mode(D,B,1,k);
        contractionError=max(contractionError,max(abs(direct(:)-cached(:))));
        assert(contractionError<1e-10);
    end
    p=cpfm.cpca(D,2); assert(cpfm.loading_error(p.A,expected)<2e-6);
    operator=cpfm.cpca(D,2,struct('denseThreshold',2));
    assert(cpfm.loading_error(p.A,operator.A)<2e-6);
    h=cpfm.hope(D,p); assert(cpfm.loading_error(h.oneStepA,one)<2e-6);
    assert(cpfm.loading_error(h.A,full)<2e-5);
    q=cpfm.fit(z.X,@(X,ctx) 2); assert(q.rank==2 && q.converged==h.converged);
    zero=cpfm.fit(z.X,0); assert(all(zero.signal(:)==0) && zero.rank==0);
    % Algebraic signal recovery at the true loadings, with no noise.
    scores=randn(2,D.T); S=reshape(cpfm.basis(A)*scores,[D.dims,D.T]);
    rec=cpfm.recover(S,A,B,true); assert(norm(rec.signal(:)-S(:))/norm(S(:))<1e-10);
    % Positive lag autocovariance is required: iid scores can have negative
    % sample lag eigenvalues and are unsuitable for an ISO fixed-point test.
    t=1:D.T; positiveScores=[sin(t/10);cos(t/8)];
    positiveSignal=reshape(cpfm.basis(A)*positiveScores,[D.dims,D.T]);
    fixed=cpfm.hope(positiveSignal,A,struct('gramFloor',0));
    assert(cpfm.loading_error(fixed.A,A)<1e-10 && fixed.converged);
    report.(sprintf('K%d',K))=struct('contractionMaxAbs',contractionError, ...
        'cpcaFixture',cpfm.loading_error(p.A,expected), ...
        'operatorDense',cpfm.loading_error(p.A,operator.A), ...
        'oneSweepFixture',cpfm.loading_error(h.oneStepA,one), ...
        'hopeFixture',cpfm.loading_error(h.A,full), ...
        'noiselessFixedPoint',cpfm.loading_error(fixed.A,A), ...
        'noiselessSignalRelative',norm(rec.signal(:)-S(:))/norm(S(:)), ...
        'iterations',h.iterations,'pythonIterations',z.expected_iterations);
end
report.passed=true; disp(report);
fprintf('All algebraic and cross-language fixture tests passed.\n');
fprintf('This is a correctness gate; run smoke and paper simulations separately.\n');
end
