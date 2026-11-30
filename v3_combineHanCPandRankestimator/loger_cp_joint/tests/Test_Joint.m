function report = Test_Joint(deps)
%TEST_JOINT Metrics, block operators, exact cPCA reduction, HOPE parity, resume.
old=rng; restore=onCleanup(@()rng(old)); %#ok<NASGU>
rng(702,'twister'); groups=0; residuals=struct;
fixture=load(fullfile(deps.jointRoot,'validation','reference_fixture.mat'));
At={fixture.trueA1,fixture.trueA2,fixture.trueA3};
Ae={fixture.estimatedA1,fixture.estimatedA2,fixture.estimatedA3};
tr=struct('A',{At},'scores',fixture.true_scores,'weights',fixture.weights(:), ...
    'factorVariance',fixture.factor_variance(:),'phi',fixture.phi(:),'r',2);
lf=logercp.hs_errors(Ae,fixture.estimated_scores,tr,double(fixture.h));
assert(abs(lf.signalHS-fixture.expected_signalHS)<1e-10);
assert(abs(lf.covHS-fixture.expected_covHS)<1e-10);
assert(abs(lf.lagHS-fixture.expected_lagHS)<1e-10);
groups=groups+1;
for dims={[5 6],[4 5 6]}
    ds=dims{1}; r=2; n=20;
    [A,~]=cpfm.generate_loadings(ds,r,.1);
    truth=struct('A',{A},'scores',randn(r,n),'weights',[2;3], ...
        'factorVariance',[1;2],'phi',[.7;.4],'r',r);
    [Ah,~]=cpfm.generate_loadings(ds,3,.15); sh=randn(3,n);
    loss=logercp.hs_errors(Ah,sh,truth,1);
    U=cpfm.basis(A); V=cpfm.basis(Ah); ref=V*sh-U*truth.scores;
    assert(abs(loss.signalHS-norm(ref,'fro')/sqrt(n))<1e-10);
    Ch=V*diag(mean(sh.^2,2))*V.'; Ct=U*diag(truth.weights.^2.*truth.factorVariance)*U.';
    assert(abs(loss.covHS-norm(Ch-Ct,'fro'))<1e-10);
    assert(loss.angle==1 && isnan(loss.angleMatched));
    zeroA=cellfun(@(x)x(:,[]),A,'UniformOutput',false);
    z=logercp.hs_errors(zeroA,zeros(0,n),truth,1);
    assert(abs(z.signalHSRel-1)<1e-12 && abs(z.covHSRel-1)<1e-12);
    exact=logercp.hs_errors(A,truth.scores,truth,1); assert(exact.signalHS<1e-7);
    % Sign and common-permutation invariance of signal/covariance metrics.
    Ap=Ah; perm=[3 1 2]; for k=1:numel(Ap), Ap{k}=Ap{k}(:,perm); end
    Ap{1}(:,1)=-Ap{1}(:,1); sp=sh(perm,:); sp(1,:)=-sp(1,:);
    l2=logercp.hs_errors(Ap,sp,truth,1);
    assert(abs(l2.signalHS-loss.signalHS)<1e-10 && abs(l2.covHS-loss.covHS)<1e-10);
end
groups=groups+1;
for dims={[5 6],[4 5 6]}
    ds=dims{1}; n=20; r=2; d=prod(ds);
    Y=randn(d,n); X=reshape(Y,[ds n]); P=cpfm.prepare(X);
    starts=1:13:d; counts=min(13,d-starts+1);
    D=struct('storage','memory','Y',Y,'Q',Y.'*Y,'dims',ds,'d',d,'n',n,'starts',starts,'counts',counts);
    [A,~]=cpfm.generate_loadings(ds,r,.1); B=cell(size(A));
    for k=1:numel(ds), B{k}=cpfm.dual(A{k},.1); end
    assert(norm(logercp.basis_rows(A,1:d,ds)-cpfm.basis(A),'fro')<1e-12);
    assert(norm(logercp.stream_scores(D,B)-cpfm.basis(B).'*Y,'fro')<1e-10);
    for k=1:numel(ds)
        z=logercp.stream_project(D,B,k);
        for i=1:r
            ref=cpfm.project_mode(P,B,i,k);
            assert(norm(z((i-1)*ds(k)+(1:ds(k)),:)-ref,'fro')<1e-10);
        end
    end
    o=cpfm.options(struct('backend','dense','recoverSignal',false,'maxIter',30));
    a=cpfm.cpca(P,r,o); b=logercp.stream_cpca(D,r,o,1024);
    err=cpfm.loading_error(a.A,b.A); assert(err<1e-7);
    assert(max(abs(a.eigenvalues-b.eigenvalues))<1e-8);
    % Start both HOPE engines from IDENTICAL warm-start loadings.
    aa=cpfm.hope(P,a,o); bb=logercp.stream_hope(D,a.A,o);
    assert(cpfm.loading_error(aa.A,bb.A)<1e-6);
    assert(norm(aa.scores-bb.scores,'fro')<1e-5);
    assert(aa.iterations==bb.iterations && aa.converged==bb.converged);
    residuals.(sprintf('K%d',numel(ds)))=struct('cpcaLoading',err,'hopeScores',norm(aa.scores-bb.scores,'fro'));
end
groups=groups+1;
root=tempname; mkdir(root); clean=onCleanup(@()rmdir(root,'s')); %#ok<NASGU>
c=logercp.config('smoke',deps); c.outputDir=fullfile(root,'data_check'); c.blockRows=23;
job=logercp.jobs(c); job=job(find(strcmp({job.family},'uhd'),1));
D=logercp.make_dataset(c,job); Y=zeros(D.d,D.n);
for b=1:numel(D.starts)
    idx=D.starts(b)+(0:D.counts(b)-1); Y(idx,:)=logercp.read_block(D,b);
end
assert(norm(D.Q-Y.'*Y,'fro')<1e-8);
again=logercp.make_dataset(c,job); assert(isequaln(D.Q,again.Q));
sp=loger.spectra_gram(D.Q,D.d,c.TLogER,c.H,c.rankOptions);
[~,~,direct]=loger.estimate(Y,c.TLogER,c.H,.1,c.rankOptions);
assert(max(abs(sp.upper(:)-direct.upper(:)))<1e-9);
groups=groups+1;
% A small two-job end-to-end run, complete only the first job then resume.
c.outputDir=fullfile(root,'pipeline'); c.families={'uhd'}; c.nRepUHD=2;
c.dimsUHD=[4 5 6]; c.TLogER=16; c.H=3; c.rankGrid=[1 2 3];
c.rankOptions.rbar=3; c.blockRows=31; c.nCal=19;
c.makePlots=false; c.verbose=false; c.uhdOptions.maxIter=15;
first=Run_Joint(c,1); assert(first.completedJobs==1 && strcmp(first.status,'PARTIAL'));
final=Run_Joint(c); assert(final.completedJobs==2 && numel(final.rows)==24);
assert(~any(strcmp({final.rows.status},'failed')));
repeat=Run_Joint(c); assert(isequaln(final.rows,repeat.rows));
for p=final.paired
    if p.rankCorrect && p.bothFinite
        assert(p.signalHSPluginMinusOracle==0 && p.covHSPluginMinusOracle==0 && p.anglePluginMinusOracle==0);
    end
end
bad=c; bad.uhdOptions.tol=bad.uhdOptions.tol/10; caught=false;
try, Run_Joint(bad); catch ME, caught=strcmp(ME.identifier,'logercp:Signature'); end
assert(caught);
groups=groups+1;
report=struct('passed',true,'groups',groups,'residuals',residuals,'matlabVersion',version,'date',datestr(now,30));
end
