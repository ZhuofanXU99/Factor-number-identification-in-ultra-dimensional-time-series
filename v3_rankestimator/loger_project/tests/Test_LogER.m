function report = Test_LogER()
%TEST_LOGER Algebra, gates, stopping, Gaussian generators and resumable pipeline.
% Runs in a temporary directory and restores the caller's RNG.
oldRng=rng; restore=onCleanup(@()rng(oldRng)); %#ok<NASGU>
rng(73,'twister'); groups=0;
opts=loger.options(); opts.rbar=3; opts.eigenMethod='full';
d=50; T=12; H=4; Y=randn(d,T+H); Q=Y.'*Y; s=trace(Q)/(d*(T+H));
for h=[1,4,12]
    if h>T+H-T, Yh=randn(d,T+h); Qh=Yh.'*Yh; else, Yh=Y; Qh=Q; end
    C=Yh(:,h+(1:T)).'*Yh(:,1:T)/d;
    B=zeros(T); if h<T, B=diag(ones(T-h,1),h); end
    expected=sqrt(d/(2*T))/s*(C+C.'-s*(B+B.'));
    assert(norm(loger.build_gh(Qh,d,T,h,s)-expected,'fro')<1e-12);
end
groups=groups+1;
[o,p,sp]=loger.estimate(Y,T,H,.03,opts);
[o2,p2,sp2]=loger.estimate(-7*Y,T,H,.03,opts);
assert(max(abs(sp.upper(:)-sp2.upper(:)))<1e-10 && o.rs==o2.rs);
assert(isequal([p.rPlus],[p2.rPlus])); groups=groups+1;
assert(loger.count_branch([2,1,0,-1],.01,3)==0);
assert(loger.count_branch(2*exp([1,.5,0,0]),.01,3)==2);
assert(loger.count_branch(2*exp([.5,.5,.5,0]),.01,3)==3);
assert(loger.count_branch(2*exp([1,1,1,1]),.01,3)==1);
thresholdScore=loger.log_scores(2*exp(.2));
assert(loger.count_branch([2*exp(.2),2,1,0],thresholdScore,3)==0);
groups=groups+1;
[q,k,bound]=loger.order_quantile(1:999,.05);
assert(q==950 && k==950 && bound==.05);
assert(loger.order_quantile(zeros(19,1),.05)==0);
caught=false; try, loger.order_quantile(zeros(18,1),.05); catch err, caught=strcmp(err.identifier,'loger:TooFewCalibration'); end
assert(caught); rv=loger.ridge_values(0,T); assert(rv.cCal>0 && rv.cInfl>rv.cCal);
groups=groups+1;
fake=sp; fake.upper=repmat([4,2,1,0],H,1); fake.lowerMagnitude=repmat([2,1,0,-1],H,1);
fake.upper(2,:)=[4,2,1,0]; fake.lowerMagnitude(2,:)=[3.95,2,1,0];
fake.upper(3,:)=[8,6,2,1]; fake.lowerMagnitude(3,:)=[8,6,2,1];
[a,ap]=loger.scan_spectra(fake,.01,opts);
assert(strcmp(a.status,'accepted') && a.rs==1 && a.stopLag==2 && ap(3).postStopDiagnostic);
fake.lowerMagnitude=repmat([2,1,0,-1],H,1);
[a,ap]=loger.scan_spectra(fake,.01,opts);
assert(strcmp(a.status,'terminal') && a.rs==1 && a.stopLag==H && ap(H).isStop);
[a,ap]=loger.estimate_gram(zeros(T+H),d,T,H,.01,opts);
assert(strcmp(a.status,'degenerate_input') && a.rs==0 && a.stopLag==H && all(isinf([ap.chi])));
groups=groups+1;
G=randn(60); G=(G+G.')/sqrt(120); eo=opts; eo.eigenMethod='eigs';
[u,v]=loger.edge_eigenvalues(G,4,eo); e=sort(eig(G),'descend');
assert(max(abs(u-e(1:4)))<1e-7 && max(abs(v+e(end:-1:end-3)))<1e-7);
groups=groups+1;
[A,modes]=loger.loadings([5,6,7],3);
assert(norm(A.'*A-eye(3),'fro')<1e-12);
for j=1:numel(modes), assert(norm(modes{j}.'*modes{j}-eye(3),'fro')<1e-12); end
assert(isequal(size(loger.factors(10,[])),[0,10]));
W=loger.wishart_gram(6,3); assert(rank(W,1e-9)==3);
shapes=[.4,1,3,50];
for shape=shapes
    z=loger.gamma_rand(shape*ones(20000,1));
    assert(abs(mean(z)-shape)<.08*max(1,shape));
end
Qn=loger.simulate_gram([4,5],T,H,[],[],1,'bartlett_exact');
assert(all(eig(Qn)>0));
Qd=loger.simulate_gram([4,5],T,H,1,.2,1,'direct');
assert(all(eig(Qd)>0)); groups=groups+1;
catalog=loger.case_catalog();
expected=[9,10,10,1,1,9,NaN,3];
for j=[1:6,8]
    a=loger.theory_path(catalog(j).a,catalog(j).phi,24,.1);
    assert(a.firstAcceptedLag==expected(j));
    assert(a.identificationSatisfied==~ismember(j,[6,8]));
end
groups=groups+1;
tempRoot=tempname; mkdir(tempRoot); clean=onCleanup(@()rmdir(tempRoot,'s')); %#ok<NASGU>
cfg=loger.config('smoke',tempRoot); cfg.outputDir=fullfile(tempRoot,'run');
cfg.T_values=12; cfg.dimensions=[5,6]; cfg.H=3; cfg.nCal=19; cfg.nRep=2;
cfg.estimator=opts; cfg.cases=catalog([1,4]); cfg.verbose=false; cfg.checkpointEvery=1;
cfg.calibrationMethods={'actual','goe_independent'};
x=loger.run_experiment(cfg); y=loger.run_experiment(cfg);
assert(isequaln(x.records,y.records) && numel(x.records)==16);
assert(all(isfinite([x.records.rs])) && exist(fullfile(cfg.outputDir,'summary.csv'),'file')==2);
bad=cfg; bad.alpha=.10; caught=false;
try, loger.run_experiment(bad); catch err, caught=strcmp(err.identifier,'loger:ConfigurationMismatch'); end
assert(caught); groups=groups+1;
seeds=[];
for ns=0:2
    for sId=1:2
        for cId=0:2
            seeds=[seeds,loger.seed_for(20261008,ns,sId,cId,1),loger.seed_for(20261008,ns,sId,cId,9999)]; %#ok<AGROW>
        end
    end
end
assert(numel(unique(seeds))==numel(seeds)); groups=groups+1;
% Regression: scalar structs with empty diagnostic text are one table row.
one=cfg; one.outputDir=fullfile(tempRoot,'singleton'); one.nRep=1;
one.cases=catalog(4); one.calibrationMethods={'actual'}; one.ridgeVariants={'cal'};
single=loger.run_experiment(one);
assert(numel(single.records)==1);
assert(height(readtable(fullfile(one.outputDir,'calibration.csv')))==1);
assert(height(readtable(fullfile(one.outputDir,'replicates.csv')))==1);
groups=groups+1;
report=struct('passed',true,'groups',groups,'matlabVersion',version,'date',datestr(now,30));
end
