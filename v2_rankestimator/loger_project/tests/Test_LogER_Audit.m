function report = Test_LogER_Audit()
%TEST_LOGER_AUDIT Independent numerical, distribution and scheduling evidence.
root=fileparts(fileparts(mfilename('fullpath'))); folder=fullfile(root,'validation');
old=rng; restore=onCleanup(@()rng(old)); %#ok<NASGU>
rng(314159,'twister'); report=struct('passed',false,'date',datestr(now,30));
opts=loger.options(); opts.rbar=3; opts.eigenMethod='full';
T=9; H=12; d=27; Y=randn(d,T+H); Q=Y.'*Y; sh=trace(Q)/(d*(T+H));
errors=zeros(1,3); hs=[1,T,T+2];
for j=1:numel(hs)
    h=hs(j); C=Y(:,h+(1:T)).'*Y(:,1:T)/d;
    B=double(bsxfun(@minus,1:T,(1:T)')==h);
    expected=sqrt(d/(2*T))/sh*(C+C.'-sh*(B+B.'));
    errors(j)=norm(loger.build_gh(Q,d,T,h,sh)-expected,'fro');
end
assert(max(errors)<1e-12); report.formulaMaxError=max(errors);
[a,pa,sa]=loger.estimate(Y,T,H,.07,opts);
[b,pb,sb]=loger.estimate_gram(Q,d,T,H,.07,opts);
assert(a.rs==b.rs && isequaln(pa,pb));
[z,pz,sz]=loger.estimate(13*Y,T,H,.07,opts);
assert(z.rs==a.rs && isequal([pa.rPlus],[pz.rPlus]) && isequal([pa.rMinus],[pz.rMinus]));
report.scaleMaxError=max(abs([sa.upper(:)-sz.upper(:);sa.lowerMagnitude(:)-sz.lowerMagnitude(:)]));
assert(report.scaleMaxError<1e-10 && isequal(sa.upper,sb.upper));
% Actual EIGS usage, k=1 calibration versus k=9 data, full EIG oracle.
eo=loger.options(); eo.eigenMethod='eigs'; rows={};
for T=[80,256,640]
    for sample=1:2
        dims=[20,40,60]; beta=[]; phi=[];
        if sample==2, beta=sqrt(sqrt(2)*[2.4,2.2,.76]); phi=[.65,-.35,-.88]; end
        Q=loger.simulate_gram(dims,T,24,beta,phi,1,'bartlett_exact');
        d=prod(dims); sh=trace(Q)/(d*(T+24));
        for h=[1,12,24]
            G=loger.build_gh(Q,d,T,h,sh); ev=sort(eig(G),'descend');
            [u1,l1,i1]=loger.edge_eigenvalues(G,1,eo);
            [u9,l9,i9]=loger.edge_eigenvalues(G,9,eo);
            assert(strcmp(i1.method,'eigs') && strcmp(i9.method,'eigs') && ~i1.fallback && ~i9.fallback);
            err=max(abs([u9-ev(1:9);l9+ev(end:-1:end-8);u1-u9(1);l1-l9(1)]));
            assert(err<1e-8);
            for cT=[.01,.07,.2]
                assert(isequal(loger.log_scores([u1,l1])>cT,loger.log_scores([ev(1),-ev(end)])>cT));
                assert(loger.count_branch(u9,cT,8)==loger.count_branch(ev(1:9),cT,8));
                assert(loger.count_branch(l9,cT,8)==loger.count_branch(-ev(end:-1:end-8),cT,8));
            end
            rows{end+1}=struct('T',T,'sample',sample,'lag',h,'maxError',err, ...
                'residual1',i1.maxResidual,'residual9',i9.maxResidual, ...
                'method1',i1.method,'method9',i9.method,'fallback1',i1.fallback,'fallback9',i9.fallback); %#ok<AGROW>
        end
    end
end
report.eigen=rows; writetable(struct2table([rows{:}]),fullfile(folder,'eigen_audit.csv'));
% Singular/full Wishart moments with MC errors, including m=0.
assert(isequal(loger.wishart_gram(7,0),zeros(7)));
N=4000; momentRows={};
for m=[3,12]
    X=zeros(N,4);
    for rep=1:N
        W=loger.wishart_gram(7,m); X(rep,:)=[W(1,1),W(1,2),W(1,1)^2,W(1,2)^2];
    end
    target=[m,0,m^2+2*m,m]; mcse=std(X)/sqrt(N); z=(mean(X)-target)./mcse;
    assert(all(abs(z)<6.5));
    momentRows{end+1}=struct('m',m,'N',N,'target',target,'mean',mean(X),'mcse',mcse,'z',z); %#ok<AGROW>
end
report.wishart=momentRows;
% Independent backend distributions, not elementwise samples at equal seeds.
N=3000; X=zeros(N,5); Z=X; T=8; H=3; dims=[4,5]; phi=[.6,-.4];
beta=sqrt(sqrt(2)*[2.4,.76]); sigma2=1.7;
for rep=1:N
    for backend=1:2
        names={'direct','bartlett_exact'};
        Q=loger.simulate_gram(dims,T,H,beta,phi,sigma2,names{backend});
        v=[Q(1,1),Q(1,2),Q(1,1)^2,Q(1,2)^2,trace(Q)];
        if backend==1, X(rep,:)=v; else, Z(rep,:)=v; end
    end
end
mcse=sqrt(var(X)/N+var(Z)/N); zd=(mean(X)-mean(Z))./mcse;
assert(all(abs(zd)<6.5));
w=beta*(prod(dims)/T)^.25; expected=[prod(dims)*sigma2+sum(w.^2),sum(w.^2.*phi)];
zx=(mean(X(:,1:2))-expected)./(std(X(:,1:2))/sqrt(N));
zz=(mean(Z(:,1:2))-expected)./(std(Z(:,1:2))/sqrt(N));
assert(all(abs([zx,zz])<6.5));
ks=zeros(1,5);
for j=1:5
    [~,idx]=sort([X(:,j);Z(:,j)]); delta=(double(idx<=N)*2-1)/N; ks(j)=max(abs(cumsum(delta)));
end
assert(all(ks<.06));
report.backends=struct('N',N,'directMean',mean(X),'bartlettMean',mean(Z), ...
    'differenceMCSE',mcse,'differenceZ',zd,'KS',ks,'analyticMean',expected,'directZ',zx,'bartlettZ',zz);
% AR(1) stationary initialization and lag-one covariance across independent paths.
N=6000; ph=[.9,-.8,0]; X=zeros(N,9);
for rep=1:N
    F=loger.factors(12,ph); X(rep,:)=[F(:,1)'.^2,F(:,12)'.^2,F(:,1)'.*F(:,2)'];
end
target=[ones(1,6),ph]; z=(mean(X)-target)./(std(X)/sqrt(N)); assert(all(abs(z)<6.5));
report.AR=struct('N',N,'mean',mean(X),'target',target,'mcse',std(X)/sqrt(N),'z',z);
% Full configuration and global seeds survive work-unit scheduling exactly.
auditRoot=fullfile(folder,'audits',['schedule_',datestr(now,'yyyymmdd_HHMMSS')]);
assert(~exist(auditRoot,'dir'),'Use a fresh audit directory for this test.');
cfg=loger.config('smoke'); cfg.T_values=[16,20]; cfg.dimensions=[5,6;6,7];
cfg.H=3; cfg.nCal=19; cfg.nRep=4; cfg.estimator.rbar=3;
catalog=loger.case_catalog(); cfg.cases=catalog([1,4]);
cfg.calibrationMethods={'actual','goe_independent'}; cfg.checkpointEvery=1; cfg.verbose=false;
cfg.outputDir=fullfile(auditRoot,'serial'); serial=loger.run_experiment(cfg);
parallelDir=fullfile(auditRoot,'workers'); Prepare_LogER_Run(cfg,parallelDir);
for s=1:2
    for m=1:2
        for first=[1,11]
            Run_LogER_WorkUnit(parallelDir,'calibration',s,0,first,min(first+9,19),cfg.calibrationMethods{m});
        end
    end
end
Merge_LogER_WorkUnits(parallelDir,'calibration');
for s=1:2
    for c=1:2
        for first=[1,3], Run_LogER_WorkUnit(parallelDir,'data',s,c,first,first+1,'all'); end
    end
end
Merge_LogER_WorkUnits(parallelDir,'data'); cfg.outputDir=parallelDir;
parallel=loger.run_experiment(cfg);
ignore={'generationSeconds','scanSpectralSeconds','auditSpectralSeconds'};
assert(isequaln(rmfield(serial.records,ignore),rmfield(parallel.records,ignore)));
assert(isequaln(serial.paths,parallel.paths));
for j=1:numel(serial.calibrations), assert(isequal(serial.calibrations(j).maxima,parallel.calibrations(j).maxima)); end
report.scheduling=struct('passed',true,'records',numel(serial.records),'globalSizes',2,'globalCases',2);
report.passed=true;
loger.save_atomic(fullfile(folder,'matlab_extended_audit.mat'),report);
fid=fopen(fullfile(folder,'matlab_extended_audit.json'),'w'); fprintf(fid,'%s\n',jsonencode(report)); fclose(fid);
fprintf('PASS: extended formula, EIGS, generator, AR and scheduling audits.\n');
end
