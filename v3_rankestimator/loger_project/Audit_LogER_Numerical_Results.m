function report = Audit_LogER_Numerical_Results(outputDir)
%AUDIT_LOGER_NUMERICAL_RESULTS Recheck the closest decisions with full EIG.
% Seeds regenerate and save actual Q; results are never replaced by this audit.
maxNumCompThreads(1);
S=load(fullfile(outputDir,'experiment_results.mat'),'bundle'); r=S.bundle; cfg=r.cfg;
folder=fullfile(outputDir,'numerical_rechecks'); if ~exist(folder,'dir'), mkdir(folder); end
best=[Inf,Inf,Inf]; ids=zeros(1,3);
for j=1:numel(r.paths)
    p=r.paths(j); rec=r.records(j); assert(strcmp(p.group,rec.group) && p.rep==rec.rep);
    if rec.T<=cfg.estimator.denseCutoff, continue; end
    for h=1:numel(p.path)
        v=p.path(h); distances=[min(abs([v.scorePlus1,v.scoreMinus1]-rec.cT)),Inf,abs(v.chi-cfg.estimator.pairTol)];
        if v.rPlus>0, z=sort(v.ratiosPlus); distances(2)=min(distances(2),z(2)-z(1)); end
        if v.rMinus>0, z=sort(v.ratiosMinus); distances(2)=min(distances(2),z(2)-z(1)); end
        for k=1:3
            if distances(k)<best(k), best(k)=distances(k); ids(k)=j; end
        end
    end
end
selected=unique(ids(ids>0)); rows={};
for j=selected
    row=r.records(j); [c,s]=parseGroup(row.group); design=cfg.cases(c);
    rng(row.seed,'twister'); beta=sqrt(sqrt(2)*cfg.sigma2*design.a);
    Q=loger.simulate_gram(cfg.dimensions(s,:),row.T,cfg.H,beta,design.phi,cfg.sigma2,cfg.backend,cfg.memoryMiB);
    fast=loger.spectra_gram(Q,row.d,row.T,cfg.H,cfg.estimator);
    opts=cfg.estimator; opts.eigenMethod='full'; full=loger.spectra_gram(Q,row.d,row.T,cfg.H,opts);
    err=max(abs([fast.upper(:)-full.upper(:);fast.lowerMagnitude(:)-full.lowerMagnitude(:)]));
    assert(err<1e-8);
    matched=find(strcmp({r.records.group},row.group) & [r.records.rep]==row.rep);
    for index=matched
        original=r.records(index); [out,path]=loger.scan_spectra(full,original.cT,opts);
        assert(out.rs==original.rs && out.stopLag==original.stopLag && strcmp(out.status,original.status));
        assert(isequal([path.rPlus],[r.paths(index).path.rPlus]) && isequal([path.rMinus],[r.paths(index).path.rMinus]));
    end
    sample=struct('Q',Q,'seed',row.seed,'group',row.group,'rep',row.rep,'fast',fast,'full',full,'maxError',err);
    loger.save_atomic(fullfile(folder,sprintf('data_c%d_s%d_rep%d.mat',c,s,row.rep)),sample);
    rows{end+1}=struct('type','data','sizeId',s,'caseId',c,'rep',row.rep,'maxError',err,'decisionsIdentical',true); %#ok<AGROW>
end
% Recompute the actual order-statistic draw with full EIG at each large size.
for j=1:numel(r.calibrations)
    cal=r.calibrations(j); s=cal.sizeId; T=cal.T;
    if T<=cfg.estimator.denseCutoff || ~strcmp(cal.method,'actual'), continue; end
    [~,order]=sort(cal.maxima); b=order(cal.orderIndex);
    seed=loger.seed_for(cfg.seedBase,0,s,0,b); rng(seed,'twister');
    Q=loger.simulate_gram(cfg.dimensions(s,:),T,cfg.H,[],[],1,cfg.backend,cfg.memoryMiB);
    sh=trace(Q)/(cal.d*(T+cfg.H)); maximum=0; err=0;
    for h=1:cfg.H
        G=loger.build_gh(Q,cal.d,T,h,sh); ev=sort(eig(G),'descend');
        [u1,l1,i1]=loger.edge_eigenvalues(G,1,cfg.estimator);
        [u9,l9,i9]=loger.edge_eigenvalues(G,cfg.estimator.rbar+1,cfg.estimator);
        assert(strcmp(i1.method,'eigs') && strcmp(i9.method,'eigs') && ~i1.fallback && ~i9.fallback);
        err=max(err,max(abs([u1-ev(1);l1+ev(end);u9(1)-ev(1);l9(1)+ev(end)])));
        maximum=max(maximum,max(loger.log_scores([ev(1),-ev(end)])));
    end
    assert(err<1e-8 && abs(maximum-cal.maxima(b))<1e-10);
    sample=struct('Q',Q,'seed',seed,'sizeId',s,'draw',b,'storedMaximum',cal.maxima(b),'fullMaximum',maximum,'maxError',err);
    loger.save_atomic(fullfile(folder,sprintf('calibration_s%d_draw%d.mat',s,b)),sample);
    rows{end+1}=struct('type','calibration','sizeId',s,'caseId',0,'rep',b,'maxError',err,'decisionsIdentical',true); %#ok<AGROW>
end
report=struct('passed',true,'closestGateDistance',best(1),'closestActiveRatioGap',best(2), ...
    'closestPairDistance',best(3),'rows',[rows{:}]);
loger.save_atomic(fullfile(folder,'report.mat'),report);
fid=fopen(fullfile(folder,'report.json'),'w'); fprintf(fid,'%s\n',jsonencode(report)); fclose(fid);
fprintf('PASS: %d actual data/calibration samples rechecked against full EIG.\n',numel(rows));
end

function [c,s]=parseGroup(group)
ids=sscanf(group,'%d.%d'); c=ids(1); s=ids(2);
end
