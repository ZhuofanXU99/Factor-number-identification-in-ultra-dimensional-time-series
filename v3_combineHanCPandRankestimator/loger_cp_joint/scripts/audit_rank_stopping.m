function audit_rank_stopping
%AUDIT_RANK_STOPPING Read-only replay of saved stopping paths and source audit.
% Does not generate ambient data, refit HOPE, or modify formal results.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root);
deps=Setup_LogER_CP(); folder=fullfile(root,'validation','rank_stopping_audit');
if ~exist(folder,'dir'), mkdir(folder); end
oldFolder=fullfile(deps.logerRoot,'results','paper_codex_v1');
s=load(fullfile(oldFolder,'configuration.mat'),'bundle'); old=s.bundle.cfg;
s=load(fullfile(oldFolder,'calibration_actual_s2.mat'),'bundle'); oldCal=s.bundle;
for j=1:size(oldCal.signature.packageSource,1)
    name=oldCal.signature.packageSource{j,1};
    assert(strcmp(oldCal.signature.packageSource{j,2},fileread(fullfile(deps.logerRoot,'+loger',name))));
end
fprintf('PASS: current Log-ER package exactly matches historical calibration source.\n');
summaries=struct([]); failures=table; theoryRows=struct([]);
latentRows=struct([]); rngBefore=rng; restore=onCleanup(@()rng(rngBefore)); %#ok<NASGU>
for design={'uhd','uhd_positive_ar'}
    name=design{1}; f=fullfile(root,'results',name);
    s=load(fullfile(f,'configuration.mat'),'bundle'); meta=s.bundle; c=meta.cfg;
    assert(isequaln(c.rankOptions,old.estimator));
    assert(isequal(c.dimsUHD,old.dimensions(2,:)) && c.TLogER==old.T_values(2));
    assert(c.H==old.H && c.sigma2==old.sigma2 && isequal(c.a,old.cases(1).a));
    assert(meta.calibration.cCal==oldCal.cal.cCal && meta.calibration.cInfl==oldCal.cal.cInfl);
    for j=1:size(meta.signature.sources,1)
        file=meta.signature.sources{j,1};
        if startsWith(file,'+loger/')
            assert(strcmp(meta.signature.sources{j,2},fileread(fullfile(deps.logerRoot,file))));
        end
    end
    R=readtable(fullfile(f,'rank_trials.csv'),'TextType','string');
    P=readtable(fullfile(f,'rank_paths.csv'),'TextType','string');
    for j=1:height(R)
        p=P(P.rep==R.rep(j) & P.variant==R.variant(j),:); p=sortrows(p,'lag');
        assert(isequal(p.lag,(1:c.H)'));
        assert(all(logical(p.pairAccepted)==(p.rPlus==p.rMinus & p.chi<=c.rankOptions.pairTol)));
        % Recompute branch choices from stored scores/ratios, then replay stop.
        for side={'Plus','Minus'}
            fields=compose("ratios%s_%d",side{1},1:c.rankOptions.rbar);
            [~,rr]=min(p{:,fields},[],2);
            rr(p.(['score',side{1},'1'])<=R.cT(j))=0;
            assert(isequal(rr,p.(['r',side{1}])));
        end
        hit=find(p.pairAccepted,1);
        if isempty(hit)
            hit=c.H; rank=loger.aggregate_branches(p.rPlus(end),p.rMinus(end),c.rankOptions.rank_aggregation); status="terminal";
        else
            rank=p.rPlus(hit); status="accepted";
        end
        assert(R.stopLag(j)==hit && R.rs(j)==rank && R.status(j)==status);
        assert(all(logical(p.usedForEstimation)==(p.lag<=hit)));
        assert(all(logical(p.postStopDiagnostic)==(p.lag>hit)));
        assert(all(logical(p.isStop)==(p.lag==hit)));
        if ~R.correct(j)
            z=R(j,:); z.design=string(name); z.rPlusAtStop=p.rPlus(hit); z.rMinusAtStop=p.rMinus(hit);
            z.chiAtStop=p.chi(hit); b=p.rPlus==3 & p.rMinus==3 & p.lag<=hit;
            z.bothThreeLags=sum(b); z.minChiWhenBothThree=Inf;
            if any(b), z.minChiWhenBothThree=min(p.chi(b)); end
            if isempty(failures), failures=z; else, failures=[failures;z]; end %#ok<AGROW>
        end
    end
    for v=["cal","infl"]
        r=R(R.variant==v,:);
        z=struct('design',name,'variant',char(v),'N',height(r),'correct',sum(r.correct), ...
            'meanStop',mean(r.stopLag),'terminal',sum(r.status=="terminal"), ...
            'terminalErrors',sum(r.status=="terminal" & ~r.correct), ...
            'acceptedErrors',sum(r.status=="accepted" & ~r.correct));
        if isempty(summaries), summaries=z; else, summaries(end+1)=z; end %#ok<AGROW>
    end
    a=loger.theory_path(c.a,c.phi,c.H,c.rankOptions.pairTol);
    z=struct('design',name,'phi',c.phi,'firstPopulationAcceptedLag',a.firstAcceptedLag, ...
        'populationRank',a.firstAcceptedRank,'identificationSatisfied',a.identificationSatisfied);
    if isempty(theoryRows), theoryRows=z; else, theoryRows(end+1)=z; end %#ok<AGROW>
    fprintf('PASS %s: %d saved estimates replayed, including branch ratios, first acceptance and terminal rule.\n',name,height(R));
    fprintf('phi=(%.2f %.2f %.2f), h_CP=%d, h_LogER=scan 1:%d, population first acceptance=%d.\n', ...
        c.phi,c.uhdOptions.h,c.H,a.firstAcceptedLag);
    jobs=logercp.jobs(c);
    for rep=1:c.nRepUHD
        rng(jobs(rep).seed,'twister');
        cpfm.generate_loadings(c.dimsUHD,3,0);
        F=loger.factors(c.TLogER+c.H,c.phi);
        F0=F(:,1:c.TLogER); Fh=F(:,c.H+(1:c.TLogER));
        M0=F0*F0.'/c.TLogER; Mh=Fh*F0.'/c.TLogER;
        off=M0(triu(true(3),1));
        z=struct('design',name,'rep',rep,'offDiagonalRMS',sqrt(mean(off.^2)), ...
            'maxAbsOffDiagonal',max(abs(off)),'lagHFactorCrossNorm',norm(Mh,'fro'));
        if isempty(latentRows), latentRows=z; else, latentRows(end+1)=z; end %#ok<AGROW>
    end
end
S=struct2table(summaries); disp(S); writetable(S,fullfile(folder,'stopping_summary.csv'));
writetable(failures,fullfile(folder,'all_rank_errors.csv'));
writetable(struct2table(theoryRows),fullfile(folder,'population_comparison.csv'));
save(fullfile(folder,'audit.mat'),'summaries','failures','theoryRows');
writetable(struct2table(latentRows),fullfile(folder,'latent_sample_moments.csv'));
for design={'uhd','uhd_positive_ar'}
    v=latentRows(strcmp({latentRows.design},design{1}));
    fprintf('%s latent sample moments: mean off-diagonal RMS %.6g; mean lag-H cross norm %.6g.\n', ...
        design{1},mean([v.offDiagonalRMS]),mean([v.lagHFactorCrossNorm]));
end
% Reproduce three preselected historical small-Gram draws, not ambient CP fits.
oldRows=readtable(fullfile(oldFolder,'replicates.csv'),'TextType','string');
for rep=[1 20 100]
    [r,~]=loger.data_rep(old,2,1,rep,{oldCal.cal});
    for j=1:numel(r)
        prev=oldRows(oldRows.sizeId==2 & oldRows.caseName=="P1_all_strong" & oldRows.rep==rep & ...
            oldRows.variant==string(r(j).variant) & oldRows.calibration=="actual",:);
        assert(height(prev)==1 && prev.rs==r(j).rs && prev.stopLag==r(j).stopLag ...
            && prev.status==string(r(j).status));
    end
end
fprintf('PASS: historical reps 1,20,100 reproduce exact ranks, stopping lags and status under current dependency.\n');
fprintf('Calibration unchanged: cal=%.16g, infl=%.16g.\n',oldCal.cal.cCal,oldCal.cal.cInfl);
fprintf('Saved audit: %s\n',folder);
end
