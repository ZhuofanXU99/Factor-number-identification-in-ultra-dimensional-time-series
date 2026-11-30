function bundle = trial_uhd(c,job,cal)
%TRIAL_UHD One sample -> Log-ER -> cached fits for each distinct requested rank.
policies=arrayfun(@(r)sprintf('fixed_R%d',r),c.rankGrid,'UniformOutput',false);
policies=[policies,{'oracle','loger_cal','loger_infl'}];
ranks=[c.rankGrid,numel(c.a),NaN,NaN];
errors={}; rankPaths=cell(1,2); rr=struct([]); D=[];
try
    timer=tic; D=logercp.make_dataset(c,job); generationSeconds=toc(timer);
    timer=tic;
    sp=loger.spectra_gram(D.Q,D.d,c.TLogER,c.H,c.rankOptions);
    rankSeconds=toc(timer);
    for v=1:2
        if v==1, ct=cal.cCal; name='cal'; else, ct=cal.cInfl; name='infl'; end
        [out,path]=loger.scan_spectra(sp,ct,c.rankOptions);
        one=struct('jobId',job.id,'rep',job.rep,'seed',job.seed,'variant',name, ...
            'rs',out.rs,'trueRank',numel(c.a),'correct',double(out.rs==numel(c.a)), ...
            'stopLag',out.stopLag,'status',out.status,'cT',ct,'sigma2hat',out.sigma2hat, ...
            'count_plus',out.count_plus,'count_minus',out.count_minus, ...
            'accepted',out.accepted,'rank_aggregation',out.rank_aggregation, ...
            'estimator_version',out.estimator_version);
        if isempty(rr), rr=one; else, rr(end+1)=one; end %#ok<AGROW>
        ranks(end-2+v)=out.rs; rankPaths{v}=path;
    end
catch ME
    errors{end+1}=getReport(ME,'extended','hyperlinks','off');
    rows=make_rows(job,c,policies,ranks);
    for j=1:numel(rows), rows(j).errorId=ME.identifier; rows(j).errorMessage=ME.message; end
    folder=''; if ~isempty(D), folder=D.folder; end
    bundle=struct('rows',rows,'rankRecords',rr,'rankPaths',{rankPaths},'errors',{errors},'datasetFolder',folder);
    return;
end
assert(all(isfinite(ranks) & ranks>=0 & ranks<=min(D.dims)),'logercp:Rank','Rank is never clipped.');
rows=make_rows(job,c,policies,ranks); uniqueRanks=unique(ranks);
c0=[]; cacheSeconds=NaN; initSeconds=NaN;
try
    timer=tic; c0=logercp.stream_cpca(D,max(uniqueRanks),c.uhdOptions,c.memoryMiB);
    initSeconds=toc(timer);
    timer=tic; D=logercp.cache_dataset(D,c.contractionBackend,c.memoryMiB); cacheSeconds=toc(timer);
catch ME
    c0=[]; errors{end+1}=getReport(ME,'extended','hyperlinks','off');
    for j=1:numel(rows), rows(j).errorId=ME.identifier; rows(j).errorMessage=ME.message; end
end
if ~isempty(c0)
    for r=uniqueRanks
        if c.verbose, fprintf('  fitting R=%d\n',r); end
        A=cellfun(@(x)x(:,1:r),c0.A,'UniformOutput',false); B=cell(size(A));
        base=[logercp.empty_row(job,c,'cache','cpca',r),logercp.empty_row(job,c,'cache','hope',r)];
        try
            timer=tic; nf=0; mg=Inf;
            for k=1:numel(A)
                [B{k},g]=cpfm.dual(A{k},c.uhdOptions.gramFloor);
                nf=nf+g.nFloored; if r>0, mg=min(mg,g.minEigenvalue); end
            end
            if r==0, mg=NaN; end
            fit=struct('A',{A},'scores',logercp.stream_scores(D,B), ...
                'nFloored',nf,'minGramEigenvalue',mg);
            base(1)=logercp.evaluate(base(1),fit,D.truth,c.uhdOptions.h,toc(timer));
            if isfield(c0.eigInfo,'liftResidual'), base(1).eigResidual=c0.eigInfo.liftResidual; end
        catch ME
            errors{end+1}=getReport(ME,'extended','hyperlinks','off');
            base(1).errorId=ME.identifier; base(1).errorMessage=ME.message;
        end
        try
            timer=tic; fit=logercp.stream_hope(D,A,c.uhdOptions);
            base(2)=logercp.evaluate(base(2),fit,D.truth,c.uhdOptions.h,toc(timer));
            base(2).eigResidual=fit.maxResidual;
        catch ME
            errors{end+1}=getReport(ME,'extended','hyperlinks','off');
            base(2).errorId=ME.identifier; base(2).errorMessage=ME.message;
        end
        if c.verbose, fprintf('  R=%d HOPE: %s, iterations=%d, HS=%.6g, %.1fs\n',r,base(2).status,base(2).iterations,base(2).signalHS,base(2).fitSeconds); end
        for p=find(ranks==r)
            for alg=1:2
                row=base(alg); row.policy=policies{p}; rows(2*p-2+alg)=row;
            end
        end
    end
else
    initSeconds=NaN;
end
bundle=struct('rows',rows,'rankRecords',rr,'rankPaths',{rankPaths},'errors',{errors}, ...
    'datasetFolder',D.folder,'cpcaInitializationSeconds',initSeconds,'generationSeconds',generationSeconds, ...
    'rankSeconds',rankSeconds,'cacheSeconds',cacheSeconds);
% Cleanup is performed by the driver only AFTER this bundle has been saved.
end
function rows=make_rows(job,c,policies,ranks)
parts=cell(1,2*numel(policies));
for p=1:numel(policies)
    parts{2*p-1}=logercp.empty_row(job,c,policies{p},'cpca',ranks(p));
    parts{2*p}=logercp.empty_row(job,c,policies{p},'hope',ranks(p));
end
rows=[parts{:}];
end
