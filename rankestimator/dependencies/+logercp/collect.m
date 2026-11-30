function result = collect(c,wantPlots)
%COLLECT Expected jobs only, exact attempt counts, no fabricated missing trials.
if nargin<2, wantPlots=true; end
s=load(fullfile(c.outputDir,'configuration.mat'),'bundle'); meta=s.bundle;
assert(isequaln(meta.signature,logercp.signature(c)),'logercp:Signature','Source/config changed.');
list=logercp.jobs(c); allRows={}; allRanks={}; completed=false(size(list)); jobSeconds=zeros(size(list)); paths={}; timings=struct([]);
for i=1:numel(list)
    path=fullfile(c.outputDir,'jobs',[list(i).id,'.mat']);
    if ~exist(path,'file'), continue; end
    s=load(path,'bundle'); b=s.bundle;
    assert(strcmp(b.runToken,meta.runToken) && isequaln(b.job,list(i)));
    completed(i)=true; allRows{end+1}=b.rows; jobSeconds(i)=b.seconds; %#ok<AGROW>
    if ~isempty(b.rankRecords)
        allRanks{end+1}=b.rankRecords;
        for v=1:numel(b.rankRecords)
            for h=1:numel(b.rankPaths{v})
                z=b.rankPaths{v}(h); z.jobId=b.job.id; z.rep=b.job.rep; z.variant=b.rankRecords(v).variant;
                paths{end+1}=z; %#ok<AGROW>
            end
        end
    end
    t=struct('jobId',b.job.id,'seconds',b.seconds,'generationSeconds',NaN, ...
        'rankSeconds',NaN,'cpcaInitializationSeconds',NaN,'cacheSeconds',NaN,'threads',NaN);
    for name={'generationSeconds','rankSeconds','cpcaInitializationSeconds','cacheSeconds','threads'}
        if isfield(b,name{1}), t.(name{1})=b.(name{1}); end
    end
    if isempty(timings), timings=t; else, timings(end+1)=t; end %#ok<AGROW>
end
rows=[allRows{:}]; ranks=[allRanks{:}];
[summary,paired]=logercp.summarize(rows);
status='PARTIAL';
if all(completed), status='COMPLETE'; end
if ~isempty(rows) && any(strcmp({rows.status},'failed')), status='HAS_FAILURES'; end
result=struct('cfg',c,'metadata',meta,'status',status,'expectedJobs',numel(list), ...
    'completedJobs',sum(completed),'missingJobIds',find(~completed),'jobSeconds',jobSeconds, ...
    'rows',rows,'rankRecords',ranks,'summary',summary,'paired',paired, ...
    'rankPaths',{paths},'timings',timings,'legacyCheck',logercp.legacy_check(rows,c));
logercp.save_atomic(fullfile(c.outputDir,'joint_results.mat'),result);
if ~isempty(rows)
    writetable(struct2table(rows,'AsArray',true),fullfile(c.outputDir,'joint_trials.csv'));
    writetable(struct2table(summary,'AsArray',true),fullfile(c.outputDir,'summary.csv'));
end
if ~isempty(ranks), writetable(struct2table(ranks,'AsArray',true),fullfile(c.outputDir,'rank_trials.csv')); end
if ~isempty(paired), writetable(struct2table(paired,'AsArray',true),fullfile(c.outputDir,'paired_vs_oracle.csv')); end
if ~isempty(paths), writetable(struct2table([paths{:}],'AsArray',true),fullfile(c.outputDir,'rank_paths.csv')); end
if ~isempty(timings), writetable(struct2table(timings,'AsArray',true),fullfile(c.outputDir,'timings.csv')); end
if ~isempty(ranks)
    rs=struct([]);
    for variant={'cal','infl'}
        x=ranks(strcmp({ranks.variant},variant{1})); N=numel(x); p=mean([x.correct]); z=1.95996398454005;
        den=1+z^2/N; mid=(p+z^2/(2*N))/den; half=z*sqrt(p*(1-p)/N+z^2/(4*N^2))/den;
        a=struct('variant',variant{1},'N',N,'correctN',sum([x.correct]),'accuracy',p, ...
            'MCSE',sqrt(p*(1-p)/N),'wilsonLow',mid-half,'wilsonHigh',min(1,mid+half), ...
            'underN',sum([x.rs]<[x.trueRank]),'overN',sum([x.rs]>[x.trueRank]), ...
            'terminalN',sum(strcmp({x.status},'terminal')),'meanStopLag',mean([x.stopLag]));
        if isempty(rs), rs=a; else, rs(end+1)=a; end
    end
    writetable(struct2table(rs,'AsArray',true),fullfile(c.outputDir,'rank_summary.csv'));
end
if ~isempty(paired)
    ps=struct([]);
    for alg={'cpca','hope'}
        for policy={'loger_cal','loger_infl'}
            x=paired(strcmp({paired.algorithm},alg{1}) & strcmp({paired.policy},policy{1}));
            a=struct('algorithm',alg{1},'policy',policy{1},'N',numel(x),'bothFiniteN',sum([x.bothFinite]));
            for metric={'signalHS','covHS','angle'}
                name=[metric{1},'PluginMinusOracle']; v=[x.(name)]; v=v(isfinite(v));
                a.([metric{1},'MeanDifference'])=mean(v); a.([metric{1},'PairedMCSE'])=std(v)/sqrt(numel(v));
            end
            if isempty(ps), ps=a; else, ps(end+1)=a; end
        end
    end
    writetable(struct2table(ps,'AsArray',true),fullfile(c.outputDir,'paired_summary.csv'));
end
fid=fopen(fullfile(c.outputDir,'RUN_STATUS.txt'),'w'); assert(fid>=0);
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'Status: %s\nCompleted jobs: %d/%d\nMATLAB: %s\n',status,sum(completed),numel(list),version);
fprintf(fid,'HS signal: sqrt(mean_t ||estimated signal_t - true signal_t||_F^2).\n');
fprintf(fid,'HS covariance: population lag-zero signal covariance, with population factor variances.\n');
fprintf(fid,'All rows retained; finite nonconverged fits are labelled and included in descriptive loss summaries.\n');
fprintf(fid,'Error bars/MCSE for UHD condition on the one imported/fresh calibration batch.\n');
fprintf(fid,'Timing is shared across policies and must not be summed over aliased fits.\n');
if wantPlots && ~isempty(rows), logercp.plots(result); end
if c.verbose, fprintf('%s: %d/%d jobs. %s\n',status,sum(completed),numel(list),c.outputDir); end
end
