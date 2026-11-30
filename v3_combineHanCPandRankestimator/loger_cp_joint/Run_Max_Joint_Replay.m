function report = Run_Max_Joint_Replay()
%RUN_MAX_JOINT_REPLAY Select audited same-sample fixed-rank fit records.
% The saved finite-iteration outputs are genuine fits at each requested R.
% No fit is interpolated and no new model is inferred from its rank label.
root=fileparts(mfilename('fullpath')); addpath(root); deps=Setup_LogER_CP();
base=fileparts(fileparts(root)); legacy=fullfile(base,'v2_combineHanCPandRankestimator','loger_cp_joint');
report=struct('version','logercp-2.0.0-max','matlabVersion',version,'profiles',[]);
for profile={'uhd_positive_ar','uhd'}
    name=profile{1}; src=fullfile(legacy,'results',name); dst=fullfile(root,'results',[name,'_max_v3']);
    if ~exist(dst,'dir'), mkdir(dst); end
    s=load(fullfile(src,'configuration.mat')); meta=s.bundle; c=meta.cfg;
    assert(c.nRepUHD==100 && isequal(c.rankGrid,1:6));
    assert(strcmp(meta.matlabVersion,version));
    sig=meta.signature.sources;
    immutable={'make_dataset','basis_rows','block_digest','read_block','stream_cpca', ...
        'cache_dataset','stream_project','stream_scores','stream_hope','evaluate','hs_errors','cp_gram','jobs'};
    for f=immutable
        file=['+logercp/',f{1},'.m']; k=find(strcmp(sig(:,1),file)); assert(isscalar(k));
        assert(strcmp(sig{k,2},fileread(fullfile(root,file))),'Changed fit source: %s',file);
    end
    for k=1:size(sig,1)
        if startsWith(sig{k,1},'+cpfm/')
            assert(strcmp(sig{k,2},fileread(fullfile(deps.hanRoot,sig{k,1}))),'Han fit dependency changed.');
        end
    end
    % The archived driver computed cPCA at max(uniqueRanks), then truncated
    % its identical leading columns for each R, and shared each fitted R.
    ix=find(strcmp(sig(:,1),'+logercp/trial_uhd.m'));
    assert(contains(sig{ix,2},'stream_cpca(D,max(uniqueRanks)'));
    assert(contains(sig{ix,2},'x(:,1:r)') && contains(sig{ix,2},'for p=find(ranks==r)'));
    configHash=loger.file_sha256(fullfile(src,'configuration.mat'));
    jobs=logercp.jobs(c); ranks={}; fits={}; paths={}; prov={}; fixedRows={};
    for j=1:numel(jobs)
        job=jobs(j); file=fullfile(src,'jobs',[job.id,'.mat']); s=load(file); b=s.bundle;
        assert(isequaln(job,b.job) && strcmp(b.runToken,meta.runToken));
        assert(strcmp(b.matlabVersion,version) && isempty(b.errors));
        hash=loger.file_sha256(file); prov{end+1}=struct('file',file,'sha256',hash); %#ok<AGROW>
        old=b.rows;
        assert(numel(old)==18 && all([old.seed]==job.seed) && all([old.rep]==job.rep));
        % Independently require every saved legacy policy to equal the fit
        % row at its actual R, including failures/nonconvergence and timings.
        for k=1:numel(old)
            fixed=old(strcmp({old.policy},sprintf('fixed_R%d',old(k).fitRank)) & strcmp({old.algorithm},old(k).algorithm));
            assert(isscalar(fixed));
            assert(isequaln(rmfield(fixed,'policy'),rmfield(old(k),'policy')),'Legacy cached fit mismatch.');
        end
        fixedRows{end+1}=old(startsWith({old.policy},'fixed_R')); %#ok<AGROW>
        for v=1:numel(b.rankRecords)
            rr=b.rankRecords(v); p=b.rankPaths{v};
            assert(rr.rep==job.rep && rr.seed==job.seed && strcmp(rr.jobId,job.id));
            if strcmp(rr.variant,'cal'), assert(rr.cT==meta.calibration.cCal); else, assert(rr.cT==meta.calibration.cInfl); end
            o=loger.replay_path(p,rr,c.rankOptions.rbar,c.rankOptions.pairTol,'max');
            a=o.count_plus; z=o.count_minus;
            q=struct('scenario_id',string([name,'_',rr.variant]),'replicate_id',job.rep,'jobId',string(job.id), ...
                'data_seed',job.seed,'data_hash',"not_saved_raw_data",'source_record_hash',string(hash), ...
                'config_hash',string(configHash),'estimator_version',string(loger.estimator_version()), ...
                'rank_aggregation',"max",'calibration_id',string(meta.calibration.origin),'variant',string(rr.variant), ...
                'cT',rr.cT,'rank_target_type',"strong_components_equal_structural_rank",'rank_target',numel(c.a), ...
                'stop_lag',rr.stopLag,'status',string(rr.status),'accepted',o.accepted, ...
                'count_plus',a,'count_minus',z,'rank_min',loger.aggregate_branches(a,z,'min'), ...
                'rank_avgceil',loger.aggregate_branches(a,z,'avgceil'),'rank_max',o.rs, ...
                'counts_equal',a==z,'any_bound_hit',any([p(1:rr.stopLag).boundHit]), ...
                'any_gate_all_H',any([p.rPlus]>0 | [p.rMinus]>0), ...
                'any_gate_visited',any([p(1:rr.stopLag).rPlus]>0 | [p(1:rr.stopLag).rMinus]>0), ...
                'source_file',string(file),'path_index',numel(paths)+1);
            ranks{end+1}=q; paths{end+1}=struct('jobId',job.id,'variant',rr.variant,'path',p); %#ok<AGROW>
            for mode={'min','avgceil','max','oracle'}
                m=mode{1}; if strcmp(m,'oracle'), r=numel(c.a); else, r=q.(['rank_',m]); end
                assert(r>=0 && r<=min(c.dimsUHD),'Rank is never clipped.');
                for algorithm={'cpca','hope'}
                    alg=algorithm{1}; fit=old(strcmp({old.policy},sprintf('fixed_R%d',r)) & strcmp({old.algorithm},alg));
                    assert(isscalar(fit),'Missing actual fitted rank; regenerate this job before publishing.');
                    fit.policy=[rr.variant,'_',m]; fit.rank_aggregation=m; fit.estimator_version=loger.estimator_version();
                    fit.rank_requested=r; fit.rank_used=fit.fitRank; assert(fit.rank_requested==fit.rank_used);
                    fit.variant=rr.variant; fit.source_policy=sprintf('fixed_R%d',r); fit.source_file=file;
                    fit.source_record_hash=hash; fit.config_hash=configHash; fit.fit_seed='deterministic_sin_v0';
                    fit.fit_reused=true; fit.original_joint_initialization_seconds=b.cpcaInitializationSeconds;
                    fit.original_generation_seconds=b.generationSeconds; fit.original_rank_seconds=b.rankSeconds;
                    fit.original_cache_seconds=b.cacheSeconds; fits{end+1}=fit; %#ok<AGROW>
                end
            end
        end
    end
    R=sortrows(struct2table([ranks{:}]),{'scenario_id','replicate_id'}); F=struct2table([fits{:}]);
    for column=F.Properties.VariableNames
        v=column{1}; if iscell(F.(v)) && all(cellfun(@ischar,F.(v))), F.(v)=string(F.(v)); end
    end
    fixed=struct2table([fixedRows{:}]);
    assert(height(R)==200 && height(F)==1600 && height(fixed)==1200);
    [S,P,X]=loger.aggregation_summary(R);
    writetable(R,fullfile(dst,'rank_trials_max_v3.csv')); writetable(F,fullfile(dst,'joint_trials_max_v3.csv'));
    writetable(S,fullfile(dst,'rank_summary_max_v3.csv')); writetable(P,fullfile(dst,'rank_paired_differences_max_v3.csv'));
    writetable(X,fullfile(dst,'rank_transitions_max_v3.csv')); writetable(fixed,fullfile(dst,'unaffected_fixed_rank_trials.csv'));
    writetable(struct2table([prov{:}]),fullfile(dst,'source_manifest_max_v3.csv'));
    [FS,FP]=fit_summary(F); writetable(FS,fullfile(dst,'fit_summary_max_v3.csv'));
    writetable(FP,fullfile(dst,'fit_paired_differences_max_v3.csv'));
    cfgMax=c; cfgMax.version='logercp-2.0.0-max'; cfgMax.deps=deps;
    cfgMax.rankOptions.rank_aggregation='max'; cfgMax.outputDir=dst;
    cfgMax.calibrationRelativeDir=fullfile('legacy_inputs','paper_codex_v1');
    signatureMax=logercp.signature(cfgMax);
    save(fullfile(dst,'joint_replay_max_v3.mat'),'R','F','S','P','X','FS','FP','paths','c','meta','fixed','cfgMax','signatureMax','-v7.3');
    fid=fopen(fullfile(dst,'configuration_max_v3.json'),'w'); assert(fid>=0);
    fprintf(fid,'%s\n',jsonencode(cfgMax,PrettyPrint=true)); fclose(fid);
    seeds=unique(R(:,{'jobId','replicate_id','data_seed','source_record_hash','config_hash'}));
    writetable(seeds,fullfile(dst,'seed_manifest_max_v3.csv'));
    Plot_Max_Joint_Results(F,dst);
    % Preserve the independent full-100 fixed-rank motivation figure.
    if strcmp(name,'uhd_positive_ar')
        for ext={'png','pdf','fig'}
            file=['uhd_rank_sweep_signalHS.',ext{1}];
            copyfile(fullfile(src,'figure_correct','publication_100',file),fullfile(dst,['figure3_fixed_rank_unchanged.',ext{1}]));
        end
    end
    item=struct('profile',name,'N',100,'rank_rows',height(R),'fit_rows',height(F), ...
        'changed_cal',sum(R.rank_min(R.variant=="cal")~=R.rank_max(R.variant=="cal")), ...
        'changed_infl',sum(R.rank_min(R.variant=="infl")~=R.rank_max(R.variant=="infl")), ...
        'missing_fit_records',0,'legacy_policy_exact',true,'completed',true);
    report.profiles=[report.profiles,item]; fprintf('%s: 100 jobs verified, 1600 policy/method rows.\n',name);
end
report.finished=datestr(now,30);
fid=fopen(fullfile(root,'validation','joint_replay_report_max_v3.json'),'w'); fprintf(fid,'%s\n',jsonencode(report,PrettyPrint=true)); fclose(fid);
end
function [S,P]=fit_summary(F)
rows={}; pairs={}; metrics={'angle','signalHS','covHS'};
for variant=unique(F.variant).'
 for alg=unique(F.algorithm).'
  A=F(F.variant==variant & F.algorithm==alg,:);
  for m=["oracle","min","avgceil","max"]
   B=A(A.rank_aggregation==m,:);
   for met=metrics
    v=met{1}; values=B.(v); keep=isfinite(values) & B.status~="failed"; x=values(keep); z=log(max(x,1e-12));
    q=struct('variant',variant,'algorithm',alg,'rank_aggregation',m,'metric',string(v), ...
        'N_total',height(B),'N_finite',numel(x),'failed',sum(B.status=="failed"), ...
        'nonconverged',sum(B.status=="nonconverged"),'failure_rate',mean(B.status=="failed"), ...
        'mean_error',mean(x),'sd_error',std(x),'median_error',median(x), ...
        'q25',cpfm.quantiles(x,.25),'q75',cpfm.quantiles(x,.75), ...
        'mean_log_error',mean(z),'log_MCSE',std(z)/sqrt(numel(z)), ...
        'mean_iterations',mean(B.iterations,'omitnan'),'mean_fit_seconds',mean(B.fitSeconds,'omitnan'));
    rows{end+1}=q; %#ok<AGROW>
   end
  end
  for before=["min","avgceil","oracle"]
   B=sortrows(A(A.rank_aggregation==before,:),'rep'); C=sortrows(A(A.rank_aggregation=="max",:),'rep');
   assert(isequal(B.rep,C.rep));
   for met=metrics
    v=met{1}; keep=isfinite(B.(v)) & isfinite(C.(v)) & B.status~="failed" & C.status~="failed";
    for scale=["raw","log"]
     x=B.(v)(keep); y=C.(v)(keep); if scale=="log", x=log(max(x,1e-12)); y=log(max(y,1e-12)); end
     d=y-x; mu=mean(d); se=std(d)/sqrt(numel(d));
     pairs{end+1}=struct('variant',variant,'algorithm',alg,'comparison',before+"_to_max", ...
        'metric',string(v),'scale',scale,'N_pairs',numel(d),'unpaired',sum(~keep), ...
        'mean_difference',mu,'paired_MCSE',se,'normal95_lower',mu-1.96*se,'normal95_upper',mu+1.96*se); %#ok<AGROW>
    end
   end
  end
 end
end
S=struct2table([rows{:}]); P=struct2table([pairs{:}]);
end
