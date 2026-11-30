function report = Run_Max_Replay()
%RUN_MAX_REPLAY Exact paired refresh of all archived paper and stress draws.
root=fileparts(mfilename('fullpath')); addpath(root);
base=fileparts(fileparts(root)); legacy=fullfile(base,'v2_rankestimator','loger_project');
report=struct('estimator_version',loger.estimator_version(),'matlabVersion',version, ...
    'started',datestr(now,30),'profiles',[]);
for profile={'paper','stress'}
    name=profile{1}; source=fullfile(legacy,'results',[name,'_codex_v1']);
    dest=fullfile(root,'results',[name,'_max_v3']); if ~exist(dest,'dir'), mkdir(dest); end
    meta=load(fullfile(source,'configuration.mat')); cfg=meta.bundle.cfg;
    signature=meta.bundle.signature;
    % Freeze the generation, spectral, count and RNG rules. Only terminal
    % aggregation and associated schema/version are allowed to change.
    immutable={'simulate_gram.m','wishart_gram.m','gamma_rand.m','loadings.m','factors.m', ...
        'build_gh.m','spectra_gram.m','edge_eigenvalues.m','count_branch.m','log_scores.m', ...
        'seed_for.m','calibration_draw.m','ridge_values.m','order_quantile.m'};
    for j=1:numel(immutable)
        id=find(strcmp(signature.packageSource(:,1),immutable{j})); assert(isscalar(id));
        assert(strcmp(signature.packageSource{id,2},fileread(fullfile(root,'+loger',immutable{j}))));
    end
    configHash=loger.file_sha256(fullfile(source,'configuration.mat'));
    files=dir(fullfile(source,'data_c*_s*.mat')); rows={}; pathRecords={}; provenance={};
    for f=1:numel(files)
        file=fullfile(files(f).folder,files(f).name); a=load(file); b=a.bundle;
        assert(isequaln(b.signature,signature)); assert(all(b.done) && numel(b.done)==cfg.nRep);
        hash=loger.file_sha256(file); provenance{end+1}=struct('file',file,'sha256',hash); %#ok<AGROW>
        for rep=1:cfg.nRep
            rr=b.records{rep}; pp=b.paths{rep}; assert(numel(rr)==numel(pp));
            for k=1:numel(rr)
                r=rr(k); p=pp(k).path;
                assert(r.rep==rep && r.seed==loger.seed_for(cfg.seedBase,1,b.sizeId,b.caseId,rep));
                assert(strcmp(r.group,pp(k).group) && strcmp(r.variant,pp(k).variant) && strcmp(r.calibration,pp(k).calibration));
                o=loger.replay_path(p,r,cfg.estimator.rbar,cfg.estimator.pairTol,'max');
                scenario=sprintf('%s_%s_s%d_%s_%s',name,r.caseName,r.sizeId,r.calibration,r.variant);
                minRank=loger.aggregate_branches(o.count_plus,o.count_minus,'min');
                avgRank=loger.aggregate_branches(o.count_plus,o.count_minus,'avgceil');
                assert(minRank==r.rs && minRank<=avgRank && avgRank<=o.rs);
                row=struct('scenario_id',string(scenario),'profile',string(name),'caseName',string(r.caseName), ...
                    'sizeId',r.sizeId,'T',r.T,'d',r.d,'replicate_id',rep,'data_seed',r.seed, ...
                    'data_hash',"not_saved_raw_data",'source_record_hash',string(hash),'config_hash',string(configHash), ...
                    'estimator_version',string(loger.estimator_version()),'rank_aggregation',"max", ...
                    'calibration_id',string(sprintf('%s_s%d',r.calibration,r.sizeId)), ...
                    'calibration',string(r.calibration),'variant',string(r.variant),'cT',r.cT, ...
                    'rank_target_type',"strong_components",'rank_target',r.rStrong,'structural_rank',r.rTotal, ...
                    'stop_lag',r.stopLag,'status',string(r.status),'accepted',o.accepted, ...
                    'count_plus',o.count_plus,'count_minus',o.count_minus,'rank_min',minRank, ...
                    'rank_avgceil',avgRank,'rank_max',o.rs,'counts_equal',o.count_plus==o.count_minus, ...
                    'any_bound_hit',any([p(1:r.stopLag).boundHit]),'any_gate_all_H',any([p.rPlus]>0 | [p.rMinus]>0), ...
                    'any_gate_visited',any([p(1:r.stopLag).rPlus]>0 | [p(1:r.stopLag).rMinus]>0), ...
                    'source_file',string(file),'path_index',numel(pathRecords)+1);
                assert(row.any_bound_hit==r.boundHit && row.any_gate_all_H==r.anyGateOpen);
                rows{end+1}=row; pathRecords{end+1}=struct('scenario_id',scenario,'replicate_id',rep,'path',p); %#ok<AGROW>
            end
        end
    end
    R=struct2table([rows{:}]); R=sortrows(R,{'scenario_id','replicate_id'});
    assert(height(R)==numel(cfg.T_values)*numel(cfg.cases)*cfg.nRep*numel(cfg.calibrationMethods)*numel(cfg.ridgeVariants));
    assert(height(unique(R(:,{'scenario_id','replicate_id'})))==height(R));
    [S,P,X]=loger.aggregation_summary(R);
    writetable(R,fullfile(dest,'replicates_max_v3.csv')); writetable(S,fullfile(dest,'summary_max_v3.csv'));
    writetable(P,fullfile(dest,'paired_differences_max_v3.csv')); writetable(X,fullfile(dest,'rank_transitions_max_v3.csv'));
    writetable(struct2table([provenance{:}]),fullfile(dest,'source_manifest_max_v3.csv'));
    cfgMax=cfg; cfgMax.codeVersion=loger.estimator_version();
    cfgMax.estimator.rank_aggregation='max'; cfgMax.outputDir=dest;
    signatureMax=loger.run_signature(cfgMax);
    save(fullfile(dest,'replay_max_v3.mat'),'R','S','P','X','pathRecords','cfg','signature','cfgMax','signatureMax','-v7.3');
    fid=fopen(fullfile(dest,'configuration_max_v3.json'),'w'); assert(fid>=0);
    fprintf(fid,'%s\n',jsonencode(cfgMax,PrettyPrint=true)); fclose(fid);
    seeds=unique(R(:,{'caseName','sizeId','replicate_id','data_seed','source_record_hash','config_hash'}));
    writetable(seeds,fullfile(dest,'seed_manifest_max_v3.csv'));
    copyfile(fullfile(source,'calibration.csv'),fullfile(dest,'frozen_calibration_max_v3.csv'));
    copyfile(fullfile(source,'lag_paths.csv'),fullfile(dest,'unchanged_lag_paths_max_v3.csv'));
    if strcmp(name,'paper'), write_table2(R,dest); end
    if strcmp(name,'stress')
        null=R(R.rank_target==0 & R.caseName=="N0_pure_noise",:);
        [NS,~,~]=loger.aggregation_summary(null);
        writetable(NS(NS.stratum=="all",:),fullfile(dest,'iid_null_check_max_v3.csv'));
    end
    item=struct('profile',name,'rows',height(R),'datasets',height(unique(R(:,{'caseName','sizeId','replicate_id'}))), ...
        'changed_min_to_max',sum(R.rank_min~=R.rank_max),'accepted_unchanged',all(R.rank_min(R.accepted)==R.rank_max(R.accepted)), ...
        'old_min_exact',true,'complete',true);
    report.profiles=[report.profiles,item]; fprintf('%s: %d rows replayed; %d changed.\n',name,height(R),item.changed_min_to_max);
end
report.finished=datestr(now,30); save(fullfile(root,'validation','replay_report_max_v3.mat'),'report');
fid=fopen(fullfile(root,'validation','replay_report_max_v3.json'),'w'); fprintf(fid,'%s\n',jsonencode(report,PrettyPrint=true)); fclose(fid);
end
function write_table2(R,dest)
Q=R(R.calibration=="actual" & R.variant=="cal",:); rows={};
fid=fopen(fullfile(dest,'table2_max_v3.tex'),'w'); clean=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%% MATLAB paired replay, loger-2.0.0-max, all 100 replicates per cell.\n');
fprintf(fid,'\\begin{table}[tbp]\n\\centering\n\\caption{Strong-factor estimation with terminal maximum aggregation over 100 repetitions per case and size. Parentheses report sample standard deviations.}\n\\label{table rank simulation results}\n');
fprintf(fid,'\\begin{tabular}{rrrrr}\n\\hline\n$T$ & $\\widehat r_s$ & $\\widehat h_{\\mathrm{stop}}$ & Correct (\\%%) & Terminal (\\%%) \\\\\n\\hline\n');
for caseName=unique(Q.caseName).'
    A=Q(Q.caseName==caseName,:); caseId=str2double(extractBetween(caseName,2,2));
    fprintf(fid,'\\multicolumn{5}{l}{Case %d: $r_s=%d$} \\\\\n',caseId,A.rank_target(1));
    for t=unique(A.T).'
        B=A(A.T==t,:); k=B.rank_max;
        q=struct('case',caseId,'T',t,'r_s',B.rank_target(1),'N',height(B),'mean_rank',mean(k),'sd_rank',std(k), ...
            'mean_stop_lag',mean(B.stop_lag),'sd_stop_lag',std(B.stop_lag),'correct_pct',100*mean(k==B.rank_target), ...
            'under_pct',100*mean(k<B.rank_target),'over_pct',100*mean(k>B.rank_target),'terminal_pct',100*mean(B.status=="terminal"));
        rows{end+1}=q; %#ok<AGROW>
        fprintf(fid,'%d & %.2f (%.2f) & %.2f (%.2f) & %.0f & %.0f \\\\\n',t,q.mean_rank,q.sd_rank,q.mean_stop_lag,q.sd_stop_lag,q.correct_pct,q.terminal_pct);
    end
end
fprintf(fid,'\\hline\n\\end{tabular}\n\\end{table}\n');
writetable(struct2table([rows{:}]),fullfile(dest,'table2_max_v3.csv'));
end
