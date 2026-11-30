function [S,P,X] = aggregation_summary(R)
%AGGREGATION_SUMMARY Same-sample summaries, strata, paired MCSE, transitions.
% R contains one row per sample/config, with all three ranks in wide form.
rows={}; pairs={}; transitions={}; modes={'min','avgceil','max'};
for scenario=unique(R.scenario_id).'
    A=R(R.scenario_id==scenario,:);
    strata={'all','accepted','terminal_equal','terminal_unequal'};
    for ss=1:numel(strata)
        switch strata{ss}
            case 'all', keep=true(height(A),1);
            case 'accepted', keep=A.accepted;
            case 'terminal_equal', keep=A.status=="terminal" & A.counts_equal;
            case 'terminal_unequal', keep=A.status=="terminal" & ~A.counts_equal;
        end
        B=A(keep,:); n=height(B);
        for m=1:3
            k=B.(['rank_',modes{m}]); target=B.rank_target;
            q=struct('scenario_id',scenario,'rank_aggregation',string(modes{m}), ...
                'stratum',string(strata{ss}),'N',n,'estimation_failures',0, ...
                'rank_target',A.rank_target(1),'mean_rank',mean(k),'sd_rank',std(k), ...
                'correct',mean(k==target),'under',mean(k<target),'over',mean(k>target), ...
                'MAE',mean(abs(k-target)),'MSE',mean((k-target).^2), ...
                'under_depth',mean(max(target-k,0)),'over_depth',mean(max(k-target,0)), ...
                'accepted',mean(B.accepted),'terminal',mean(B.status=="terminal"), ...
                'terminal_unequal',mean(B.status=="terminal" & ~B.counts_equal), ...
                'bound_hit',mean(B.any_bound_hit),'mean_stop_lag',mean(B.stop_lag), ...
                'sd_stop_lag',std(B.stop_lag),'any_gate_all_H',mean(B.any_gate_all_H), ...
                'any_gate_visited',mean(B.any_gate_visited),'final_positive',mean(k>0));
            if n>0, assert(abs(q.correct+q.under+q.over-1)<1e-12); end
            rows{end+1}=q; %#ok<AGROW>
        end
    end
    for m=1:2
        before=A.(['rank_',modes{m}]); after=A.rank_max; target=A.rank_target;
        metrics={'correct','under','over','MAE','MSE','rank'};
        differences={double(after==target)-double(before==target),double(after<target)-double(before<target), ...
            double(after>target)-double(before>target),abs(after-target)-abs(before-target), ...
            (after-target).^2-(before-target).^2,after-before};
        for v=1:numel(metrics)
            d=differences{v}; mu=mean(d); se=std(d)/sqrt(numel(d));
            pairs{end+1}=struct('scenario_id',scenario,'comparison',string([modes{m},'_to_max']), ...
                'metric',string(metrics{v}),'N_pairs',numel(d),'unpaired',0, ...
                'mean_difference',mu,'paired_MCSE',se,'normal95_lower',mu-1.96*se, ...
                'normal95_upper',mu+1.96*se); %#ok<AGROW>
        end
        for u=unique(before).'
            for v=unique(after).'
                take=before==u & after==v; n=sum(take); if n==0, continue; end
                state={'under','correct','over'};
                transitions{end+1}=struct('scenario_id',scenario,'comparison',string([modes{m},'_to_max']), ...
                    'from_rank',u,'to_rank',v,'from_state',string(state{sign(u-target(1))+2}), ...
                    'to_state',string(state{sign(v-target(1))+2}),'N',n,'denominator',height(A)); %#ok<AGROW>
            end
        end
    end
end
S=struct2table([rows{:}]); P=struct2table([pairs{:}]); X=struct2table([transitions{:}]);
end
