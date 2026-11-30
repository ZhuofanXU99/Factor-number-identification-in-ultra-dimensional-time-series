function [summary,paired] = summarize(rows)
%SUMMARIZE Means of raw losses; separate log summaries and all failure counts.
summary=struct([]); paired=struct([]);
if isempty(rows), return; end
keys=arrayfun(@(x)[x.setting,'|',x.policy,'|',x.algorithm],rows,'UniformOutput',false);
groups=unique(keys,'stable'); metrics={'angle','signalHS','signalHSRel','covHS','covHSRel','lagHS'};
for i=1:numel(groups)
    x=rows(strcmp(keys,groups{i}));
    s=struct('family',x(1).family,'setting',x(1).setting,'T',x(1).T,'w',x(1).w, ...
        'policy',x(1).policy,'algorithm',x(1).algorithm,'N',numel(x), ...
        'failedN',sum(strcmp({x.status},'failed')),'nonconvergedN',sum(strcmp({x.status},'nonconverged')));
    for j=1:numel(metrics)
        name=metrics{j}; z=[x.(name)]; z=z(isfinite(z));
        s.([name,'N'])=numel(z); s.([name,'Mean'])=NaN; s.([name,'MCSE'])=NaN;
        if ~isempty(z)
            s.([name,'Mean'])=mean(z);
            if numel(z)>1, s.([name,'MCSE'])=std(z)/sqrt(numel(z)); end
        end
    end
    if isempty(summary), summary=s; else, summary(end+1)=s; end %#ok<AGROW>
end
uhd=rows(strcmp({rows.family},'uhd')); ids=unique({uhd.jobId},'stable');
for j=1:numel(ids)
    for alg={'cpca','hope'}
        x=uhd(strcmp({uhd.jobId},ids{j}) & strcmp({uhd.algorithm},alg{1}));
        oracle=x(strcmp({x.policy},'oracle'));
        for policy={'loger_cal','loger_infl'}
            p=x(strcmp({x.policy},policy{1}));
            if isempty(oracle) || isempty(p), continue; end
            s=struct('jobId',ids{j},'rep',p.rep,'algorithm',alg{1},'policy',policy{1}, ...
                'rank',p.fitRank,'rankCorrect',p.rankCorrect, ...
                'bothFinite',double(isfinite(oracle.signalHS)&&isfinite(p.signalHS)), ...
                'signalHSPluginMinusOracle',p.signalHS-oracle.signalHS, ...
                'covHSPluginMinusOracle',p.covHS-oracle.covHS,'anglePluginMinusOracle',p.angle-oracle.angle);
            if isempty(paired), paired=s; else, paired(end+1)=s; end %#ok<AGROW>
        end
    end
end
end
