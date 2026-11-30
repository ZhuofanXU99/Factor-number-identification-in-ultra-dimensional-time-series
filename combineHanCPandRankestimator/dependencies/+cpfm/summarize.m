function summary = summarize(state,outDir)
%SUMMARIZE Valid denominators and failures accompany every reported statistic.
R=state.records; keys=unique([[R.group]',[R.delta]',[R.T]',[R.w]'],'rows');
summary=struct([]);
for j=1:size(keys,1)
    z=keys(j,:); use=[R.group]==z(1) & abs([R.delta]-z(2))<1e-12 & [R.T]==z(3) & [R.w]==z(4);
    Q=R(use); ok=strcmp({Q.status},'ok'); V=Q(ok);
    s=struct('group',z(1),'delta',z(2),'T',z(3),'w',z(4),'attempted',numel(Q), ...
        'valid',sum(ok),'failed',sum(~ok),'nonconverged',0,'medianCPCA',NaN, ...
        'medianHOPE',NaN,'medianLogCPCA',NaN,'medianLogHOPE',NaN,'hopeBeatsCPCA',NaN);
    if ~isempty(V)
        s.nonconverged=sum(~[V.converged]);
        s.medianCPCA=median([V.cpca]); s.medianHOPE=median([V.hope]);
        s.medianLogCPCA=median(log(max(realmin,[V.cpca])));
        s.medianLogHOPE=median(log(max(realmin,[V.hope])));
        s.hopeBeatsCPCA=mean([V.hope]<[V.cpca]);
    end
    if isempty(summary), summary=s; else, summary(j)=s; end
end
writetable(struct2table(summary),fullfile(outDir,'summary.csv'));
end
