function [summary,draws]=summarize_comparison(suite,allowPartial)
%SUMMARIZE_COMPARISON Percentages and timing summaries for the chosen suite.
% Pass true as the second argument for a progress report from finished jobs.
if nargin<2, allowPartial=false; end
suite=validatestring(suite,{'ultra','extreme','high'});
D=comparison_design(suite);
folder=fullfile(fileparts(mfilename('fullpath')),'results',suite);
parts={}; stats={};
for id=1:height(D)
    d=D(id,:);
    groups=d.group;
    if strcmp(suite,'extreme'), groups=[5 6]; end
    files=dir(fullfile(folder,sprintf('c%02d_b*.mat',id)));
    if ~allowPartial && numel(files)~=d.reps
        error('Cell %d has %d of %d jobs. Resume it or pass true for partial summaries.', ...
            id,numel(files),d.reps)
    end
    if isempty(files), continue; end
    data=cell(numel(files),1);
    for k=1:numel(files)
        x=load(fullfile(folder,files(k).name),'rows'); r=x.rows;
        assert(isequaln(r.group',groups) && all(r.id==id) && all(r.n==d.n))
        assert(all(r.rep==r.rep(1)) && ismember(r.rep(1),1:d.reps))
        assert(strcmp(files(k).name,sprintf('c%02d_b%03d.mat',id,r.rep(1))))
        assert(all(isfinite(r.er3)) && all(isnan(r.logER)==(strlength(r.failure)>0)))
        data{k}=r;
    end
    block=vertcat(data{:});
    parts{end+1}=block;
    for g=groups
        rows=block(ismember(block.group,g) | (isnan(block.group) & isnan(g)),:);
        assert(height(rows)==numel(unique(rows.rep)))
        s=d; s.group=g; s.completed=height(rows);
        s.strongRank=3-(s.caseId==2); s.rank=3;
        s.erCorrect=100*mean(rows.er3==s.strongRank);
        s.logCorrect=100*mean(rows.logER==s.rank);
        s.logFailure=100*mean(isnan(rows.logER));
        for value=1:3
            s.(sprintf('er%dPct',value))=100*mean(rows.er3==value);
            s.(sprintf('log%dPct',value))=100*mean(rows.logER==value);
        end
        s.erAbove3=100*mean(rows.er3>3);
        s.logAbove3=100*mean(rows.logER>3);
        s.erPairedCorrect=sum(rows.erStatus=="accepted" & rows.er3==s.strongRank);
        if strcmp(suite,'high')
            s.erSeconds=median(rows.erSeconds);
        else
            s.erSeconds=max(rows.erSeconds);
        end
        s.logSeconds=median(rows.logSeconds,'omitnan');
        s.jointSeconds=median(rows.jointSeconds);
        stats{end+1}=s;
    end
end
assert(~isempty(stats),'No completed jobs were found.')
summary=vertcat(stats{:}); draws=vertcat(parts{:});
prefix='';
if allowPartial, prefix='partial_'; end
writetable(summary,fullfile(folder,[prefix 'summary.csv']));
writetable(draws,fullfile(folder,[prefix 'draws.csv']));
end
