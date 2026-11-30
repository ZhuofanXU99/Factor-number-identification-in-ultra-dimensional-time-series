function state = run_figures(c)
%RUN_FIGURES Resume only identical config and exact source; retain failed trials.
if ~exist(c.outDir,'dir'), mkdir(c.outDir); end
path=fullfile(c.outDir,'checkpoint.mat'); list=cpfm.jobs(c);
provenance=cpfm.source_snapshot; key=c; key=rmfield(key,{'resume','outDir'});
if exist(path,'file') && c.resume
    z=load(path,'state'); state=z.state;
    assert(isequaln(state.key,key) && isequaln(state.source,provenance), ...
        'cpfm:CheckpointMismatch','Config/source changed. Choose a new outDir.');
else
    assert(~exist(path,'file'),'cpfm:Exists','Output exists. Choose a new outDir.');
    state=struct('key',key,'source',provenance,'config',c,'records',struct([]), ...
        'done',false(1,numel(list)),'matlabVersion',version,'created',datestr(now,30));
end
for j=1:numel(list)
    if state.done(j), continue; end
    row=cpfm.trial(list(j),c);
    if isempty(state.records), state.records=row; else, state.records(j)=row; end
    state.done(j)=true;
    if mod(j,c.checkpointEvery)==0 || j==numel(list)
        cpfm.atomic_save(path,state);
        fprintf('%s: %d/%d trials; failures=%d\n',c.preset,j,numel(list), ...
            sum(strcmp({state.records.status},'failed')));
    end
end
writetable(struct2table(state.records),fullfile(c.outDir,'trials.csv'));
cpfm.summarize(state,c.outDir); cpfm.plot_figures(state,c.outDir);
end
