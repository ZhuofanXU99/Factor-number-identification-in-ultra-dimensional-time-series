function rows = Run_RankPlugin(rankFcn,preset,overrides)
%RUN_RANKPLUGIN Paired oracle-rank versus supplied estimator, without truth leakage.
% rankFcn(X,context) must return a scalar integer; it may use a captured config.
% This entry needs the user's actual estimator; no surrogate is silently supplied.
assert(isa(rankFcn,'function_handle'),'cpfm:RankPlugin','Supply your actual rank function.');
if nargin<2, preset='smoke'; end
if nargin<3, overrides=struct; end
root=fileparts(mfilename('fullpath')); addpath(root); c=cpfm.config(preset,overrides);
c.options.recoverSignal=true;
% Rank plugins may depend on external code: this experiment intentionally does not resume.
folder=fullfile(c.outDir,'rank_plugin'); assert(~exist(folder,'dir'),'cpfm:Exists','Choose a fresh outDir.');
mkdir(folder); list=cpfm.jobs(c); rows=struct([]);
meta=struct('config',c,'rankFunction',functions(rankFcn),'source',cpfm.source_snapshot, ...
    'version',version,'created',datestr(now,30)); save(fullfile(folder,'metadata.mat'),'meta');
for j=1:numel(list)
    job=list(j); s=struct('dims',c.dims,'r',c.r,'T',job.T,'w',job.w,'delta',job.delta, ...
        'phi',c.phi,'psi',c.psi,'arStart',c.arStart,'burnIn',c.burnIn);
    [X,tr]=cpfm.simulate(s,job.seed);
    row=job; row.rhat=NaN; row.rankCorrect=NaN; row.oracleSignalRel=NaN;
    row.pluginSignalRel=NaN; row.oracleLoading=NaN; row.pluginLoading=NaN;
    row.oracleConverged=NaN; row.pluginConverged=NaN;
    row.oracleStatus='pending'; row.pluginStatus='pending'; row.oracleMessage=''; row.pluginMessage='';
    try
        a=cpfm.fit(X,c.r,c.options); row.oracleStatus='ok';
        row.oracleSignalRel=norm(a.signal(:)-tr.signal(:))/norm(tr.signal(:));
        row.oracleLoading=cpfm.loading_error(a.A,tr.A); row.oracleConverged=double(a.converged);
    catch ME, row.oracleStatus='failed'; row.oracleMessage=ME.message; end
    try
        ctx=struct('dims',c.dims,'T',job.T,'h',c.options.h,'vecOrder','MATLAB-column-major');
        saved=rng; cleanup=onCleanup(@()rng(saved)); rng(job.seed+500000,'twister');
        row.rhat=rankFcn(X,ctx); clear cleanup;
        validateattributes(row.rhat,{'numeric'},{'scalar','finite','integer','nonnegative','<=',min(c.dims)});
        row.rankCorrect=double(row.rhat==c.r); b=cpfm.fit(X,row.rhat,c.options);
        row.pluginStatus='ok'; row.pluginSignalRel=norm(b.signal(:)-tr.signal(:))/norm(tr.signal(:));
        row.pluginLoading=cpfm.loading_error(b.A,tr.A); row.pluginConverged=double(b.converged);
    catch ME
        if exist('cleanup','var'), clear cleanup; end
        row.pluginStatus='failed'; row.pluginMessage=ME.message;
        if ~isnumeric(row.rhat) || ~isscalar(row.rhat), row.rhat=NaN; end
    end
    if isempty(rows), rows=row; else, rows(j)=row; end
    if mod(j,c.checkpointEvery)==0 || j==numel(list)
        save(fullfile(folder,'rank_results.mat'),'rows','meta');
        writetable(struct2table(rows),fullfile(folder,'rank_trials.csv'));
        fprintf('Rank plugin: %d/%d\n',j,numel(list));
    end
end
end
