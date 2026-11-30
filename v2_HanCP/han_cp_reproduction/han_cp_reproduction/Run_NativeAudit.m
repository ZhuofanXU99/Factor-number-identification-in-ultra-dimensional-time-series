function report = Run_NativeAudit(outDir)
%RUN_NATIVEAUDIT Native numerical, workflow, failure-accounting and resume gates.
root=fileparts(mfilename('fullpath')); addpath(root);
if nargin<1, outDir=fullfile(root,'validation','matlab_final'); end
assert(~exist(outDir,'dir'),'cpfm:Exists','Use a fresh audit directory.');
mkdir(outDir); diary(fullfile(outDir,'audit.log')); cleanup=onCleanup(@()diary('off'));
disp(version); ver;
report=struct('version',version,'computer',computer,'threads',maxNumCompThreads, ...
    'created',datestr(now,30),'passed',false);
files=[dir(fullfile(root,'*.m'));dir(fullfile(root,'+cpfm','*.m'))];
analysis=cell(numel(files),1);
for k=1:numel(files)
    name=fullfile(files(k).folder,files(k).name); messages=checkcode(name,'-id');
    analysis{k}=struct('file',name(numel(root)+2:end),'messages',messages);
    for j=1:numel(messages)
        fprintf('%s:%d [%s] %s\n',analysis{k}.file,messages(j).line,messages(j).id,messages(j).message);
    end
end
report.codeAnalysis=analysis; report.selfTests=Run_SelfTests;
cfg=cpfm.config('smoke',struct('outDir',fullfile(outDir,'smoke')));
first=cpfm.run_figures(cfg); resumed=cpfm.run_figures(cfg);
assert(isequaln(first.records,resumed.records) && all(first.done));
assert(all(strcmp({first.records.status},'ok')) && all([first.records.converged]));
path=fullfile(cfg.outDir,'checkpoint.mat');
% Simulate interruption: retain only completed prefix, then deterministically resume.
partial=first; partial.records=first.records(1:10); partial.done(11:end)=false;
cpfm.atomic_save(path,partial); resumed=cpfm.run_figures(cfg);
assert(isequaln(rmfield(first.records,'seconds'),rmfield(resumed.records,'seconds')));
bad=cfg; bad.psi=0.1; assert_error(@()cpfm.run_figures(bad),'cpfm:CheckpointMismatch');
bad=cfg; bad.resume=false; assert_error(@()cpfm.run_figures(bad),'cpfm:Exists');
changed=resumed; changed.source(1).text=[changed.source(1).text,'% audit mismatch'];
cpfm.atomic_save(path,changed);
assert_error(@()cpfm.run_figures(cfg),'cpfm:CheckpointMismatch');
cpfm.atomic_save(path,resumed);
% Failed computations remain in all attempted denominators.
failure=cpfm.config('smoke',struct('outDir',fullfile(outDir,'failures'), ...
    'dims',[3 3],'r',4,'phi',[.8 .7 .6 .5]));
failed=cpfm.run_figures(failure); tab=readtable(fullfile(failure.outDir,'summary.csv'));
assert(all(failed.done) && all(strcmp({failed.records.status},'failed')));
assert(sum(tab.attempted)==14 && sum(tab.failed)==14 && sum(tab.valid)==0);
% Exercise interface and zero-rank accounting only; this is not a rank estimator.
tiny=struct('dims',[5 6],'deltaGrid',0,'TGrid',40,'wGrid',6, ...
    'T1',40,'replications',1,'outDir',fullfile(outDir,'zero_rank_interface'));
rows=Run_RankPlugin(@(X,context) 0,'smoke',tiny);
assert(all(strcmp({rows.pluginStatus},'ok')) && all([rows.rhat]==0));
assert(all(abs([rows.pluginSignalRel]-1)<1e-12) && all(isnan([rows.pluginLoading])));
report.workflow=struct('smokeDatasets',14,'resumeExact',true,'partialResumeExact',true, ...
    'configGuard',true,'sourceGuard',true,'overwriteGuard',true, ...
    'failedDatasetsRetained',14,'zeroRankInterface',true);
report.passed=true;
save(fullfile(outDir,'audit.mat'),'report');
fid=fopen(fullfile(outDir,'audit.json'),'w'); closer=onCleanup(@()fclose(fid));
fprintf(fid,'%s',jsonencode(report,'PrettyPrint',true));
fprintf('Native audit PASSED.\n');
end

function assert_error(f,identifier)
try
    f();
catch ME
    assert(strcmp(ME.identifier,identifier),'Unexpected error: %s',ME.message);
    return;
end
error('cpfm:Test','Expected error %s was not raised.',identifier);
end
