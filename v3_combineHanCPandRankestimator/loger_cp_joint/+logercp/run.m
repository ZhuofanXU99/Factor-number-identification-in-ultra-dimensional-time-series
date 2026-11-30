function result = run(c,jobIds)
%RUN Serial resumable work units. Stop on a hard failure; keep its evidence.
if nargin<2, jobIds=[]; end
logercp.validate(c); Setup_LogER_CP(c.deps.logerRoot,c.deps.hanRoot);
sig=logercp.signature(c); allJobs=logercp.jobs(c);
if isempty(jobIds), jobIds=1:numel(allJobs); end
validateattributes(jobIds,{'numeric'},{'vector','integer','>=',1,'<=',numel(allJobs)});
assert(numel(unique(jobIds))==numel(jobIds));
if ~exist(c.outputDir,'dir'), mkdir(c.outputDir); end
metaPath=fullfile(c.outputDir,'configuration.mat');
if exist(metaPath,'file')
    assert(c.resume,'logercp:Exists','Use a fresh outputDir.');
    s=load(metaPath,'bundle'); meta=s.bundle;
    assert(isequaln(meta.signature,sig),'logercp:Signature','Code/config changed; use a fresh outputDir.');
    assert(strcmp(meta.matlabVersion,version),'logercp:Environment','MATLAB version changed; use a fresh outputDir.');
else
    cal=[]; if ismember('uhd',c.families), cal=logercp.calibration(c); end
    meta=struct('signature',sig,'cfg',c,'matlabVersion',version,'computer',computer, ...
        'threads',maxNumCompThreads,'created',datestr(now,30),'runToken',sprintf('%.12f',now),'calibration',cal);
    logercp.save_atomic(metaPath,meta);
end
folder=fullfile(c.outputDir,'jobs'); if ~exist(folder,'dir'), mkdir(folder); end
old=rng; restore=onCleanup(@()rng(old)); %#ok<NASGU>
for i=jobIds
    job=allJobs(i); path=fullfile(folder,[job.id,'.mat']);
    if exist(path,'file')
        s=load(path,'bundle');
        assert(strcmp(s.bundle.runToken,meta.runToken) && isequaln(s.bundle.job,job));
        if any(strcmp({s.bundle.rows.status},'failed'))
            warning('logercp:FailedJob','Existing failed job %s requires diagnosis and a new corrected run.',job.id);
            break;
        end
        if c.verbose, fprintf('Resume: %s already saved\n',job.id); end
        continue;
    end
    if c.verbose, fprintf('Job %d/%d: %s\n',i,numel(allJobs),job.id); end
    timer=tic;
    if strcmp(job.family,'han'), output=logercp.trial_han(c,job);
    else, output=logercp.trial_uhd(c,job,meta.calibration); end
    output.job=job; output.runToken=meta.runToken;
    output.seconds=toc(timer); output.threads=maxNumCompThreads; output.matlabVersion=version; output.completedAt=datestr(now,30);
    logercp.save_atomic(path,output);
    failed=any(strcmp({output.rows.status},'failed'));
    if ~failed && ~c.retainData && ~isempty(output.datasetFolder)
        d=load(fullfile(output.datasetFolder,'dataset.mat'),'bundle');
        d.bundle.folder=output.datasetFolder; logercp.cleanup_dataset(d.bundle);
    end
    if failed
        warning('logercp:FailedJob','Saved failed job %s. Stopping; inspect its errors before continuing.',job.id);
        break;
    end
end
result=logercp.collect(c,c.makePlots);
end
