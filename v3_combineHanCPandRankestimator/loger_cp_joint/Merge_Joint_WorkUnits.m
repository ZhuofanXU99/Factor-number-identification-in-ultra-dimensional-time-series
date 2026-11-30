function result = Merge_Joint_WorkUnits(c)
%MERGE_JOINT_WORKUNITS Validate provenance before importing isolated work units.
% Run after workers finish. No concurrent writer may use the destination.
units=dir(fullfile(c.outputDir,'work_units','unit_*')); assert(~isempty(units));
sig=logercp.signature(c); main=fullfile(c.outputDir,'configuration.mat');
if exist(main,'file'), s=load(main,'bundle'); meta=s.bundle;
else
    s=load(fullfile(units(1).folder,units(1).name,'configuration.mat'),'bundle'); meta=s.bundle;
    meta.cfg=c; meta.runToken=sprintf('merge_%.12f',now); meta.created=datestr(now,30);
    logercp.save_atomic(main,meta);
end
assert(isequaln(meta.signature,sig) && strcmp(meta.matlabVersion,version),'logercp:Signature','Destination differs.');
folder=fullfile(c.outputDir,'jobs'); if ~exist(folder,'dir'), mkdir(folder); end
expected=logercp.jobs(c);
for u=1:numel(units)
    source=fullfile(units(u).folder,units(u).name);
    s=load(fullfile(source,'configuration.mat'),'bundle'); m=s.bundle;
    assert(isequaln(m.signature,sig) && strcmp(m.matlabVersion,meta.matlabVersion),'logercp:Signature','Work unit differs.');
    assert(isequaln(cal_identity(m.calibration),cal_identity(meta.calibration)),'logercp:Calibration','Work units must share the calibration.');
    files=dir(fullfile(source,'jobs','*.mat'));
    for j=1:numel(files)
        s=load(fullfile(files(j).folder,files(j).name),'bundle'); b=s.bundle;
        ix=find(strcmp({expected.id},b.job.id));
        assert(isscalar(ix) && isequaln(b.job,expected(ix)) && strcmp(b.runToken,m.runToken));
        target=fullfile(folder,files(j).name);
        if exist(target,'file')
            old=load(target,'bundle');
            assert(isfield(old.bundle,'importedFrom') && strcmp(old.bundle.importedFrom,source) && ...
                isequaln(old.bundle.rows,b.rows),'logercp:Duplicate','Duplicate or altered work unit.');
            continue;
        end
        b.originalRunToken=b.runToken; b.runToken=meta.runToken; b.importedFrom=source;
        logercp.save_atomic(target,b);
    end
end
result=logercp.collect(c,c.makePlots);
end

function a=cal_identity(a)
if isstruct(a) && isfield(a,'totalSeconds'), a=rmfield(a,'totalSeconds'); end
end
