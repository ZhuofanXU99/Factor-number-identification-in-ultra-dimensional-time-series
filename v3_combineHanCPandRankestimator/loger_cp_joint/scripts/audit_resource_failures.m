% Check failure markers without altering production sources/configuration.
root=fileparts(fileparts(mfilename('fullpath')));addpath(root);deps=Setup_LogER_CP();
tmp=tempname;mkdir(tmp);cleanup=onCleanup(@()rmdir(tmp,'s'));
c=logercp.config('smoke',deps); c.families={'uhd'};c.outputDir=tmp; jobs=logercp.jobs(c);job=jobs(1);
folder=fullfile(tmp,'data',job.id);mkdir(folder);mkdir(fullfile(folder,'block_00001.bin.tmp'));
caught=false;try, logercp.make_dataset(c,job);catch ME, caught=strcmp(ME.identifier,'logercp:Disk');end
assert(caught && ~exist(fullfile(folder,'dataset.mat'),'file'));fprintf('PASS blocked block write leaves no complete dataset marker.\n');
c.contractionBackend='cached';c.memoryMiB=.01;caught=false;
try, logercp.validate(c);catch ME,caught=strcmp(ME.identifier,'logercp:Memory');end
assert(caught);fprintf('PASS resource refusal before generation.\n');
run(fullfile(root,'scripts','baseline_source_unchanged.m'));
