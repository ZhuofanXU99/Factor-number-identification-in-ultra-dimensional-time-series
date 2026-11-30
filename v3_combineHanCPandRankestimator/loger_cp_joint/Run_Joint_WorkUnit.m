function result = Run_Joint_WorkUnit(profile,unit,nUnits,firstJob)
%RUN_JOINT_WORKUNIT Disjoint jobs with original global IDs/seeds, isolated output.
% Example: pilot Run_Joint(c,1:2), then units 1:3 with firstJob=3.
if nargin<4, firstJob=1; end
validateattributes(unit,{'numeric'},{'scalar','integer','positive','<=',nUnits});
validateattributes(nUnits,{'numeric'},{'scalar','integer','positive'});
deps=Setup_LogER_CP(); c=logercp.config(profile,deps);
allJobs=logercp.jobs(c); ids=firstJob+unit-1:nUnits:numel(allJobs);
assert(~isempty(ids));
c.outputDir=fullfile(c.outputDir,'work_units',sprintf('unit_%03d',unit));
c.makePlots=false;
result=Run_Joint(c,ids);
end
