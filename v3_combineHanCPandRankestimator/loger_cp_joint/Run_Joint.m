function result = Run_Joint(cfg,jobIds)
%RUN_JOINT Run all jobs, or a fixed subset of globally indexed jobs.
if nargin<2, jobIds=[]; end
result=logercp.run(cfg,jobIds);
end
