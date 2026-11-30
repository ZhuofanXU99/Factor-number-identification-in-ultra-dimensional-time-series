function result = Collect_Joint(cfg)
%COLLECT_JOINT Merge completed per-job outputs, export tables and figures.
result=logercp.collect(cfg,true);
end
