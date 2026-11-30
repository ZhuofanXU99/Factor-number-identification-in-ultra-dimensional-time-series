function audit = Check_Joint_Results(cfg)
%CHECK_JOINT_RESULTS Formal completion gate; writes evidence only on success.
result=logercp.collect(cfg,false); audit=logercp.audit(result);
logercp.save_atomic(fullfile(cfg.outputDir,'completion_audit.mat'),audit);
fid=fopen(fullfile(cfg.outputDir,'completion_audit.json'),'w'); assert(fid>=0);
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\n',jsonencode(audit));
end
