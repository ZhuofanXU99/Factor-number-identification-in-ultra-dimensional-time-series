function out=pilot_prepare(c)
% Re-audit fixed selected sources; never download or manufacture full index.
cmd=sprintf('python3 "%s" --root "%s"',fullfile(c.projectRoot,'scripts','prepare_pilot720.py'),c.projectRoot);
[s,msg]=system(cmd);fprintf('%s',msg);assert(s==0,'era5pilot:Data','Pilot audit failed: %s',msg);
out=jsondecode(fileread(fullfile(c.pilotRoot,'data_audit.json')));
pc=struct('run_id',c.runId,'selection_rule','earliest audited continuous 744 hours, prefer UTC midnight in development period','training_start_utc','2024-01-01T00:00:00Z','origin_utc','2024-01-30T23:00:00Z','targets_utc',{{'2024-01-31T05:00:00Z','2024-01-31T23:00:00Z'}},'n',c.n,'T',c.T,'H',c.H,'d',c.d,'dims',c.dims,'pressure_hpa',c.pressure,'ar_order',1,'ridge',c.ridge,'h_cp',c.hCP,'hope_tolerance',c.hopeTol,'hope_max_iterations',c.hopeMaxIter,'hope_rcond_threshold',c.hopeRcond,'loger_options',c.logerOptions,'preprocessing',c.preprocessing,'seed',c.seed,'matlab',version,'threads',c.threads,'project_root',c.projectRoot,'complete_archive_audit_unchanged',true,'code_signature',era5exp.signature(c),'main_entry_sha256',era5exp.hash_file(fullfile(c.projectRoot,'Run_ERA5_Pilot720.m')));
era5exp.json_write(fullfile(c.pilotRoot,'pilot_config.json'),pc);
end
