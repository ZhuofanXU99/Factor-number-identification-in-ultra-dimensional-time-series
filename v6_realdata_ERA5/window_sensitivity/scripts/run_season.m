function run_season(season)
[root,~,p]=ws_setup();cases=p.cases(strcmp({p.cases.season},season));
for s=cases'
 if ~isfile(fullfile(root,'cache',s.case_id,'metadata.json')),fprintf('MISSING_DATA %s\n',s.case_id);continue;end
 if strcmp(s.window,'original'),continue;end
 for T=unique([s.train_n-24,s.final_n-24]),ws_calibrate(T);end
 ws_fit(s.case_id);
end
end
