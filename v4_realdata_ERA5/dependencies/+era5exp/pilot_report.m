function out=pilot_report(c)
s=load(fullfile(c.pilotRoot,'predictions.mat'),'pred');p=s.pred;t=load(fullfile(c.pilotRoot,'targets_for_scoring.mat'),'truth');
% Small plotting export only; fitting and scoring remain MATLAB.
levels=[500 250 100];ix=arrayfun(@(v)find(c.pressure==v),levels);maps=zeros(161,321,3,6,2);
for qi=1:2
 maps(:,:,:,1,qi)=double(t.truth{qi}(:,:,ix));
 for j=1:5,maps(:,:,:,j+1,qi)=p.predictions{qi,j}(:,:,ix);end
end
latitude=c.latitude;longitude=c.longitude;pressure=c.pressure;names=c.methodsPilot;horizons=c.horizons;
A_cpca=p.fit.models(1).A;A_hope=p.fit.models(2).A;coef_cpca=p.fit.models(1).scores;coef_hope=p.fit.models(2).scores;models=rmfield(p.fit.models,{'native_predictions','scores','A','initialA','future_coefficients'});rank=p.fit.rank;
save(fullfile(c.pilotRoot,'plot_data.mat'),'maps','latitude','longitude','pressure','levels','names','horizons','A_cpca','A_hope','coef_cpca','coef_hope','-v7');
era5exp.json_write(fullfile(c.pilotRoot,'model_summary.json'),struct('rank',rank,'models',models,'read_preprocess_seconds',p.read_preprocess_seconds,'rank_seconds',p.fit.rank_seconds,'fit_total_seconds',p.fit.fit_total_seconds,'created_utc',p.created_utc));
cmd=sprintf('python3 "%s" --root "%s"',fullfile(c.projectRoot,'scripts','report_pilot720.py'),c.pilotRoot);[status,msg]=system(cmd);fprintf('%s',msg);assert(status==0,'era5pilot:Report','Report failed: %s',msg);
out=struct('status',fileread(fullfile(c.pilotRoot,'RUN_STATUS.txt')),'report',fullfile(c.pilotRoot,'PILOT720_REPORT_ZH.md'));
end
