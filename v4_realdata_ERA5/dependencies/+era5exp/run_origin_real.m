function out=run_origin_real(c,cal,origin,n,p,phase)
%RUN_ORIGIN_REAL Fit once and score both target horizons without future leakage.
if nargin<6,phase='validation';end
idx=struct('origin',origin,'n',n);D=era5exp.stream_from_netcdf(c,idx);models=era5exp.fit_origin_models(D,c,cal);r=models.rank.r_s;rows=struct([]);
for q=c.horizons
 target=era5exp.read_target(c,origin+hours(q)); pers=era5exp.read_target(c,origin); day24=era5exp.read_target(c,origin-hours(24-q));
 pred=struct('PERSIST',pers,'DAY24',day24,'MEAN',D.mu); names={'PERSIST','DAY24','MEAN'};
 for j=1:numel(models.models)
  m=models.models(j);[pfield,mi]=era5exp.forecast_model(D,m,p,c,q);pred.(m.name)=pfield;names{end+1}=m.name; %#ok<AGROW>
 end
 for j=1:numel(names)
  nm=names{j};try,sc=score_forecast(pred.(nm),target,c.latitude);status='scored';fallback=false;catch ME,sc=struct('weighted_MSE',NaN,'weighted_MAE',NaN);status=['failed:' ME.identifier];fallback=true;end
  row=struct('phase',phase,'origin',origin,'target',origin+hours(q),'q',q,'n',n,'T',n-c.H,'d',c.d,'p',p,'method',nm,'raw_rank',r,'used_rank',r,'rank_status',models.rank.status,'pairing_status',models.rank.accepted,'preprocessing_id',c.preprocessing,'calibration_id',c.calibration,'cp_status','see_model','AR_status','see_model','fallback',fallback,'weighted_MSE',sc.weighted_MSE,'weighted_MAE',sc.weighted_MAE,'status',status);
  if isempty(rows),rows=row;else,rows(end+1)=row;end %#ok<AGROW>
 end
end
out=struct('origin',origin,'n',n,'p',p,'rank',models.rank,'rankDiag',models.rankDiag,'rows',rows);
end
