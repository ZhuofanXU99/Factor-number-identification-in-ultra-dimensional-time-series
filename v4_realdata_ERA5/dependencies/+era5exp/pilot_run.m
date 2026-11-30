function out=pilot_run(c)
% Persist forecasts and hashes BEFORE loading future target values.
s=load(fullfile(c.pilotRoot,'calibration_cache.mat'));assert(isfield(s,'signature'));cs=era5exp.pilot_signature(c,'calibration');assert(strcmp(s.signature.hash,cs.hash));cal=s.cal.windows;cal.preprocessing=c.preprocessing;
sig=era5exp.pilot_signature(c,'model');manifest=jsondecode(fileread(fullfile(c.pilotRoot,'pilot_data_manifest.json')));sig.data_hashes={manifest.blocks.output_sha256};sig.calibration_hash=cs.hash;
pp=fullfile(c.pilotRoot,'predictions.mat');
if isfile(pp)
 z=load(pp,'pred');pred=z.pred;assert(isequaln(pred.signature,sig),'era5pilot:Cache','Model or data signature changed; saved predictions cannot be reused.');fprintf('Reused saved pre-target predictions.\n');
else
 t=tic;D=era5exp.stream_from_netcdf(c,struct('origin',c.origin,'n',c.n));readSeconds=toc(t);D.mu=D.mu;assert(all(isfinite(D.Y(:))));
 rng(c.seed,'twister');fit=era5exp.pilot_fit(D,c,cal);P=cell(2,5);native=false(2,5);
 for qi=1:2
  q=c.horizons(qi);P{qi,1}=reshape(D.Y(:,end),c.dims)+D.mu;P{qi,2}=reshape(D.Y(:,end-24+q),c.dims)+D.mu;P{qi,3}=D.mu;native(qi,1:3)=true;
  for j=1:2
   native(qi,3+j)=fit.models(j).native_available;
   if native(qi,3+j),P{qi,3+j}=fit.models(j).native_predictions{qi};else,P{qi,3+j}=P{qi,1};end
  end
 end
 assert(isequal(P{2,1},P{2,2}));
 pred=struct('predictions',{P},'native_available',native,'names',{c.methodsPilot},'origin',c.origin,'horizons',c.horizons,'fit',fit,'mean',D.mu,'signature',sig,'created_utc',char(datetime('now','TimeZone','UTC')),'max_observation_time_used',char(c.origin),'read_preprocess_seconds',readSeconds);
 % Training-only residual diagnostic, sampled grid: no unobserved signal claim.
 rows=unique(round(linspace(1,D.d,400)));Y=D.Y(rows,:);
 diag=struct('sampled_spatial_rows',rows,'training_observed_anomaly_lag1',mean(rowcorr(Y(:,1:end-1),Y(:,2:end))),'training_observed_anomaly_lag24',mean(rowcorr(Y(:,1:end-24),Y(:,25:end))));
 for j=1:2
  if fit.models(j).native_available&&fit.rank.r_s>0
   V=cpfm.basis(fit.models(j).A);E=Y-V(rows,:)*fit.models(j).scores;
   diag.(sprintf('model%d_observed_fit_residual_lag1',j))=mean(rowcorr(E(:,1:end-1),E(:,2:end)));
   diag.(sprintf('model%d_observed_fit_residual_lag24',j))=mean(rowcorr(E(:,1:end-24),E(:,25:end)));
  end
 end
 era5exp.json_write(fullfile(c.pilotRoot,'training_diagnostics.json'),diag);
 save(pp,'pred','-v7.3');
 modelNames={'model_cpca.mat','model_hope.mat'};for j=1:2,model=fit.models(j);save(fullfile(c.pilotRoot,modelNames{j}),'model','-v7.3');end
 era5exp.json_write(fullfile(c.pilotRoot,'prediction_manifest.json'),struct('file',pp,'sha256',era5exp.hash_file(pp),'created_utc',pred.created_utc,'max_observation_time_used',pred.max_observation_time_used,'targets_read_for_scoring',false,'model_signature',sig,'baseline_q24_exact_equality',true));
 clear D Y V E
end
% Target arrays enter only this scoring phase.
truth=cell(1,2);rows=struct([]);layers=struct([]);fail=struct([]);rank=pred.fit.rank;
for qi=1:2
 q=c.horizons(qi);truth{qi}=era5exp.read_target(c,c.origin+hours(q));pers=score_forecast(pred.predictions{qi,1},truth{qi},c.latitude);
 for j=1:5
  z=score_forecast(pred.predictions{qi,j},truth{qi},c.latitude);isnative=pred.native_available(qi,j);status='SUCCESS';reason='';iterations=NaN;converged=NaN;fs=0;ps=0;
  if j>3,m=pred.fit.models(j-3);status=m.status;reason=m.failure_reason;iterations=m.iterations;converged=m.converged;fs=m.fit_seconds;ps=m.predict_seconds;end
  nr=NaN;na=NaN;ratio=NaN;if isnative,nr=sqrt(z.weighted_MSE);na=z.weighted_MAE;end;if pers.weighted_MSE>0,ratio=z.weighted_MSE/pers.weighted_MSE;end
  row=struct('run_id',c.runId,'origin_utc',utc(c.origin),'target_utc',utc(c.origin+hours(q)),'horizon',q,'method',c.methodsPilot{j},'n',c.n,'T',c.T,'H',c.H,'h_cp',c.hCP,'ar_order',c.arOrder,'rank_s',NaN,'rank_status','','h_stop',NaN,'c_T',cal.cCal,'calibration_hash',cs.hash,'status',status,'converged',converged,'iterations',iterations,'fallback_used',~isnative,'fallback_reason',reason,'native_rmse',nr,'native_mae',na,'pipeline_rmse',sqrt(z.weighted_MSE),'pipeline_mae',z.weighted_MAE,'pipeline_relative_mse',ratio,'fit_seconds',fs,'predict_seconds',ps,'max_observation_time_used',utc(c.origin));
  if j>3,row.rank_s=rank.r_s;row.rank_status=rank.status;row.h_stop=rank.stopLag;end
  rows=[rows,row];if ~isnative,fail=[fail,row];end %#ok<AGROW>
  for k=1:12
   ln=NaN;la=NaN;if isnative,ln=sqrt(z.layerMSE(k));la=z.layerMAE(k);end
   layers=[layers,struct('horizon',q,'method',c.methodsPilot{j},'pressure_hpa',c.pressure(k),'status',status,'fallback_used',~isnative,'native_rmse',ln,'native_mae',la,'pipeline_rmse',sqrt(z.layerMSE(k)),'pipeline_mae',z.layerMAE(k))]; %#ok<AGROW>
  end
 end
end
assert(numel(rows)==10);metrics=struct2table(rows);writetable(metrics,fullfile(c.pilotRoot,'metrics.csv'));writetable(struct2table(layers),fullfile(c.pilotRoot,'metrics_by_level.csv'));
if isempty(fail),failure=metrics([],:);else,failure=struct2table(fail);end;writetable(failure,fullfile(c.pilotRoot,'failure_ledger.csv'));
save(fullfile(c.pilotRoot,'targets_for_scoring.mat'),'truth','-v7.3');
path=rank.path;writetable(struct2table(rmfield(path,{'ratiosPlus','ratiosMinus'})),fullfile(c.pilotRoot,'rank_diagnostics.csv'));
era5exp.json_write(fullfile(c.pilotRoot,'rank_diagnostics.json'),struct('rank',rank,'spectra',pred.fit.rankDiag.spectra));
h=pred.fit.models(2);trace=table();if isfield(h.details,'change')
 n=numel(h.details.change);trace=table((1:n)',h.details.change,'VariableNames',{'iteration','projector_distance'});
 for k=1:3,trace.(sprintf('mode%d_rcond',k))=h.details.modeRcond(2:end,k);trace.(sprintf('mode%d_subspace_change',k))=h.details.subspaceChange(:,k);trace.(sprintf('mode%d_best_permutation_change',k))=h.details.permutationChange(:,k);end
else,trace=table(zeros(0,1),zeros(0,1),'VariableNames',{'iteration','projector_distance'});end
writetable(trace,fullfile(c.pilotRoot,'hope_trace.csv'));
status='COMPLETED';if any(~pred.native_available(:)),status='COMPLETED_WITH_DIAGNOSTICS';end
era5exp.pilot_status(c,status,sprintf('Exactly 10 records; rank %d, %s; cPCA %s; HOPE %s.',rank.r_s,rank.status,pred.fit.models(1).status,pred.fit.models(2).status));
out=struct('status',status,'rank_s',rank.r_s,'metrics',metrics);
end
function s=utc(t),t.Format='yyyy-MM-dd''T''HH:mm:ssXXX';s=char(t);end
function r=rowcorr(a,b),a=a-mean(a,2);b=b-mean(b,2);den=sqrt(sum(a.^2,2).*sum(b.^2,2));r=sum(a.*b,2)./den;r=r(isfinite(r));end
