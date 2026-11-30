function out=run_origin(train,targets,c,origin,n,p,cT)
%RUN_ORIGIN Fit all primary representations for one origin in memory.
% train is [lat lon pressure n], targets is a 1x2 cell of future fields.
% The target values are accepted only by the scoring branch below; all fits
% use train exclusively. For production use, call read_window/read_target
% separately and persist returned rows before advancing the origin.
if nargin<6 || isempty(p), p=c.arOrders(1); end
if nargin<7 || isempty(cT), cT=1; end
[Y,mu,pre]=era5exp.preprocess_window(train); D=size(train); dims=D(1:3); rows=struct([]);
base=struct('origin',origin,'n',n,'T',n-c.H,'d',prod(dims),'p',p,'preprocessing_id',pre.id,'raw_rank',NaN,'used_rank',NaN,'rank_status','','pairing_status',false,'cp_status','','AR_status','','fallback',false,'status','');
% Baselines use only observations available at the origin.
preds=cell(1,2); for q=1:2, h=c.horizons(q); preds{q}=struct('PERSIST',train(:,:,:,end),'DAY24',train(:,:,:,max(1,end-24+h)),'MEAN',mu); end
[rank,rd]=era5exp.call_loger(Y,c,cT); rs=rank.r_s; base.raw_rank=rs; base.used_rank=rs; base.rank_status=rank.status; base.pairing_status=rank.accepted;
fits={}; labels={'LOGER_CPCA','LOGER_HOPE','FIXED4_CPCA','FIXED4_HOPE'}; ranks=[rs 4];
for ii=1:2
    rr=ranks(ii); [cp,cd]=era5exp.call_cpca(Y,rr,c); fits{end+1}=cp; if strcmp(cd.status,'ok'), [ho,hd]=era5exp.call_hope(Y,cp,c); fits{end+1}=ho; else, fits{end+1}=cp; end %#ok<AGROW>
end
for m=1:numel(labels)
    fit=fits{m}; if ~isfield(fit,'status') || ~strcmp(fit.status,'ok') || isempty(fit.A), continue; end
    [coef,ci]=era5exp.extract_coefficients(Y,fit.A); [fc,ar]=era5exp.forecast_ar(coef,p,c.horizons,c.ridge); for q=1:2, preds{q}.(labels{m})=mu+reshape(cpfm.basis(fit.A)*fc(:,c.horizons(q)),dims); end
end
% EOF with the selected rank uses the same coefficient forecasting rule.
if rs>0 && rs<=prod(dims), ef=era5exp.fit_eof(Y,rs); [fc,ar]=era5exp.forecast_ar(ef.scores,p,c.horizons,c.ridge); for q=1:2, preds{q}.EOF_LOGER=mu+reshape(ef.U*fc(:,c.horizons(q)),dims); end, end
for q=1:2
    names=fieldnames(preds{q}); for j=1:numel(names)
        name=names{j}; row=base; row.method=name; row.horizon=c.horizons(q); row.weighted_MSE=NaN; row.weighted_MAE=NaN; row.coverage=0; row.prediction=preds{q}.(name); row.status='forecast_only';
        if nargin>=2 && ~isempty(targets) && numel(targets)>=q && ~isempty(targets{q}), sc=score_forecast(row.prediction,targets{q},c.latitude); row.weighted_MSE=sc.weighted_MSE; row.weighted_MAE=sc.weighted_MAE; row.coverage=1; row.status='scored'; end
        if isempty(rows), rows=row; else, rows(end+1)=row; end %#ok<AGROW>
    end
end
out=struct('origin',origin,'rank',rank,'rankDiag',rd,'rows',rows,'predictions',{preds},'mean',mu);
end
