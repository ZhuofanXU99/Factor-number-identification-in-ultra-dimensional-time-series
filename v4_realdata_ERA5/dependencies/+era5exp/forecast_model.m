function [pred,info]=forecast_model(D,model,p,c,q)
%FORECAST_MODEL Forecast one fitted representation at horizon q.
info=struct('status',model.status,'fallback',false); pred=[];
if strcmp(model.kind,'eof') && strcmp(model.status,'ok')
 [s,si]=era5exp.forecast_ar(model.scores,p,c.horizons,c.ridge);pred=reshape(model.U*s(:,q),c.dims)+D.mu;info.scoreInfo=si;return
end
if (strcmp(model.kind,'cpca')||strcmp(model.kind,'hope')) && strcmp(model.status,'ok') && isfield(model,'A') && ~isempty(model.A)
 try [s,si]=era5exp.extract_coefficients(D,model.A);[f,ai]=era5exp.forecast_ar(s,p,c.horizons,c.ridge);pred=reshape(cpfm.basis(model.A)*f(:,q),c.dims)+D.mu;info.scoreInfo=si;info.arInfo=ai;catch ME,info.status='failed';info.error=ME.message;end
elseif model.rank==0
 pred=D.mu;info.status='zero_rank';
end
if isempty(pred),pred=era5exp.fallback_persistence(D,c);info.fallback=true;end
end
