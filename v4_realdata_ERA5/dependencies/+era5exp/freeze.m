function out=freeze(c)
%FREEZE Choose n,p from validation only and bind hashes/configuration.
p=fullfile(c.resultsRoot,'validation','origin_metrics.csv');out=struct('stage','freeze','status','BLOCKED','reason','');
if ~isfile(p),out.reason='validation origin_metrics.csv absent';else
 T=readtable(p);assert(all(ismember({'method','n','p','weighted_MSE'},T.Properties.VariableNames)));cand=unique(T(:,{'n','p'}));score=nan(height(cand),1);for i=1:height(cand),h=T.n==cand.n(i)&T.p==cand.p(i)&ismember(string(T.method),["LOGER_CPCA","LOGER_HOPE"]);score(i)=mean(T.weighted_MSE(h),'omitnan');end;[~,j]=min(score);out.status='READY';out.nStar=cand.n(j);out.pStar=cand.p(j);out.selection='validation-only mean MSE among LOGER_CPCA/HOPE';end
out.created_utc=char(datetime('now','TimeZone','UTC'));out.config=rmfield(c,'stage');if strcmp(out.status,'READY'),out.signature=era5exp.signature(c);end;era5exp.json_write(fullfile(c.resultsRoot,'frozen_config.json'),out);
end
