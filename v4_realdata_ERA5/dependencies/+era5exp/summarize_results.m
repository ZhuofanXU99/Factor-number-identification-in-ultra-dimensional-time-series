function T=summarize_results(rows)
%SUMMARIZE_RESULTS Aggregate weighted losses without dropping failures.
if isempty(rows), T=table(); return; end
T=struct2table(rows,'AsArray',true); if ~ismember('method',T.Properties.VariableNames), return; end
methods=unique(string(T.method)); out=table('Size',[numel(methods) 6],'VariableTypes',{'string','double','double','double','double','double'},'VariableNames',{'method','N','coverage','MSE','MAE','skill_vs_persist'});
for i=1:numel(methods), hit=string(T.method)==methods(i); valid=hit & isfinite(T.weighted_MSE); base=valid & string(T.method)=="PERSIST"; out.method(i)=methods(i); out.N(i)=sum(hit); out.coverage(i)=sum(valid)/max(1,sum(hit)); out.MSE(i)=mean(T.weighted_MSE(valid),'omitnan'); out.MAE(i)=mean(T.weighted_MAE(valid),'omitnan'); out.skill_vs_persist(i)=NaN; if any(base), out.skill_vs_persist(i)=1-out.MSE(i)/mean(T.weighted_MSE(base),'omitnan'); end, end
end
