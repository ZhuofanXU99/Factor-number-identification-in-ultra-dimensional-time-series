function tab = make_origins(c,phase)
%MAKE_ORIGINS Generate one 23:00 UTC origin per target day.
phase=validatestring(phase,{'validation','test'});
if strcmp(phase,'validation'), first=c.validationStart; last=c.validationEnd; else, first=c.testStart; last=c.testEnd; end
days=(dateshift(first,'start','day'):caldays(1):dateshift(last,'start','day'))'; origin=days-hours(1); target6=origin+hours(6); target24=origin+hours(24);
tab=table(days,origin,target6,target24,'VariableNames',{'target_day','origin','target_6h','target_24h'});
end
