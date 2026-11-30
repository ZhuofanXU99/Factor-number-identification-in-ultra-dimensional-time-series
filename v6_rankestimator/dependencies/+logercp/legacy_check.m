function audit = legacy_check(rows,c)
%LEGACY_CHECK Compare new Han loading errors to the supplied native CSV by seed.
audit=struct('available',false,'matchedRows',0,'maxDifference',NaN,'withinTolerance',false);
if isempty(rows), return; end
path=fullfile(c.deps.hanRoot,'results','paper','trials.csv');
if ~exist(path,'file'), return; end
old=readtable(path); differences=[]; x=rows(strcmp({rows.family},'han'));
for i=1:numel(x)
    ix=find(old.group==2 & old.seed==x(i).seed);
    assert(numel(ix)==1,'logercp:Legacy','Ambiguous/missing original Han seed.');
    if strcmp(x(i).algorithm,'cpca'), target=old.cpca(ix); else, target=old.hope(ix); end
    if isfinite(x(i).angleMatched), differences(end+1)=abs(x(i).angleMatched-target); end %#ok<AGROW>
end
audit.available=true; audit.matchedRows=numel(differences);
if ~isempty(differences)
    audit.maxDifference=max(differences); audit.withinTolerance=audit.maxDifference<1e-6;
end
end
