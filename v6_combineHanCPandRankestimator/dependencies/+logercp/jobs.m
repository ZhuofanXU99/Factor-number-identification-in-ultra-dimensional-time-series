function jobs = jobs(c)
%JOBS Han original seed mapping; disjoint new UHD data seeds.
jobs=struct('id',{},'family',{},'setting',{},'rep',{},'seed',{},'T',{},'w',{});
if ismember('han',c.families)
    h=cpfm.config('paper'); base=cpfm.jobs(h);
    keep=[base.group]==2 & ismember([base.T],c.hanT) & ismember([base.w],c.hanW) & [base.rep]<=c.nRepHan;
    base=base(keep);
    for j=1:numel(base)
        b=base(j); id=sprintf('han_T%d_w%d_rep%04d',b.T,b.w,b.rep);
        jobs(end+1)=struct('id',id,'family','han','setting',sprintf('han_T%d_w%d',b.T,b.w), ...
            'rep',b.rep,'seed',b.seed,'T',b.T,'w',b.w); %#ok<AGROW>
    end
end
if ismember('uhd',c.families)
    for rep=1:c.nRepUHD
        jobs(end+1)=struct('id',sprintf('uhd_s%d_rep%04d',c.sizeId,rep), ...
            'family','uhd','setting',sprintf('P1_s%d',c.sizeId), ...
            'rep',rep,'seed',c.seedBase+700000000+rep,'T',c.TLogER,'w',NaN); %#ok<AGROW>
    end
end
assert(numel(unique({jobs.id}))==numel(jobs));
assert(numel(unique([jobs.seed]))==numel(jobs),'logercp:Seeds','Duplicate seeds.');
end
