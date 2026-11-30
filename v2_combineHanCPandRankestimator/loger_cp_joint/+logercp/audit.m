function audit = audit(result)
%AUDIT Exact counts, joint-fit aliases, valid losses, original Han parity.
c=result.cfg; jobs=logercp.jobs(c); rows=result.rows; rr=result.rankRecords;
assert(result.completedJobs==numel(jobs),'logercp:Incomplete','Missing jobs remain.');
assert(~isempty(rows) && ~any(strcmp({rows.status},'failed')),'logercp:Failures','Failed rows remain.');
nh=sum(strcmp({jobs.family},'han')); nu=sum(strcmp({jobs.family},'uhd'));
expected=2*nh+2*(numel(c.rankGrid)+3)*nu;
assert(numel(rows)==expected && numel(rr)==2*nu,'logercp:Counts','Wrong output row counts.');
keys=arrayfun(@(x)[x.jobId,'|',x.policy,'|',x.algorithm],rows,'UniformOutput',false);
assert(numel(unique(keys))==numel(keys),'logercp:Duplicate','Duplicate output keys.');
fields={'angle','signalHS','signalHSRel','covHS','covHSRel','lagHS'};
for f=fields
    v=[rows.(f{1})]; assert(all(isfinite(v) & v>=0),'logercp:Loss','Missing/invalid loss.');
end
for j=1:numel(jobs)
    x=rows(strcmp({rows.jobId},jobs(j).id));
    assert(all([x.seed]==jobs(j).seed));
    if strcmp(jobs(j).family,'han'), assert(numel(x)==2); continue; end
    assert(numel(x)==2*(numel(c.rankGrid)+3));
    r=rr(strcmp({rr.jobId},jobs(j).id));
    assert(numel(r)==2 && numel(unique({r.variant}))==2);
    for z=r
        a=x(strcmp({x.policy},['loger_',z.variant]));
        assert(numel(a)==2 && all([a.fitRank]==z.rs));
        assert(z.correct==double(z.rs==numel(c.a)));
    end
    for alg={'cpca','hope'}
        y=x(strcmp({x.algorithm},alg{1}));
        for rank=unique([y.fitRank])
            same=y([y.fitRank]==rank);
            for f=[fields,{'iterations','fitSeconds'}]
                value=[same.(f{1})]; assert(all(arrayfun(@(v)isequaln(v,value(1)),value)), ...
                    'logercp:Pairing','Equal-rank policies were not evaluated from the same cached fit.');
            end
        end
    end
end
if nh>0
    assert(result.legacyCheck.available && result.legacyCheck.matchedRows==2*nh && result.legacyCheck.withinTolerance, ...
        'logercp:Legacy','Original Han angle parity has not been established.');
end
nonconverged=sum(strcmp({rows.status},'nonconverged'));
audit=struct('executionComplete',true,'hanDatasets',nh,'uhdDatasets',nu, ...
    'metricRows',numel(rows),'rankRows',numel(rr),'nonconvergedRows',nonconverged, ...
    'allFitsConverged',nonconverged==0,'sameRankCacheVerified',true, ...
    'legacyCheck',result.legacyCheck,'matlabVersion',version,'date',datestr(now,30));
end
