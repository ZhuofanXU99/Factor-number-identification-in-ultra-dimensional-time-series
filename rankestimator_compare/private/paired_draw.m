function [rows,info]=paired_draw(root,suite,d,b,edge)
% Both estimators see exactly the same observations within a job.
row=table2struct(d); row.rep=b; row.xi=edge; row.seed=NaN;
row.er3=NaN; row.lag=NaN; row.erStatus=""; row.logER=NaN; row.failure=""; row.erSeconds=NaN;
row.logSeconds=NaN; row.jointSeconds=NaN; row.outer=NaN; row.dpi=NaN; row.cap=NaN;
info=struct;
if strcmp(suite,'extreme')
    [fits,elapsed,P]=onepair(d.sizeId,b,d.rho,edge,false);
    row.jointSeconds=elapsed; row.seed=900000000+1000000*d.sizeId+10000+b;
    for k=1:2
        row.group=fits(k).g; row.er3=fits(k).er.rHat; row.lag=fits(k).er.stopLag;
        row.erStatus=string(fits(k).er.status); row.logER=fits(k).logfit.rank;
        pair(k)=row;
    end
    info.design=P;
    info.modes=vertcat(fits(1).logfit.modes,fits(2).logfit.modes);
    rows=struct2table(pair);
    return
end

work=tempname(fullfile(root,'.runtime')); mkdir(work);
cleanup=onCleanup(@() rmdir(work,'s'));
input=fullfile(work,'observations.bin');
if strcmp(suite,'high')
    row.seed=123456+(d.id-1)*2000+b;
    call_backend(root,work,'high',[d.id b]);
    settings=readmatrix(fullfile(work,'design.csv'));
    assert(isequal(settings(1:6),[row.seed d.id d.rho d.phi d.s d.n]))
    row.logSeconds=settings(7);
    info.md5=strtrim(fileread(fullfile(work,'fingerprint.txt')));
    f=fopen(input,'r','ieee-le'); assert(f>=0)
    closeFile=onCleanup(@() fclose(f));
    X=fread(f,[400 Inf],'*double'); clear closeFile
    assert(isequal(size(X),[400 d.n]))
    timer=tic; fit=table1_er3(X,edge); row.erSeconds=toc(timer);
    row.er3=fit.rank; row.lag=fit.lag; info.sigma2=fit.sigma2;
else
    s=study_sample(d.caseId,d.sizeId,b);
    row.seed=114000000+s.key;
    timer=tic;
    K=sample_signal(s,d.group,d.rho); C=s.Z+K; Q=s.Qbase+C'*C;
    fit=er_estimator(Q,s.d,s.T,24,edge,3,struct('rbar',8,'pairTol',.1));
    row.erSeconds=toc(timer); row.er3=fit.rHat; row.lag=fit.stopLag;
    replayTimer=tic;
    [T,offset]=replay_factors(s);
    Y=replay_observations(s,T,offset,d.group,d.rho);
    observed=Y'*Y;
    info.gramError=norm(observed-Q,'fro')/norm(Q,'fro');
    assert(info.gramError<1e-10,'The two observation Grams differ.')
    info.traceQ=trace(Q);
    if d.sizeId==1
        f=fopen(input,'w','ieee-le'); assert(f>=0)
        closeFile=onCleanup(@() fclose(f));
        for i=1:4096:s.d
            ids=i:min(i+4095,s.d);
            assert(fwrite(f,Y(ids,:)','double')==numel(ids)*s.n)
        end
        clear closeFile Y
        timer=tic;
        call_backend(root,work,'direct',[s.dims s.n row.seed]);
    else
        timer=replayTimer; % The size-2 service includes observation reconstruction.
        proxy_driver(root,work,Y,observed,s.dims,row.seed);
    end
    row.logSeconds=toc(timer);
end
row.erStatus=string(fit.status);
reason=fullfile(work,'failure.txt');
if isfile(reason)
    row.failure=string(strtrim(fileread(reason)));
    assert(strcmp(suite,'ultra') && strlength(row.failure)>0)
    row.logSeconds=NaN;
else
    v=readmatrix(fullfile(work,'result.csv'));
    info.trace=readmatrix(fullfile(work,'trace.csv'));
    assert(numel(v)==4 && all(isfinite(v)) && isequal(size(info.trace),[v(2) 3]))
    assert(info.trace(end,2)==v(1) && info.trace(end,3)==v(3))
    row.logER=v(1); row.outer=v(2); row.dpi=v(3); row.cap=v(4);
end
rows=struct2table(row);
end
