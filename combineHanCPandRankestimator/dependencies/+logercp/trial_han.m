function bundle = trial_han(c,job)
%TRIAL_HAN Original Han config-II data/seeds, unchanged dependency algorithms.
rows=[logercp.empty_row(job,c,'oracle','cpca',2),logercp.empty_row(job,c,'oracle','hope',2)];
errors={}; c0=[];
try
    hc=cpfm.config('paper');
    s=struct('dims',hc.dims,'r',hc.r,'T',job.T,'w',job.w,'delta',hc.delta2, ...
        'phi',hc.phi,'psi',hc.psi,'arStart',hc.arStart,'burnIn',hc.burnIn);
    [X,t]=cpfm.simulate(s,job.seed); D=cpfm.prepare(X); clear X;
    truth=struct('A',{t.A},'scores',bsxfun(@times,t.simulationWeights,t.factors), ...
        'weights',t.simulationWeights,'factorVariance',1./(1-hc.phi(:).^2), ...
        'phi',hc.phi(:),'r',hc.r); clear t;
    timer=tic; c0=cpfm.cpca(D,2,c.hanOptions); B=cell(1,numel(c0.A)); floored=0; minG=Inf;
    for k=1:numel(B)
        [B{k},g]=cpfm.dual(c0.A{k},c.hanOptions.gramFloor);
        floored=floored+g.nFloored; minG=min(minG,g.minEigenvalue);
    end
    fit=cpfm.recover(D,c0.A,B,false); fit.A=c0.A; fit.nFloored=floored; fit.minGramEigenvalue=minG;
    rows(1)=logercp.evaluate(rows(1),fit,truth,c.hanOptions.h,toc(timer));
    rows(1).eigResidual=c0.eigInfo.residual;
catch ME
    errors{end+1}=getReport(ME,'extended','hyperlinks','off');
    for j=1:2, rows(j).errorId=ME.identifier; rows(j).errorMessage=ME.message; end
end
if ~isempty(c0) && strcmp(rows(1).status,'ok')
    try
        timer=tic; fit=cpfm.hope(D,c0,c.hanOptions);
        rows(2)=logercp.evaluate(rows(2),fit,truth,c.hanOptions.h,toc(timer));
        rows(2).eigResidual=c0.eigInfo.residual;
    catch ME
        errors{end+1}=getReport(ME,'extended','hyperlinks','off');
        rows(2).errorId=ME.identifier; rows(2).errorMessage=ME.message;
    end
end
bundle=struct('rows',rows,'rankRecords',struct([]),'rankPaths',{{}},'errors',{errors},'datasetFolder','');
end
