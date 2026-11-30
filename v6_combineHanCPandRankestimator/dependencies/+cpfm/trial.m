function row = trial(job,c)
%TRIAL Shared data for Algorithm 1, one ISO sweep, and converged HOPE.
row=job; row.status='pending'; row.message=''; row.identifier='';
names={'cpca','oneHope','hope','cpcaLabelled','hopeLabelled','signalRel', ...
    'iterations','converged','nFloored','minGram','eigResidual','eigFallback','seconds','actualDelta'};
for j=1:numel(names), row.(names{j})=NaN; end
clock=tic;
try
    s=struct('dims',c.dims,'r',c.r,'T',job.T,'w',job.w,'delta',job.delta, ...
        'phi',c.phi,'psi',c.psi,'arStart',c.arStart,'burnIn',c.burnIn);
    [X,tr]=cpfm.simulate(s,job.seed); D=cpfm.prepare(X);
    p=cpfm.cpca(D,c.r,c.options); h=cpfm.hope(D,p,c.options);
    [row.cpca,~,row.cpcaLabelled]=cpfm.loading_error(p.A,tr.A);
    row.oneHope=cpfm.loading_error(h.oneStepA,tr.A);
    [row.hope,~,row.hopeLabelled]=cpfm.loading_error(h.A,tr.A);
    if c.options.recoverSignal
        row.signalRel=norm(h.signal(:)-tr.signal(:))/norm(tr.signal(:));
    end
    row.iterations=h.iterations; row.converged=double(h.converged);
    row.nFloored=h.nFloored; row.minGram=h.minGramEigenvalue;
    row.eigResidual=p.eigInfo.residual; row.eigFallback=double(p.eigInfo.denseFallback);
    row.actualDelta=tr.actualDelta; row.status='ok';
catch ME
    row.status='failed'; row.message=ME.message; row.identifier=ME.identifier;
end
row.seconds=toc(clock);
end
