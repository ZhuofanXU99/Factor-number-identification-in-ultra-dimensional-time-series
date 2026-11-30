function row = evaluate(row,fit,truth,h,seconds)
%EVALUATE Include finite nonconverged estimates, explicitly labelled.
loss=logercp.hs_errors(fit.A,fit.scores,truth,h);
for name={'signalHS','covHS','lagHS','angle'}
    assert(isfinite(loss.(name{1})),'logercp:Nonfinite','Nonfinite fitted loss.');
end
f=fieldnames(loss); for j=1:numel(f), row.(f{j})=loss.(f{j}); end
row.status='ok';
if isfield(fit,'converged')
    row.converged=double(fit.converged);
    if ~fit.converged, row.status='nonconverged'; end
end
if isfield(fit,'iterations'), row.iterations=fit.iterations; end
if isfield(fit,'nFloored'), row.nFloored=fit.nFloored; end
if isfield(fit,'minGramEigenvalue'), row.minGram=fit.minGramEigenvalue; end
row.fitSeconds=seconds;
end
