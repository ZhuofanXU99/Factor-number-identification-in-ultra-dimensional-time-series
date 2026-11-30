function [fit,info]=call_cpca(D,r,c)
%CALL_CPCA Exact temporal-Gram reduction from existing joint implementation.
A=cellfun(@(d)zeros(d,r),num2cell(D.dims),'UniformOutput',false);
if r==0, fit=struct('A',{A},'rank',0,'status','zero_rank'); info=struct('status','zero_rank');return;end
% cPCA itself supports r>min(dims); retain its estimate, mark only HOPE invalid.
o=cpfm.options(struct('h',c.hCP,'tol',c.hopeTol,'maxIter',c.hopeMaxIter,'gramFloor',0,'recoverSignal',false));
fit=logercp.stream_cpca(D,r,o,c.memoryMiB);fit.rank=r;fit.status='ok';info=struct('status','ok','eigInfo',fit.eigInfo,'eigenvalues',fit.eigenvalues);
end
