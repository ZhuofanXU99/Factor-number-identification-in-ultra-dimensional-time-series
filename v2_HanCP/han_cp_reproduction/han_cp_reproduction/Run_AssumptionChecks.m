function Run_AssumptionChecks()
%RUN_ASSUMPTIONCHECKS Paired 20/cell sensitivity checks on all 41 paper cells.
% Same data seeds across variants; no parameter is selected to match a plot.
root=fileparts(mfilename('fullpath')); addpath(root);
labels={'baseline','psi01','psi03','zero_start','burn200','no_floor','tight_tol'};
for j=1:numel(labels)
    change=struct('outDir',fullfile(root,'results',['assumption_',labels{j}]));
    switch labels{j}
        case 'psi01', change.psi=0.1;
        case 'psi03', change.psi=0.3;
        case 'zero_start', change.arStart='zero';
        case 'burn200', change.burnIn=200;
        case 'no_floor', change.options=struct('gramFloor',0);
        case 'tight_tol', change.options=struct('tol',1e-8,'maxIter',400);
    end
    Run_Reproduction('pilot',change);
end
end
