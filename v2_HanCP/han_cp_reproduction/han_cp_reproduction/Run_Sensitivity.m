function Run_Sensitivity(preset)
%RUN_SENSITIVITY Explicit noise-correlation sensitivity, not original-paper facts.
if nargin<1, preset='pilot'; end
root=fileparts(mfilename('fullpath')); addpath(root);
for psi=[0 0.1 0.3]
    folder=fullfile(root,'results',sprintf('sensitivity_%s_psi%03d',preset,round(100*psi)));
    Run_Reproduction(preset,struct('psi',psi,'outDir',folder));
end
end
