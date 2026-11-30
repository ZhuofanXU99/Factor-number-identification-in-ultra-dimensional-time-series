function state = Run_Reproduction(preset,overrides)
%RUN_REPRODUCTION Main entry: smoke, pilot (20/cell), paper (100/cell).
% Example: Run_Reproduction('paper',struct('psi',0.1,'outDir','results/psi01'));
if nargin<1, preset='smoke'; end
if nargin<2, overrides=struct; end
root=fileparts(mfilename('fullpath')); addpath(root);
c=cpfm.config(preset,overrides); state=cpfm.run_figures(c);
end
