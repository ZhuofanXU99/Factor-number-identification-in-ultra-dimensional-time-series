% Explicit supplementary design. Does not replace original P1.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root);
addpath(fullfile(root,'scripts')); c=supplement_config();
c.makePlots=false;
Run_Joint(c,1:2); % fixed supplementary pilot, full budget remains 100
