% Supplementary design: same first two pilot seeds, continue full fixed budget.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root); addpath(fullfile(root,'scripts'));
c=supplement_config(); Run_Joint(c); Check_Joint_Results(c); label_supplement_figures(c.outputDir);
