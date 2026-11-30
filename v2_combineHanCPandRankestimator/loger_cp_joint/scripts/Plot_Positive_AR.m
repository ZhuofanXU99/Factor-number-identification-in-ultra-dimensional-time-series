function Plot_Positive_AR
%PLOT_POSITIVE_AR Rebuild all supplementary figures with the correct design label.
root=fileparts(fileparts(mfilename('fullpath')));addpath(root);
addpath(fullfile(root,'scripts')); Setup_LogER_CP();
folder=fullfile(root,'results','uhd_positive_ar'); Plot_Joint(folder);
label_supplement_figures(folder);
end
