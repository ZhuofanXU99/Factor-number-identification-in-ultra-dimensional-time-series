function [root,v4,v6,c]=setup_paths()
root=fileparts(fileparts(mfilename('fullpath'))); parent=fileparts(root);
v4=fullfile(parent,'v4_realdata_ERA5');v6=fullfile(parent,'v6_rankestimator');
addpath(v6);addpath(v4);addpath(fullfile(v4,'dependencies'));
c=eastasia.config(); c.root=v4;
end
