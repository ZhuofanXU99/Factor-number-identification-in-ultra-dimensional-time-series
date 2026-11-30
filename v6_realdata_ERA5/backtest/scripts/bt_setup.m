function [root,c,p]=bt_setup()
root=fileparts(fileparts(mfilename('fullpath')));parent=fileparts(fileparts(root));
addpath(fullfile(parent,'v6_rankestimator'));addpath(fullfile(parent,'v4_realdata_ERA5'));addpath(fullfile(parent,'v4_realdata_ERA5','dependencies'));
c=eastasia.config();c.root=fullfile(parent,'v4_realdata_ERA5');maxNumCompThreads(8);
p=jsondecode(fileread(fullfile(root,'protocol.json')));
end
