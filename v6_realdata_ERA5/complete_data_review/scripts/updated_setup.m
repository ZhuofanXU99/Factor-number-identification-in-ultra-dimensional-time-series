function [root,c,p]=updated_setup()
root=fileparts(fileparts(mfilename('fullpath')));project=fileparts(fileparts(root));
addpath(fullfile(project,'v6_rankestimator'));addpath(fullfile(project,'v4_realdata_ERA5'));addpath(fullfile(project,'v4_realdata_ERA5','dependencies'));
c=eastasia.config();maxNumCompThreads(6);p=jsondecode(fileread(fullfile(root,'protocol.json')));
end
