function result = Run_LogER(profile,overrides)
%RUN_LOGER Main entry. Run_LogER('smoke'), Run_LogER('paper'), Run_LogER('stress').
% OVERRIDES replaces named config fields; use loger.config for nested edits.
if nargin<1, profile='smoke'; end
if nargin<2, overrides=struct(); end
root=fileparts(mfilename('fullpath')); addpath(root);
cfg=loger.config(profile,root);
names=fieldnames(overrides);
for j=1:numel(names)
    if ~isfield(cfg,names{j}), error('loger:UnknownOption','Unknown option %s.',names{j}); end
    cfg.(names{j})=overrides.(names{j});
end
result=loger.run_experiment(cfg);
end
