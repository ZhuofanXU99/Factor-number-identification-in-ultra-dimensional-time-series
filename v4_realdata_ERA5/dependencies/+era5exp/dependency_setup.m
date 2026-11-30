function deps = dependency_setup()
%DEPENDENCY_SETUP Attach the audited Log-ER and HanCP implementations.
root=fileparts(fileparts(mfilename('fullpath'))); base=fileparts(root); joint=fullfile(base,'v2_combineHanCPandRankestimator','loger_cp_joint'); addpath(joint);
deps=Setup_LogER_CP(fullfile(base,'v2_rankestimator','loger_project'),fullfile(base,'v2_HanCP','han_cp_reproduction','han_cp_reproduction'));
end
