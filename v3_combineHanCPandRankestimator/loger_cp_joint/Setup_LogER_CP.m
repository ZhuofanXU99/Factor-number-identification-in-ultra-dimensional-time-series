function deps = Setup_LogER_CP(logerRoot,hanRoot)
%SETUP_LOGER_CP Attach the two supplied projects without copying or editing them.
root=fileparts(mfilename('fullpath'));
if nargin==0
    base=fileparts(fileparts(root));
    logerRoot=fullfile(base,'v3_rankestimator','loger_project');
    hanRoot=fullfile(base,'v2_HanCP','han_cp_reproduction','han_cp_reproduction');
else
    assert(nargin==2,'logercp:Paths','Supply both dependency roots, or neither for this workspace layout.');
end
assert(exist(fullfile(logerRoot,'+loger','estimate_gram.m'),'file')==2,'logercp:Dependency','Invalid Log-ER root.');
assert(exist(fullfile(hanRoot,'+cpfm','hope.m'),'file')==2,'logercp:Dependency','Invalid Han CP root.');
[ok,a]=fileattrib(logerRoot); assert(ok); [ok,b]=fileattrib(hanRoot); assert(ok);
deps=struct('jointRoot',root,'logerRoot',a.Name,'hanRoot',b.Name);
addpath(deps.logerRoot); addpath(deps.hanRoot); addpath(root);
assert(strcmp(which('loger.estimate_gram'),fullfile(deps.logerRoot,'+loger','estimate_gram.m')), ...
    'logercp:Shadow','Another +loger package is shadowing this dependency.');
assert(strcmp(which('cpfm.hope'),fullfile(deps.hanRoot,'+cpfm','hope.m')), ...
    'logercp:Shadow','Another +cpfm package is shadowing this dependency.');
end
