function c = config(preset,user)
%CONFIG Paper grid plus explicit, auditable reconstruction assumptions.
if nargin<1, preset='smoke'; end
if nargin<2, user=struct; end
root=fileparts(fileparts(mfilename('fullpath')));
c=struct('preset',preset,'replications',100,'dims',[40 40],'r',2, ...
    'deltaGrid',0:0.05:0.5,'T1',400,'w1',6,'delta2',0.2, ...
    'TGrid',[100 400 1600],'wGrid',4:2:22,'phi',[0.8 0.6], ...
    'psi',0,'arStart','stationary','burnIn',0,'seed',20261008, ...
    'options',cpfm.options,'checkpointEvery',10,'resume',true, ...
    'outDir',fullfile(root,'results',preset));
switch preset
    case 'paper'
    case 'pilot', c.replications=20;
    case 'smoke'
        c.replications=2; c.deltaGrid=[0 0.2 0.5]; c.TGrid=[100 400]; c.wGrid=[4 12];
    otherwise, error('cpfm:Config','Preset must be smoke, pilot or paper.');
end
f=fieldnames(user);
for j=1:numel(f)
    assert(isfield(c,f{j}),'cpfm:Config','Unknown setting: %s',f{j});
    c.(f{j})=user.(f{j});
end
c.options=cpfm.options(c.options);
validateattributes(c.replications,{'numeric'},{'scalar','integer','positive'});
validateattributes(c.checkpointEvery,{'numeric'},{'scalar','integer','positive'});
assert(c.r==numel(c.phi),'cpfm:Config','r and phi must agree.');
assert(c.options.h<min([c.T1,c.TGrid]),'cpfm:Lag','Invalid h for the grid.');
end
