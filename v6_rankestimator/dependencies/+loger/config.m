function cfg = config(profile,root)
%CONFIG Profiles smoke, paper, stress. All can be edited before running.
if nargin<1, profile='smoke'; end
if nargin<2, root=fileparts(fileparts(mfilename('fullpath'))); end
profile=validatestring(profile,{'smoke','paper','stress'});
cfg=struct('codeVersion',loger.estimator_version(),'profile',profile, ...
    'T_values',40,'dimensions',[12,16,20],'H',24,'nRep',5, ...
    'nCal',39,'alpha',.05,'sigma2',1,'backend','bartlett_exact', ...
    'memoryMiB',1024,'seedBase',20261008,'estimator',loger.options(), ...
    'calibrationMethods',{{'actual'}},'ridgeVariants',{{'cal','infl'}}, ...
    'resume',true,'checkpointEvery',5,'verbose',true,'saveSpectra',false, ...
    'outputDir',fullfile(root,'results',profile));
catalog=loger.case_catalog();
switch profile
    case 'smoke'
        cfg.cases=catalog([1:5,6,8]);
    case 'paper'
        cfg.T_values=[160,320,640,1280];
        cfg.dimensions=[40,80,120;80,160,240;160,320,480;320,640,960];
        cfg.nRep=100; cfg.nCal=999; cfg.cases=catalog(1:3);
    case 'stress'
        cfg.T_values=[80,160]; cfg.dimensions=[20,40,60;40,80,120];
        cfg.nRep=200; cfg.nCal=999; cfg.cases=catalog(4:8);
        cfg.calibrationMethods={'actual','goe_independent'};
end
end
