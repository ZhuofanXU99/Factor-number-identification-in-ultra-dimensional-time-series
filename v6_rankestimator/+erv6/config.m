function c=config
c.root=fileparts(fileparts(mfilename('fullpath'))); addpath(c.root,fullfile(c.root,'dependencies'));
c.out=fullfile(c.root,'results','er_vs_loger_alpha');
c.version='v6-er-2.0.0'; c.T=[160 320 640 1280]; c.dims=[40 80 120;80 160 240;160 320 480;320 640 960];
c.H=24; c.rbar=8; c.pairTol=.1; c.alpha=[1/20 1/200 1/1000]; c.den=[20 200 1000];
c.methods={'loger','er1','er3'}; c.a=[2.4 2.2 2;2.4 2.2 .76;2.4 .76 .62];
c.beta=sqrt(sqrt(2)*c.a); c.phi=[.65 -.35 .20;.65 -.35 -.88;.65 -.88 .45]; c.target=[3 2 1];
c.nRep=100; c.nNull=200; c.B=999; c.Bextended=9999; c.M=99999;
c.dataSeedBase=20261008; c.goeSeedBase=860000000; c.nullSeedBase=960000000;
c.calSeedBase=1060000000; c.cpSeedBase=720261009;
c.original=fullfile(fileparts(c.root),'v2_rankestimator','loger_project','results','paper_codex_v1');
c.cpOriginal=fullfile(fileparts(c.root),'v2_combineHanCPandRankestimator','loger_cp_joint','results','uhd_positive_ar');
end
