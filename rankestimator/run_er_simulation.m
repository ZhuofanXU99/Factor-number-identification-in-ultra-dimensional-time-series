function run_er_simulation(mode)
%RUN_ER_SIMULATION Reproducible serial entry; checkpoints permit resumption.
% All numerical sampling, eigensolutions, selection and CP replay use MATLAB.
% Faster equivalent: python3 scripts_run_workers.py goe main null --workers 16
%                   python3 scripts_run_workers.py actual_extra --workers 24
%                   python3 scripts_run_workers.py cp --workers 8
%                   matlab -batch "Run_V6_Collect(true)"
if nargin<1,mode='full';end
mode=validatestring(mode,{'selftest','smoke','full','collect'});c=erv6.config;
if exist('goe_top2_mex','file')~=3,mex('-R2018a',fullfile(c.root,'goe_top2_mex.c'),'-lmwlapack','-outdir',c.root);end
if strcmp(mode,'collect'),Run_V6_Collect(true);return;end
selftest_er;
if strcmp(mode,'selftest'),return;end
if strcmp(mode,'smoke')
 for j=[1:3 101:103 201:203],Run_V6_Worker('main',j,1200);end
 Run_V6_Worker('null',1,800);
 fprintf('Smoke Gram/spectrum and original baseline checks complete.\n');return
end
erv6.pilot;
for k={'goe','main','null','actual_extra','cp'},Run_V6_Worker(k{1},1,1);end
Run_V6_Collect(true);
end
