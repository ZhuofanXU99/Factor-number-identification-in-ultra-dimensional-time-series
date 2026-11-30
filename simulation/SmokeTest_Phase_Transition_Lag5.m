%% SmokeTest_Phase_Transition_Lag5.m
% Small, fast test of indexing, lag-5 construction, plotting and saving.
clear; clc; close all;

h=5;
d_vec=[12,10,4];
T=30;
r=2;
beta_vec=[1.5,2];
phi=0.5;
sigma2=1;
N_runs=2;
seed_base=2025;
output_dir=fullfile(pwd,'smoke_test_lag5');

results = Phase_Transition_CPTensor_LagH(d_vec,T,r,beta_vec,phi,sigma2, ...
    N_runs,seed_base,h,output_dir);

assert(results.h==5);
assert(abs(results.gamma_h-phi^5)<1e-12);
assert(numel(results.avg_eigvals)==T);
assert(exist(results.jpg_file,'file')==2);

fprintf('\nSMOKE TEST PASSED.\n');
fprintf('gamma_f(5) = %.8f\n',results.gamma_h);
fprintf('Output directory: %s\n',output_dir);
