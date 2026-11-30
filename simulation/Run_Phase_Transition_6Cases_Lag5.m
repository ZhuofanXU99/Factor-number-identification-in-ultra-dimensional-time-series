%% Run_Phase_Transition_6Cases_Lag5.m
% Repeat the original six phase-transition settings at lag h = 5.
% IMPORTANT: T remains the number of lag pairs.  Each run therefore uses
% T+5 time points and constructs a T-by-T G_5.

clear; clc; close all;

r         = 2;
beta_vec  = [3/2, 2];
sigma2    = 1;
N_runs    = 250;
seed_base = 2025;
h          = 5;

cases = {
    [100, 100, 10],   100,   0.5;
    [100, 100, 50],   500,   0.5;
    [200, 100, 100],  2000,  0.5;
    [100, 100, 10],   100,  -0.5;
    [100, 100, 50],   500,  -0.5;
    [200, 100, 100],  2000, -0.5;
};

output_dir = fullfile(pwd, 'results_lag5');
if ~exist(output_dir,'dir'), mkdir(output_dir); end

for c = 1:size(cases,1)
    fprintf('\n============================================================\n');
    fprintf('CASE %d / %d, lag h=%d\n', c, size(cases,1), h);
    fprintf('============================================================\n');
    d_vec_c = cases{c,1}; T_c = cases{c,2}; phi_c = cases{c,3};
    fprintf('d_vec=[%s], T=%d, phi=%+.2f\n',num2str(d_vec_c),T_c,phi_c);
    Phase_Transition_CPTensor_LagH(d_vec_c,T_c,r,beta_vec,phi_c,sigma2, ...
        N_runs,seed_base,h,output_dir);
end

fprintf('\nAll 6 lag-5 cases completed. Results are in: %s\n',output_dir);
