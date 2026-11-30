%% Run_Phase_Transition_6Cases.m
%  Main script to run Phase_Transition_CPTensor for 6 parameter combinations.
%
%  Two categories of phi: phi = 1/2 and phi = -1/2
%  Each category has 3 dimension/sample-size settings:
%    Case 1: d_vec = [100, 100, 10],  T = 100
%    Case 2: d_vec = [100, 100, 50],  T = 500
%    Case 3: d_vec = [100, 100, 100], T = 1000
%
%  Fixed parameters:
%    r = 2, beta_vec = [3/2, 2], sigma2 = 1, N_runs = 250

clear; clc; close all;

%% ========================= Fixed Parameters ===========================
r        = 2;
beta_vec = [3/2, 2];       % beta_1 = 3/2, beta_2 = 2
sigma2   = 1;
N_runs   = 250;
seed_base = 2025;

%% ========================= Case Definitions ===========================
% Each row: {d_vec, T, phi}
cases = {
    [100, 100, 10],   100,   0.5;   % Case 1: phi = +1/2
    [100, 100, 50],   500,   0.5;   % Case 2: phi = +1/2
    [100, 100, 100],  1000,  0.5;   % Case 3: phi = +1/2
    [100, 100, 10],   100,  -0.5;   % Case 4: phi = -1/2
    [100, 100, 50],   500,  -0.5;   % Case 5: phi = -1/2
    [100, 100, 100],  1000, -0.5;   % Case 6: phi = -1/2
};

%% ========================= Run All Cases ==============================
n_cases = size(cases, 1);

for c = 1:n_cases
    fprintf('\n');
    fprintf('============================================================\n');
    fprintf('  CASE %d / %d\n', c, n_cases);
    fprintf('============================================================\n');
    
    d_vec_c = cases{c, 1};
    T_c     = cases{c, 2};
    phi_c   = cases{c, 3};
    
    fprintf('  d_vec = [%s], T = %d, phi = %.2f\n', num2str(d_vec_c), T_c, phi_c);
    fprintf('  r = %d, beta = [%s], sigma2 = %g, N_runs = %d\n', ...
        r, num2str(beta_vec, '%.2f '), sigma2, N_runs);
    fprintf('============================================================\n\n');
    
    Phase_Transition_CPTensor(d_vec_c, T_c, r, beta_vec, phi_c, sigma2, N_runs, seed_base);
end

fprintf('\n\nAll %d cases completed.\n', n_cases);
