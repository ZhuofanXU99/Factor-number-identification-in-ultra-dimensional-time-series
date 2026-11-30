%% Run_Phase_Transition_OneCase_Lag5.m
% Slurm/job-array friendly runner. Set environment variable CASE_ID=1,...,6.

clear; clc; close all;

case_text = getenv('CASE_ID');
if isempty(case_text)
    error('CASE_ID is not set. Example: CASE_ID=1 matlab -batch "Run_Phase_Transition_OneCase_Lag5"');
end
case_id = str2double(case_text);
if ~ismember(case_id,1:6) || isnan(case_id)
    error('CASE_ID must be an integer from 1 to 6. Got: %s',case_text);
end

r=2; beta_vec=[3/2,2]; sigma2=1; N_runs=250; seed_base=2025; h=5;
cases = {
    [100,100,10], 100, 0.5;
    [100,100,50], 500, 0.5;
    [200,100,100], 2000, 0.5;
    [100,100,10], 100, -0.5;
    [100,100,50], 500, -0.5;
    [200,100,100], 2000, -0.5;
};

d_vec = cases{case_id,1}; T = cases{case_id,2}; phi = cases{case_id,3};
output_dir = fullfile(pwd,'results_lag5',sprintf('case_%d',case_id));
if ~exist(output_dir,'dir'), mkdir(output_dir); end

fprintf('Running CASE_ID=%d: d=[%s], T=%d, phi=%+.2f, h=%d\n', ...
    case_id,num2str(d_vec),T,phi,h);
Phase_Transition_CPTensor_LagH(d_vec,T,r,beta_vec,phi,sigma2,N_runs, ...
    seed_base,h,output_dir);
