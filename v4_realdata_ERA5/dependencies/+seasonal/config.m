function c=config()
c.root=fileparts(fileparts(mfilename('fullpath')));c.project=fileparts(fileparts(c.root));
addpath(fullfile(c.project,'v2_realdata'));
joint=fullfile(c.project,'v2_combineHanCPandRankestimator','loger_cp_joint');addpath(joint);
Setup_LogER_CP(fullfile(c.project,'v3_rankestimator','loger_project'),fullfile(c.project,'v2_HanCP','han_cp_reproduction','han_cp_reproduction'));
c.version='seasonal_projection_v1';c.dims=[161 321 12];c.d=prod(c.dims);c.H=24;c.hCP=1;c.rbar=16;c.pairTol=.1;c.alpha=.05;c.Bcal=499;c.Bpilot=99;c.Bcheck=199;c.seed=20261020;c.q=2;c.linear=true;c.threads=8;c.blockRows=8192;c.memoryMiB=80000;c.hopeTol=1e-6;c.hopeMaxIter=100;c.hopeRcond=1e-10;c.verbose=true;c.eigenMethod='eigs';c.data_spectrum_backend='full temporal eig for N>1024; eigs otherwise';
c.latitude=(20:.25:60)';c.longitude=(-80:.25:0)';c.pressure=[100 125 150 175 200 225 250 300 350 400 450 500]';
c.indexPath=fullfile(c.root,'data','time_index.csv');c.processedRoot=fullfile(c.project,'v2_realdata','Data','processed');
c.names={'MAM','JJA','SON','DJF'};c.starts={'2025-03-01','2025-06-01','2025-09-01','2025-12-01'};c.stops={'2025-06-01','2025-09-01','2025-12-01','2026-03-01'};c.N=[2208 2208 2184 2160];c.run_short_window_sensitivity=false;c.run_harmonic_sensitivity=false;c.run_no_linear_trend_sensitivity=false;c.run_cp_lag_sensitivity=false;c.prediction=false;
warning('off','MATLAB:eigs:IgnoredOptionIssym');maxNumCompThreads(c.threads);assert(contains(which('loger.scan_spectra'),'v3_rankestimator'));
end
