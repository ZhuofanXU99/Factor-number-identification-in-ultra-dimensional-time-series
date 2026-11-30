function c=config()
c.root=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(c.root,'dependencies'));
c.version='eastasia_segment_aware_v1';c.dims=[161 281 12];c.d=prod(c.dims);c.H=24;c.hCP=1;c.rbar=16;c.pairTol=.1;c.alpha=.05;c.Bcal=499;c.Bpilot=99;c.Bcheck=199;c.seed=20261023;c.threads=8;c.blockRows=8192;c.memoryMiB=90000;c.hopeTol=1e-6;c.hopeMaxIter=100;c.hopeRcond=1e-10;c.verbose=true;
c.latitude=(15:.25:55)';c.longitude=(70:.25:140)';c.pressure=[100 125 150 175 200 225 250 300 350 400 450 500]';
c.names={'PILOT720','MAM','JJA','SON','DJF'};c.N=[720 2208 2208 2184 2160];c.arOrder=24;c.horizons=[6 24];c.ridge=1e-3;c.fixedRanks=[10 15 20 25];
c.indexPath=fullfile(c.root,'data','available_time_index.csv');c.processedRoot=fullfile(c.root,'data','processed');
warning('off','MATLAB:eigs:IgnoredOptionIssym');maxNumCompThreads(c.threads);
end
