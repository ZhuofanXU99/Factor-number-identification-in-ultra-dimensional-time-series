function c=config(stage)
%CONFIG Fixed ERA5 protocol; numerical adaptations have an explicit version.
if nargin<1, stage='audit'; end
c=struct('version','era5exp-2.0.0','stage',stage);
c.projectRoot=fileparts(fileparts(mfilename('fullpath')));
c.dataRoot=fullfile(c.projectRoot,'Data'); c.rawRoot=fullfile(c.dataRoot,'raw'); c.processedRoot=fullfile(c.dataRoot,'processed');
c.resultsRoot=fullfile(c.projectRoot,'results'); c.reportsRoot=fullfile(c.projectRoot,'reports'); c.cacheRoot=fullfile(c.projectRoot,'cache');
c.start=datetime(2024,1,1,'TimeZone','UTC'); c.developmentEnd=datetime(2024,6,30,23,0,0,'TimeZone','UTC');
c.validationStart=datetime(2024,7,1,'TimeZone','UTC'); c.validationEnd=datetime(2025,6,30,23,0,0,'TimeZone','UTC');
c.testStart=datetime(2025,7,1,'TimeZone','UTC'); c.testEnd=datetime(2026,6,30,23,0,0,'TimeZone','UTC'); c.stop=c.testEnd;
c.latitude=(20:.25:60)'; c.longitude=(-80:.25:0)'; c.pressure=[100 125 150 175 200 225 250 300 350 400 450 500]'; c.dims=[161 321 12]; c.d=prod(c.dims); c.K=3; c.archiveHours=21888;
c.nValues=[344 720 1440]; c.H=24; c.hCP=1; c.arOrders=[1 6 24]; c.horizons=[6 24];
c.alpha=.05; c.nCal=999; c.nCheck=999; c.seed=20261013; c.ridge=1e-3; c.hopeTol=1e-6; c.hopeMaxIter=100; c.hopeRcond=1e-10;
c.methods={'PERSIST','DAY24','MEAN','LOGER_CPCA','LOGER_HOPE','FIXED4_CPCA','FIXED4_HOPE','EOF_LOGER'};
c.preprocessing='centered_corrected_v1'; c.calibration='iid_gaussian_centered_corrected_v1'; c.gridOrder='latitude,longitude,pressure,time';
c.rbar=16; c.blockRows=8192; c.memoryMiB=80000; c.originStride=1; c.bootstrapB=2000; c.bootstrapBlocks=[7 14 28]; c.rankGrid=1:8;
c.representativeDays={'2025-07-15','2025-10-15','2026-01-15','2026-04-15'};
c.eigenMethod='auto'; c.savePredictions=false;
end
