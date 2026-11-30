function c=pilot_config()
c=era5exp.config('pilot720');c.n=720;c.T=696;c.arOrder=1;c.nValues=720;c.arOrders=1;c.verbose=true;
c.runId='20240101T0000_20240131T2300_n720';c.pilotRoot=fullfile(c.resultsRoot,'pilot720',c.runId);
c.indexPath=fullfile(c.pilotRoot,'pilot_time_index.csv');c.origin=datetime(2024,1,30,23,0,0,'TimeZone','UTC');
c.methodsPilot={'persistence','seasonal_naive_24h','training_mean','loger_cpca_ar','loger_cpca_hope_ar'};
c.threads=8; maxNumCompThreads(c.threads);era5exp.dependency_setup();
c.logerOptions=loger.options();c.logerOptions.rbar=c.rbar;c.logerOptions.eigenMethod=c.eigenMethod;
assert(c.rbar+1<=c.T);if ~isfolder(c.pilotRoot),mkdir(c.pilotRoot);end
end
