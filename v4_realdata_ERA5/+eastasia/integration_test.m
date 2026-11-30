function integration_test()
c=eastasia.config();realroot=c.root;c.root=fullfile(c.root,'validation','integration_fixture');c.dims=[8 9 12];c.d=prod(c.dims);c.latitude=(15:5:50)';c.longitude=(70:7:126)';c.fixedRanks=[4 6];c.blockRows=160;c.hopeMaxIter=6;c.threads=1;c.memoryMiB=3000;c.indexPath=fullfile(c.root,'data','available_time_index.csv');c.processedRoot=fullfile(c.root,'data','processed');maxNumCompThreads(1);
[key,~,folder]=eastasia.calibration_key(c,'PILOT720');mkdir(folder);cal=struct('key',key,'status','SYNTHETIC_TEST_ONLY','cT',.1);save(fullfile(folder,'calibration.mat'),'cal');
f=fullfile(c.root,'results','PILOT720');mkdir(f);rank=struct('rs',2,'status','synthetic_injected','stopLag',1,'count_plus',2,'count_minus',2);save(fullfile(f,'rank.mat'),'rank');
Run_EastAsia('PILOT720',c);
t=readtable(fullfile(f,'reconstruction_metrics.csv'));assert(height(t)==9);assert(all(t.R2(strcmp(t.algorithm,'eof'))>.99));assert(all(t.R2(strcmp(t.algorithm,'cpca_ls'))>.1));ft=readtable(fullfile(f,'forecast_metrics.csv'));assert(height(ft)==18);assert(all(isfinite(ft.RMSE_K(~strcmp(ft.status,'SKIPPED_FIXED_RANK')))));
assert(all(strcmp(t.status(t.rank>2&strcmp(t.algorithm,'hope')),'SKIPPED_FIXED_RANK')));assert(isfile(fullfile(f,'predictions_frozen.json')));
era5exp.json_write(fullfile(realroot,'validation','integration_test.json'),struct('status','PASS','role','synthetic end-to-end only; preset rank/calibration do not validate real data rank','rows',height(t),'forecasts',height(ft)));fprintf('INTEGRATION PASS\n');
end
