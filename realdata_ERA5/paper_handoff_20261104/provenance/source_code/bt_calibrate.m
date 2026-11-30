function bt_calibrate(season)
[root,~,p]=bt_setup();maxNumCompThreads(1);s=p.seasons(strcmp({p.seasons.season},season));
for T=[s.train_n-24,s.final_n-24]
 folder=fullfile(root,'calibration',sprintf('T%d',T));if ~isfolder(folder),mkdir(folder);end
 file=fullfile(folder,'pool.mat');cfg=p.calibration;
 if isfile(file),continue;end
 eta=[];seconds=0;
 for b=1:ceil(cfg.m/cfg.batch_size)
  f=fullfile(folder,sprintf('batch_%03d.mat',b));count=min(cfg.batch_size,cfg.m-(b-1)*cfg.batch_size);
  if isfile(f),z=load(f,'out');out=z.out;assert(out.seed==cfg.seedbase+T*1000+b&&numel(out.eta)==count);
  else,out=erv6.goe_pool(T,b,cfg.seedbase,count);save(f,'out','-v7');end
  eta=[eta out.eta];seconds=seconds+out.seconds;
  if mod(b,25)==0,fprintf('GOE %s T=%d %d/%d seconds=%.1f\n',season,T,numel(eta),cfg.m,seconds);end
 end
 assert(all(isfinite(eta))&&all(eta>0)&&all(eta<1));e=sort(eta);order_index=ceil(cfg.m*p.er3.alpha);xi=e(order_index);
 save(file,'eta','T','xi','order_index','cfg','seconds','-v7');
 era5exp.json_write(fullfile(folder,'summary.json'),struct('T',T,'xi',xi,'m',cfg.m,'order_index',order_index,'seconds',seconds));
 fprintf('CALIBRATED %s T=%d xi=%.10f\n',season,T,xi);
end
end
