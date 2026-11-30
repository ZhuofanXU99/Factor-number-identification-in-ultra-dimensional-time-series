function ws_calibrate(T)
[root,~,p]=ws_setup();maxNumCompThreads(1);
folder=fullfile(root,'calibration',sprintf('T%d',T));if ~isfolder(folder),mkdir(folder);end
file=fullfile(folder,'pool.mat');cfg=p.calibration;
if isfile(file),return;end
for previous={'backtest','window_sensitivity'}
 base=fullfile(fileparts(root),previous{1},'calibration',sprintf('T%d',T),'pool.mat');
 if isfile(base),copyfile(base,file);fprintf('REUSE_GOE T=%d\n',T);return;end
end
eta=[];seconds=0;
for b=1:ceil(cfg.m/cfg.batch_size)
 f=fullfile(folder,sprintf('batch_%03d.mat',b));count=min(cfg.batch_size,cfg.m-(b-1)*cfg.batch_size);
 if isfile(f),z=load(f,'out');out=z.out;assert(out.seed==cfg.seedbase+T*1000+b&&numel(out.eta)==count);
 else,out=erv6.goe_pool(T,b,cfg.seedbase,count);save(f,'out','-v7');end
 eta=[eta out.eta];seconds=seconds+out.seconds;
end
assert(all(isfinite(eta))&&all(eta>0)&&all(eta<1));e=sort(eta);order_index=ceil(cfg.m*p.er3.alpha);xi=e(order_index);
save(file,'eta','T','xi','order_index','cfg','seconds','-v7');
fprintf('CALIBRATED T=%d xi=%.10f seconds=%.1f\n',T,xi,seconds);
end
