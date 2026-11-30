function run_calibration(T)
[root,~,~,~]=setup_paths(); maxNumCompThreads(1);
p=jsondecode(fileread(fullfile(root,'protocol.json'))); cfg=p.calibration;
assert(ismember(T,cfg.T));folder=fullfile(root,'calibration',sprintf('T%d',T));if ~isfolder(folder),mkdir(folder);end
eta=[];seconds=0;nb=ceil(cfg.m/cfg.batch_size);
for b=1:nb
 file=fullfile(folder,sprintf('batch_%03d.mat',b));count=min(cfg.batch_size,cfg.m-(b-1)*cfg.batch_size);
 if isfile(file),z=load(file,'out');out=z.out;assert(out.T==T && numel(out.eta)==count && out.seed==cfg.seedbase+T*1000+b);
 else,out=erv6.goe_pool(T,b,cfg.seedbase,count);save(file,'out','-v7');end
 assert(all(isfinite(out.eta))&&all(out.eta>0)&all(out.eta<1));eta=[eta out.eta];seconds=seconds+out.seconds; %#ok<AGROW>
 if mod(b,10)==0,fprintf('GOE T=%d %d/%d %.1fs\n',T,b,nb,seconds);end
end
rows=struct([]);
for m=[cfg.historical_prefix_m,cfg.m]
 se=sort(eta(1:m));
 for alpha=p.sensitivity.alpha'
  j=ceil(m*alpha);rows=[rows struct('T',T,'m',m,'alpha',alpha,'order_index',j,'xi',se(j),'epsilon',1-se(j),'seedbase',cfg.seedbase,'seconds',seconds)]; %#ok<AGROW>
 end
end
save(fullfile(folder,'pool.mat'),'eta','T','cfg','seconds','-v7');
writetable(struct2table(rows),fullfile(folder,'thresholds.csv'));
fprintf('CALIBRATION_COMPLETE T=%d m=%d %.1fs\n',T,numel(eta),seconds);
end
