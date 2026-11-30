function calibration_worker(worker,total)
c=seasonal.config();maxNumCompThreads(1);job=0;ns=[720 2208 2184 2160];
for n=ns
 [key,~]=seasonal.calibration_key(c,n);folder=fullfile(c.root,'cache',sprintf('null_n%d_%s',n,key(1:12)));assert(isfolder(folder));bc=c.Bcal;if n==720,bc=c.Bpilot;end
 for i=1:bc+c.Bcheck
  job=job+1;if mod(job-1,total)~=worker-1,continue;end
  file=fullfile(folder,sprintf('draw_%04d.mat',i));if isfile(file),s=load(file,'key');assert(strcmp(key,s.key));continue;end
  draw=seasonal.null_draw(n,c.d,c.H,c.seed+10000*n+i);seasonal.save_draw(file,draw,key);fprintf('DRAW worker=%d n=%d i=%d sec=%.2f\n',worker,n,i,draw.seconds);
 end
end
fprintf('WORKER_COMPLETE %d\n',worker);
end
