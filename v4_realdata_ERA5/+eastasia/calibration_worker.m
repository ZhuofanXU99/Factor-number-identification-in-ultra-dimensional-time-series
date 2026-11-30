function calibration_worker(worker,total)
c=eastasia.config();maxNumCompThreads(1);job=0;
for j=1:numel(c.names)
 name=c.names{j};[key,meta,folder]=eastasia.calibration_key(c,name);if ~isfolder(folder),mkdir(folder);end
 if worker==1,era5exp.json_write(fullfile(folder,'signature.json'),meta);end
 bc=c.Bcal;if strcmp(name,'PILOT720'),bc=c.Bpilot;end
 for i=1:bc+c.Bcheck
  job=job+1;if mod(job-1,total)~=worker-1,continue;end
  file=fullfile(folder,sprintf('draw_%04d.mat',i));if isfile(file),z=load(file,'key');assert(strcmp(z.key,key));continue;end
  draw=eastasia.null_draw(c,name,c.seed+100000*j+i);seasonal.save_draw(file,draw,key);fprintf('DRAW worker=%d %s i=%d sec=%.2f\n',worker,name,i,draw.seconds);
 end
end
fprintf('WORKER_COMPLETE %d\n',worker);
end
