function Run_V6_Remaining(worker,nworkers)
% Resume a frozen list of unfinished jobs; seeds and draw indices unchanged.
c=erv6.config;z=load(fullfile(c.root,'validation','remaining_calibration_jobs.mat'),'jobs');
for j=double(z.jobs(worker:nworkers:end))
 Run_V6_Worker('actual_extra',j,3600);
end
end
