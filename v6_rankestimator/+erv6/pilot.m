function pilot
c=erv6.config;rng(1150000000,'twister');dims=c.dims(4,:);T=c.T(4);tic;
Q=loger.simulate_gram(dims,T,24,[],[],1);sp=erv6.spectra(Q,prod(dims),T,24,1);seconds=toc;
result=struct('seed',1150000000,'T',T,'independentPilotSeconds',seconds,'estimated36000SerialHours',seconds*36000/3600, ...
 'estimated24WorkerHours',seconds*36000/3600/24,'fixedExtendedB',9999,'note','Independent pilot is not used in any calibration pool. B=9999 is fixed, never stopped on threshold values.');
erv6.atomic(fullfile(c.root,'validation','calibration_budget_pilot.mat'),result);disp(result);
end
