function cal=load_calibration(c,n)
[key,~]=seasonal.calibration_key(c,n);file=fullfile(c.root,'cache',sprintf('null_n%d_%s',n,key(1:12)),'calibration.mat');assert(isfile(file),'seasonal:CalibrationPending','Calibration missing: %s',file);s=load(file,'cal');cal=s.cal;assert(strcmp(cal.key,key)&&strcmp(cal.status,'VERIFIED'));assert(cal.pilot==(n==720));
end
