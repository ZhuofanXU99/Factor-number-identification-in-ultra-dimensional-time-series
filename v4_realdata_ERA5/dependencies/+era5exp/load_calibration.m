function cal=load_calibration(c,n)
%LOAD_CALIBRATION Load the exact centered calibration for a training length.
p=fullfile(c.cacheRoot,'calibration_centered.mat');assert(isfile(p),'era5exp:Calibration','Missing %s; run Run_ERA5(''calibrate'').',p);
s=load(p);if isfield(s,'out'),root=s.out;elseif isfield(s,'bundle'),root=s.bundle;else,error('era5exp:Calibration','Unrecognized calibration cache format.');end
w=root.windows([root.windows.n]==n);assert(numel(w)==1,'era5exp:Calibration','No calibration for n=%d.',n);cal=w;cal.preprocessing=c.preprocessing;cal.d=c.d;cal.H=c.H;
end
