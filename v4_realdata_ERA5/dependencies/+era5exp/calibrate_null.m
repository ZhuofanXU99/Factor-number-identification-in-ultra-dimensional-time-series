function out=calibrate_null(c)
%CALIBRATE_NULL Run exact centered iid-Gaussian calibration for all n.
out=era5exp.calibrate_centered(c,c.nValues,c.nCal);out.stage='calibrate';era5exp.atomic_save(fullfile(c.reportsRoot,'calibration.mat'),out);
end
