function [rankOut,diagOut]=call_loger(D,c,cal)
%CALL_LOGER Corrected centered spectrum + unchanged original Log-ER scan.
% No ad hoc default threshold. Cal must be generated for this exact geometry.
assert(isstruct(cal)&&isfield(cal,'cCal'),'era5exp:Calibration','A matching calibration is required.');
assert(cal.n==D.n && cal.d==D.d && cal.H==c.H && strcmp(cal.preprocessing,c.preprocessing),'era5exp:Calibration','Calibration geometry/preprocessing mismatch.');
sp=era5exp.centered_spectra(D.Q,D.d,c.H,c); o=loger.options();o.rbar=c.rbar;
[rankOut,path]=loger.scan_spectra(sp,cal.cCal,o);rankOut.r_s=rankOut.rs;rankOut.raw_rank=rankOut.rs;rankOut.path=path;
diagOut=struct('preprocessing',c.preprocessing,'cT',cal.cCal,'H',c.H,'T',D.n-c.H,'d',D.d,'pairing_status',rankOut.accepted,'stopLag',rankOut.stopLag,'fallbackCount',rankOut.fallbackCount,'maxEigenResidual',rankOut.maxEigenResidual,'spectra',sp);
end
