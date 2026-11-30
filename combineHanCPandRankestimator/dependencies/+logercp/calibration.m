function cal = calibration(c)
%CALIBRATION Reuse validated matching-null calibration, or freshly run +loger.
if strcmp(c.calibrationMode,'reuse')
    folder=fullfile(c.deps.logerRoot,c.calibrationRelativeDir);
    s=load(fullfile(folder,'configuration.mat'),'bundle'); old=s.bundle.cfg;
    q=load(fullfile(folder,sprintf('calibration_actual_s%d.mat',c.sizeId)),'bundle');
    assert(isfield(q.bundle,'cal'),'logercp:Calibration','Incomplete calibration.');
    cal=q.bundle.cal;
    assert(isequal(old.dimensions(c.sizeId,:),c.dimsUHD) && old.T_values(c.sizeId)==c.TLogER);
    assert(cal.T==c.TLogER && cal.d==prod(c.dimsUHD) && cal.H==c.H);
    assert(cal.B==c.nCal && cal.alpha==c.alpha && strcmp(cal.method,'actual') && cal.matchingNoiseModel);
    assert(isequaln(old.estimator,c.rankOptions),'logercp:Calibration','Numerical options changed; use fresh calibration.');
    original=q.bundle.signature.packageSource;
    for j=1:size(original,1)
        assert(strcmp(original{j,2},fileread(fullfile(c.deps.logerRoot,'+loger',original{j,1}))), ...
            'logercp:CalibrationSource','Imported calibration source differs; use fresh.');
    end
    [v,k,b]=loger.order_quantile(cal.maxima,c.alpha); ridge=loger.ridge_values(v,cal.T);
    assert(v==cal.q && k==cal.orderIndex && b==cal.exchangeabilityBound);
    assert(ridge.cCal==cal.cCal && ridge.cInfl==cal.cInfl);
    cal.origin=fullfile(c.calibrationRelativeDir,sprintf('calibration_actual_s%d.mat',c.sizeId));
else
    t=loger.config('smoke',c.deps.logerRoot);
    t.T_values=c.TLogER; t.dimensions=c.dimsUHD; t.H=c.H;
    t.nCal=c.nCal; t.alpha=c.alpha; t.nRep=1; t.cases=t.cases(1);
    t.estimator=c.rankOptions; t.seedBase=c.seedBase+400000000;
    t.outputDir=fullfile(c.outputDir,'fresh_calibration'); t.verbose=c.verbose;
    t.resume=c.resume; t.calibrationMethods={'actual'}; t.memoryMiB=c.memoryMiB;
    cal=loger.calibrate(t,1,'actual'); cal.origin='fresh_calibration';
end
end
