function validate(c)
%VALIDATE Reject silent model changes and invalid resource/config choices.
assert(iscellstr(c.families) && ~isempty(c.families) && all(ismember(c.families,{'han','uhd'})));
assert(numel(unique(c.families))==numel(c.families));
for n={'nRepHan','nRepUHD','TLogER','H','blockRows','nCal'}
    validateattributes(c.(n{1}),{'numeric'},{'scalar','positive','integer','finite'});
end
assert(c.nRepHan<=100,'logercp:HanSeeds','Historical Han grid has 100 draws per cell.');
assert(c.nRepUHD<10000,'logercp:Seed','UHD rep must be below 10000.');
assert(all(ismember(c.hanT,[100 400 1600])) && all(ismember(c.hanW,4:2:22)));
assert(numel(unique(c.hanT))==numel(c.hanT) && numel(unique(c.hanW))==numel(c.hanW));
validateattributes(c.dimsUHD,{'numeric'},{'vector','integer','>=',2,'finite'});
validateattributes(c.rankGrid,{'numeric'},{'vector','integer','nonnegative','finite'});
assert(numel(unique(c.rankGrid))==numel(c.rankGrid));
assert(numel(c.a)==numel(c.phi) && ~isempty(c.a) && all(c.a>1) && all(abs(c.phi)<1), ...
    'logercp:Target','Primary rank-utility design requires all factors strong.');
assert(numel(c.a)<=min(c.dimsUHD));
assert(max([c.rankGrid c.rankOptions.rbar])<=min(c.dimsUHD));
validateattributes(c.sigma2,{'numeric'},{'scalar','positive','finite'});
validateattributes(c.memoryMiB,{'numeric'},{'scalar','positive','finite'});
validateattributes(c.alpha,{'numeric'},{'scalar','>',0,'<',1,'finite'});
validateattributes(c.seedBase,{'numeric'},{'scalar','integer','nonnegative','<=',2^32-800000000});
validateattributes(c.logPlotFloor,{'numeric'},{'scalar','positive','finite'});
assert(ceil((c.nCal+1)*(1-c.alpha))<=c.nCal);
loger.validate_options(c.rankOptions,c.TLogER);
cpfm.options(c.hanOptions); cpfm.options(c.uhdOptions);
assert(c.uhdOptions.h<c.TLogER+c.H);
assert(~c.hanOptions.recoverSignal && ~c.uhdOptions.recoverSignal, ...
    'logercp:Memory','Do not allocate ambient recovered signals.');
assert(c.hanOptions.h==1,'logercp:HanLag','Historical Han configuration II uses h=1.');
validatestring(c.contractionBackend,{'files','cached'});
if ismember('uhd',c.families) && strcmp(c.contractionBackend,'cached')
    needed=8*((numel(c.dimsUHD)+2)*prod(c.dimsUHD)*(c.TLogER+c.H)+ ...
        4*min(c.blockRows,prod(c.dimsUHD))*(c.TLogER+c.H))/1024^2;
    assert(needed<c.memoryMiB,'logercp:Memory','Cached backend requires %.0f MiB.',needed);
end
validatestring(c.calibrationMode,{'reuse','fresh'});
for f={'retainData','resume','verbose','makePlots'}
    validateattributes(c.(f{1}),{'logical'},{'scalar'});
end
end
