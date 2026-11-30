function validate_config(cfg)
%VALIDATE_CONFIG Check dimensions, calibration budgets and fixed branch bounds.
validateattributes(cfg.T_values,{'numeric'},{'vector','integer','>=',2,'finite'});
validateattributes(cfg.dimensions,{'numeric'},{'2d','nonempty','integer','positive','finite'});
if size(cfg.dimensions,1)~=numel(cfg.T_values), error('loger:Design','One dimensions row is required per T.'); end
for v={'H','nRep','nCal','checkpointEvery'}
    validateattributes(cfg.(v{1}),{'numeric'},{'scalar','integer','positive','finite'});
end
validateattributes(cfg.sigma2,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(cfg.memoryMiB,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(cfg.alpha,{'numeric'},{'scalar','real','finite','>',0,'<',1});
validateattributes(cfg.seedBase,{'numeric'},{'scalar','integer','>=',0,'<=',2^32-1-300000000});
if numel(cfg.T_values)>99 || numel(cfg.cases)>99 || cfg.nRep>9999 || cfg.nCal>9999
    error('loger:SeedDesign','Design exceeds the collision-free seed index ranges.');
end
if ceil((cfg.nCal+1)*(1-cfg.alpha))>cfg.nCal
    error('loger:TooFewCalibration','Increase nCal for the requested alpha.');
end
if isempty(cfg.cases), error('loger:NoCases','At least one case is required.'); end
if numel(unique({cfg.cases.name}))~=numel(cfg.cases), error('loger:CaseName','Use unique case names.'); end
for j=1:numel(cfg.T_values)
    loger.validate_options(cfg.estimator,cfg.T_values(j));
    if prod(cfg.dimensions(j,:))>flintmax, error('loger:DimensionOverflow','d exceeds flintmax.'); end
end
for c=1:numel(cfg.cases)
    a=cfg.cases(c).a; phi=cfg.cases(c).phi;
    if ~isnumeric(a) || ~isreal(a) || any(~isfinite(a(:))) || any(a(:)<=0) || ...
            ~isnumeric(phi) || ~isreal(phi) || any(~isfinite(phi(:))) || ...
            numel(a)~=numel(phi) || any(abs(phi(:))>=1)
        error('loger:Case','Invalid strength or AR parameters.');
    end
    if numel(a)>cfg.estimator.rbar || any(cfg.dimensions(:)<numel(a))
        error('loger:RankBound','Increase rbar or the mode dimensions.');
    end
end
for pair={{'calibrationMethods',{'actual','goe_independent'}},{'ridgeVariants',{'cal','infl'}}}
    p=pair{1}; values=cfg.(p{1});
    if ~iscellstr(values) || isempty(values) || ~all(ismember(values,p{2})) || numel(unique(values))~=numel(values)
        error('loger:Methods','Invalid or repeated method/variant.');
    end
end
for flag={'resume','verbose','saveSpectra'}
    validateattributes(cfg.(flag{1}),{'logical'},{'scalar'});
end
validatestring(cfg.backend,{'bartlett_exact','direct'});
if ~(ischar(cfg.outputDir)&&isrow(cfg.outputDir)&&~isempty(cfg.outputDir))
    error('loger:OutputPath','outputDir must be a nonempty character row.');
end
end
