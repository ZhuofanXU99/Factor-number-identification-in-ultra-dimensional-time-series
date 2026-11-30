function Merge_LogER_WorkUnits(outputDir,phase)
%MERGE_LOGER_WORKUNITS Verify disjoint complete coverage, then standard resume.
S=load(fullfile(outputDir,'configuration.mat'),'bundle'); cfg=S.bundle.cfg;
signature=loger.run_signature(cfg); assert(isequaln(signature,S.bundle.signature));
files=dir(fullfile(outputDir,'work_units',phase,'*.mat'));
units=cell(1,numel(files));
for j=1:numel(files)
    U=load(fullfile(files(j).folder,files(j).name),'bundle'); units{j}=U.bundle;
    assert(isequaln(units{j}.signature,signature));
    assert(all(units{j}.done(units{j}.first:units{j}.last)));
    outside=setdiff(1:numel(units{j}.done),units{j}.first:units{j}.last);
    assert(~any(units{j}.done(outside)));
end
for s=1:numel(cfg.T_values)
    if strcmp(phase,'calibration'), groups=numel(cfg.calibrationMethods); else, groups=numel(cfg.cases); end
    for g=1:groups
        if strcmp(phase,'calibration')
            method=cfg.calibrationMethods{g}; B=cfg.nCal; coverage=zeros(1,B);
            bundle=struct('signature',signature,'method',method,'sizeId',s, ...
                'M',NaN(B,1),'seconds',zeros(B,1),'fallbacks',zeros(B,1), ...
                'diagnostics',{cell(B,1)});
            fields={'M','seconds','fallbacks','diagnostics'};
            filename=sprintf('calibration_%s_s%d.mat',method,s);
        else
            B=cfg.nRep; coverage=zeros(1,B);
            bundle=struct('signature',signature,'caseId',g,'sizeId',s,'done',false(1,B), ...
                'records',{cell(1,B)},'paths',{cell(1,B)},'spectra',{cell(1,B)});
            fields={'done','records','paths','spectra'}; filename=sprintf('data_c%d_s%d.mat',g,s);
        end
        for j=1:numel(units)
            u=units{j}; if u.sizeId~=s, continue; end
            if strcmp(phase,'calibration')
                if ~strcmp(u.method,method), continue; end
            elseif u.caseId~=g, continue;
            end
            ids=u.first:u.last; coverage(ids)=coverage(ids)+1;
            for k=1:numel(fields), f=fields{k}; bundle.(f)(ids)=u.(f)(ids); end
        end
        assert(all(coverage==1),'loger:WorkCoverage','Missing or overlapping work units.');
        loger.save_atomic(fullfile(outputDir,filename),bundle);
        if strcmp(phase,'calibration'), loger.calibrate(cfg,s,method); end
    end
end
fprintf('Verified and merged complete %s coverage.\n',phase);
end
