function [records,paths,sp] = data_rep(cfg,s,c,rep,calibrations)
%DATA_REP One globally indexed sample and all same-data comparisons.
T=cfg.T_values(s); dims=cfg.dimensions(s,:); d=prod(dims);
design=cfg.cases(c); group=sprintf('%d.%d',c,s);
audit=loger.theory_path(design.a,design.phi,cfg.H,cfg.estimator.pairTol);
seed=loger.seed_for(cfg.seedBase,1,s,c,rep); rng(seed,'twister'); tStart=tic;
            beta=sqrt(sqrt(2)*cfg.sigma2*design.a);
            [Q,info]=loger.simulate_gram(dims,T,cfg.H,beta,design.phi, ...
                cfg.sigma2,cfg.backend,cfg.memoryMiB);
            generationSeconds=toc(tStart);
            sp=loger.spectra_gram(Q,d,T,cfg.H,cfg.estimator);
            records={}; paths={};
            for m=1:numel(calibrations)
                cal=calibrations{m};
                for v=1:numel(cfg.ridgeVariants)
                    variant=cfg.ridgeVariants{v};
                    if strcmp(variant,'cal'), cT=cal.cCal; else, cT=cal.cInfl; end
                    [out,path]=loger.scan_spectra(sp,cT,cfg.estimator);
                    row=out; row.group=group; row.caseName=design.name; row.category=design.category;
                    row.sizeId=s; row.rep=rep; row.seed=seed; row.T=T; row.d=d;
                    row.rStrong=audit.rStrong; row.rTotal=audit.rTotal;
                    row.calibration=cal.method; row.variant=variant;
                    row.correct=out.rs==audit.rStrong;
                    row.under=out.rs<audit.rStrong; row.over=out.rs>audit.rStrong;
                    row.allBranchesCorrect=all([path.rPlus]==[audit.path.rPlus]) && ...
                        all([path.rMinus]==[audit.path.rMinus]);
                    row.identificationSatisfied=audit.identificationSatisfied;
                    row.generationSeconds=generationSeconds; row.backend=info.backend;
                    records{end+1}=row; %#ok<AGROW>
                    paths{end+1}=struct('group',group,'rep',rep,'calibration',cal.method, ...
                        'variant',variant,'path',path); %#ok<AGROW>
                end
            end
records=[records{:}]; paths=[paths{:}];
end
