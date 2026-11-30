function [maximum,seconds,fallbacks,diagnostics] = calibration_draw(cfg,sizeId,method,b)
%CALIBRATION_DRAW One globally indexed draw, shared by serial and worker runs.
T=cfg.T_values(sizeId); dims=cfg.dimensions(sizeId,:); d=prod(dims);
H=cfg.H; namespace=0;
if strcmp(method,'goe_independent'), namespace=2; end
diagnostics=struct('eigsCount',0,'maxResidual',0,'fallbackReasons','');
    rng(loger.seed_for(cfg.seedBase,namespace,sizeId,0,b),'twister');
    tStart=tic; maximum=0; fallbacks=0;
    if strcmp(method,'actual')
        Q=loger.simulate_gram(dims,T,H,[],[],1,cfg.backend,cfg.memoryMiB);
        s=trace(Q)/(d*(T+H));
    end
    for h=1:H
        if strcmp(method,'actual')
            if s==0, continue; end
            G=loger.build_gh(Q,d,T,h,s);
        else
            Z=randn(T,T); G=(Z+Z.')/sqrt(2*T);
        end
        [up,lo,ei]=loger.edge_eigenvalues(G,1,cfg.estimator);
        maximum=max(maximum,max(loger.log_scores([up(1),lo(1)])));
        fallbacks=fallbacks+double(ei.fallback);
        diagnostics.eigsCount=diagnostics.eigsCount+strcmp(ei.method,'eigs');
        diagnostics.maxResidual=max(diagnostics.maxResidual,ei.maxResidual);
        if ei.fallback
            diagnostics.fallbackReasons=[diagnostics.fallbackReasons,ei.reason,' | ']; %#ok<AGROW>
        end
    end
seconds=toc(tStart);
end
