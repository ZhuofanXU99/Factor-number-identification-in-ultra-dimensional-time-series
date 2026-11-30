function report = Audit_Max_Regeneration()
%AUDIT_MAX_REGENERATION Recreate archived data from its original MATLAB RNG.
root=fileparts(mfilename('fullpath')); base=fileparts(fileparts(root));
legacy=fullfile(base,'v2_rankestimator','loger_project'); rows={};
for profile={'paper','stress'}
 src=fullfile(legacy,'results',[profile{1},'_codex_v1']); s=load(fullfile(src,'configuration.mat')); c=s.bundle.cfg;
 for sizeId=1:numel(c.T_values)
  for caseId=1:numel(c.cases)
   old=load(fullfile(src,sprintf('data_c%d_s%d.mat',caseId,sizeId))); b=old.bundle;
   selected=1;
   % Include a terminal-unequal draw if one exists in this cell.
   for rep=1:c.nRep
    r=b.records{rep}(1); p=b.paths{rep}(1).path; stop=p(r.stopLag);
    if strcmp(r.status,'terminal') && stop.rPlus~=stop.rMinus, selected=unique([1 rep]); break; end
   end
   calibrations={};
   for method=c.calibrationMethods
    t=load(fullfile(src,sprintf('calibration_%s_s%d.mat',method{1},sizeId))); calibrations{end+1}=t.bundle.cal; %#ok<AGROW>
   end
   for rep=selected
    cfg=c; cfg.estimator.rank_aggregation='max'; timer=tic;
    [rr,pp,sp]=loger.data_rep(cfg,sizeId,caseId,rep,calibrations); oldR=b.records{rep}; oldP=b.paths{rep};
    maxRatioDifference=0;
    for k=1:numel(rr)
     p=pp(k).path; q=oldP(k).path;
     assert(isequal([p.rPlus],[q.rPlus]) && isequal([p.rMinus],[q.rMinus]));
     assert(rr(k).stopLag==oldR(k).stopLag && strcmp(rr(k).status,oldR(k).status));
     expected=loger.replay_path(q,oldR(k),cfg.estimator.rbar,cfg.estimator.pairTol,'max');
     assert(rr(k).rs==expected.rs && abs(rr(k).sigma2hat-oldR(k).sigma2hat)<1e-12);
     d=max(abs([[p.ratiosPlus]-[q.ratiosPlus],[p.ratiosMinus]-[q.ratiosMinus]]));
     assert(d<1e-7); maxRatioDifference=max(maxRatioDifference,d);
     for mode={'min','avgceil'}
      opts=cfg.estimator; opts.rank_aggregation=mode{1}; [other,path]=loger.scan_spectra(sp,rr(k).cT,opts);
      assert(isequaln(path,p));
      assert(other.rs==loger.aggregate_branches(expected.count_plus,expected.count_minus,mode{1}));
     end
    end
    row=struct('profile',profile{1},'sizeId',sizeId,'caseId',caseId,'rep',rep, ...
      'data_seed',rr(1).seed,'max_ratio_difference',maxRatioDifference,'seconds',toc(timer),'passed',true);
    rows{end+1}=row; fprintf('Regenerated %s s%d c%d rep%d: PASS\n',profile{1},sizeId,caseId,rep); %#ok<AGROW>
   end
  end
 end
end
report=struct2table([rows{:}]); writetable(report,fullfile(root,'validation','regeneration_max_v3.csv'));
end
