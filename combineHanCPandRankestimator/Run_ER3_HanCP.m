function Run_ER3_HanCP()
% Recompute spectra from same-observation Grams and select actual Han fits.
root=fileparts(mfilename('fullpath'));addpath(fullfile(root,'dependencies'));maxNumCompThreads(4);
p=jsondecode(fileread(fullfile(root,'protocol.json')));z=load(fullfile(root,'inputs','calibration_pools.mat'),'pools');pool=z.pools{2};eta=pool.eta;
assert(pool.T==p.design.T&&numel(eta)==99999);se=sort(eta);xi=se(5000);s500=sort(eta(1:500));xi500=s500(25);oldC=pool.tier(1).logC(1);
cal=struct('erXi',xi,'logC',oldC);historical=struct('erXi',xi500,'logC',oldC);
rankrows=struct([]);paths=struct([]);fits=struct([]);audits=struct([]);timer=tic;
for rep=1:100
 z=load(fullfile(root,'inputs','cp',sprintf('job_%05d.mat',rep)),'result');z=z.result;
 o=loger.options();o.rbar=11;o.eigenMethod='full';sp=loger.spectra_gram(z.Q,prod(p.design.dims),p.design.T,p.design.H,o);sp.lower=sp.lowerMagnitude;
 err=max(abs([sp.upper(:)-z.sp.upper(:);sp.lower(:)-z.sp.lower(:)]));assert(err<1e-8,'Cached spectrum mismatch');
 [er,ep]=scan_method(sp,'er3',1,cal,8,.1);[hist,hp]=scan_method(sp,'er3',1,historical,8,.1);[lg,lp]=scan_method(sp,'loger',1,cal,8,.1);
 assert(er.rHat==hist.rHat,'Historical calibration changes selected rank');
 assert(~er.anyNoPlateau&&~er.anyConfirmedAtCap,'An ER3 branch was capped');
 old=load(fullfile(root,'inputs','original_jobs',sprintf('rep_%04d.mat',rep)),'bundle');old=old.bundle;oldpath=old.rankPaths{1};oldrank=old.rankRecords(strcmp({old.rankRecords.variant},'cal'));
 assert(isequal([lp.rPlus],[oldpath.rPlus])&&isequal([lp.rMinus],[oldpath.rMinus])&&lg.stopLag==oldrank.stopLag&&strcmp(lg.status,oldrank.status));
 for method={'er3','loger'}
  if strcmp(method{1},'er3'),out=er;path=ep;else,out=lg;path=lp;end
  rankrows=[rankrows struct('rep',rep,'seed',z.seed,'method',method{1},'alpha',.05,'rank',out.rHat,'trueRank',3,'correct',out.rHat==3,'stopLag',out.stopLag,'status',out.status,'rPlusStop',out.rPlusStop,'rMinusStop',out.rMinusStop,'anyNoPlateau',out.anyNoPlateau)]; %#ok<AGROW>
  for h=1:24,q=path(h);q.rep=rep;q.method=method{1};paths=[paths q];end %#ok<AGROW>
 end
 for policy={'oracle','er3','loger'}
  if strcmp(policy{1},'oracle'),R=3;elseif strcmp(policy{1},'er3'),R=er.rHat;else,R=lg.rHat;end
  for algorithm={'cpca','hope'}
   f=z.fixedFits([z.fixedFits.fitRank]==R & strcmp({z.fixedFits.algorithm},algorithm{1}));assert(numel(f)==1&&isfinite(f.angle)&&isfinite(f.signalHS));
   original=old.rows([old.rows.fitRank]==R & strcmp({old.rows.algorithm},algorithm{1}) & startsWith({old.rows.policy},'fixed_R'));assert(isequaln(f,original),'Original fit differs');
   if R~=3,assert(f.angle==1);end
   fits=[fits struct('rep',rep,'seed',z.seed,'policy',policy{1},'algorithm',algorithm{1},'fitRank',R,'trueRank',3,'angle',f.angle,'signalHS',f.signalHS,'logAngle',log(max(f.angle,1e-12)),'logSignalHS',log(max(f.signalHS,1e-12)),'status',f.status,'iterations',f.iterations,'converged',f.converged,'iterationLimit',f.iterations>=200,'fitSecondsOriginal',f.fitSeconds,'source','same_observation_original_fixed_rank_fit')]; %#ok<AGROW>
  end
 end
 audits=[audits struct('rep',rep,'seed',z.seed,'maxSpectrumDifference',err,'historicalRankIdentical',er.rHat==hist.rHat,'historicalPathIdentical',isequal([ep.rPlus],[hp.rPlus])&&isequal([ep.rMinus],[hp.rMinus]),'allER3BranchesConfirmedBeforeCap',~er.anyNoPlateau&&~er.anyConfirmedAtCap,'originalLogERPathMatched',true)]; %#ok<AGROW>
 if mod(rep,10)==0,fprintf('ER3_HAN %d/100 elapsed=%.1fs\n',rep,toc(timer));end
end
assert(numel(fits)==600);writetable(struct2table(rankrows),fullfile(root,'results','rank_trials.csv'));writetable(struct2table(paths),fullfile(root,'results','rank_paths.csv'));writetable(struct2table(fits),fullfile(root,'results','fit_trials.csv'));writetable(struct2table(audits),fullfile(root,'validation','spectrum_replay.csv'));
figureRows=fits(~strcmp({fits.policy},'loger'));writetable(struct2table(figureRows),fullfile(root,'results','figure4_data.csv'));
calibration=struct('T',320,'alpha',.05,'m',numel(eta),'orderIndex',5000,'xi',xi,'mHistorical',500,'historicalOrderIndex',25,'xiHistorical',xi500,'logerReferenceC',oldC,'quantile','integer_order_statistic','historicalSelectedRanksIdentical',true);
write_json(fullfile(root,'results','calibration.json'),calibration);write_json(fullfile(root,'validation','matlab_validation.json'),struct('status','PASS','replications',100,'newLagSpectra',2400,'figureRows',numel(figureRows),'allFitRows',numel(fits),'seconds',toc(timer),'maxSpectrumDifference',max([audits.maxSpectrumDifference])));
save(fullfile(root,'results','experiment.mat'),'rankrows','paths','fits','audits','calibration','p','-v7');
fprintf('ER3_HAN_COMPLETE xi=%.12g correct=%d/100\n',xi,sum([rankrows(strcmp({rankrows.method},'er3')).correct]));
end
function write_json(file,s)
f=fopen(file,'w');assert(f>=0);fprintf(f,'%s\n',jsonencode(s,PrettyPrint=true));fclose(f);
end
