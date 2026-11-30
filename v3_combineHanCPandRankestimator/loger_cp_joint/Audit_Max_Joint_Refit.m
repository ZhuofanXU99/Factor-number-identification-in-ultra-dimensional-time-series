function report = Audit_Max_Joint_Refit(rep)
%AUDIT_MAX_JOINT_REFIT Regenerate ambient data and refit R=2,3 from old seeds.
% Keep the original rank-six cPCA initialization and original thread count.
root=fileparts(mfilename('fullpath')); addpath(root); Setup_LogER_CP(); base=fileparts(fileparts(root));
src=fullfile(base,'v2_combineHanCPandRankestimator','loger_cp_joint','results','uhd_positive_ar');
s=load(fullfile(src,'configuration.mat')); meta=s.bundle; c=meta.cfg;
old=load(fullfile(src,'jobs',sprintf('uhd_s2_rep%04d.mat',rep))); old=old.bundle;
maxNumCompThreads(old.threads); fprintf('rep %d: original threads=%d\n',rep,old.threads);
c.outputDir=fullfile(root,'validation',sprintf('refit_rep%04d_max_v3',rep));
if ~exist(c.outputDir,'dir'), mkdir(c.outputDir); end
job=old.job; total=tic; D=logercp.make_dataset(c,job);
sp=loger.spectra_gram(D.Q,D.d,c.TLogER,c.H,c.rankOptions);
for v=1:2
 rr=old.rankRecords(v); p=old.rankPaths{v}; o=c.rankOptions; o.rank_aggregation='max';
 [a,path]=loger.scan_spectra(sp,rr.cT,o);
 assert(isequal([path.rPlus],[p.rPlus]) && isequal([path.rMinus],[p.rMinus]));
 assert(a.stopLag==rr.stopLag && strcmp(a.status,rr.status) && abs(a.sigma2hat-rr.sigma2hat)<1e-12);
 assert(a.rs==loger.aggregate_branches(p(rr.stopLag).rPlus,p(rr.stopLag).rMinus,'max'));
end
Q=D.Q; truth=D.truth; dataBlockDigests=D.hashes; %#ok<NASGU>
save(fullfile(c.outputDir,'regenerated_gram_truth_max_v3.mat'),'Q','truth','dataBlockDigests','sp','job','-v7.3');
t=tic; c0=logercp.stream_cpca(D,6,c.uhdOptions,c.memoryMiB); initSeconds=toc(t);
D=logercp.cache_dataset(D,c.contractionBackend,c.memoryMiB); rows={}; models=cell(2,2);
for r=[2 3]
 A=cellfun(@(x)x(:,1:r),c0.A,'UniformOutput',false); B=cell(size(A)); nf=0; mg=Inf;
 for k=1:numel(A)
  [B{k},g]=cpfm.dual(A{k},c.uhdOptions.gramFloor); nf=nf+g.nFloored; mg=min(mg,g.minEigenvalue);
 end
 fit=struct('A',{A},'scores',logercp.stream_scores(D,B),'nFloored',nf,'minGramEigenvalue',mg);
 for alg=1:2
  if alg==1, name='cpca'; else, name='hope'; fit=logercp.stream_hope(D,A,c.uhdOptions); end
  models{r-1,alg}=fit;
  loss=logercp.hs_errors(fit.A,fit.scores,D.truth,c.uhdOptions.h);
  previous=old.rows(strcmp({old.rows.policy},sprintf('fixed_R%d',r)) & strcmp({old.rows.algorithm},name));
  differences=[];
  for metric={'angle','signalHS','covHS','lagHS'}
   m=metric{1}; differences(end+1)=abs(loss.(m)-previous.(m)); %#ok<AGROW>
   assert(differences(end)<=1e-6*max(1,abs(previous.(m))),'Refit error mismatch.');
  end
  iterations=NaN; converged=NaN;
  if alg==2
   iterations=fit.iterations; converged=fit.converged;
   assert(iterations==previous.iterations && converged==previous.converged);
  end
  rows{end+1}=struct('rep',rep,'seed',job.seed,'rank',r,'algorithm',name,'max_error_difference',max(differences), ...
   'signalHS',loss.signalHS,'saved_signalHS',previous.signalHS,'iterations',iterations,'converged',converged,'passed',true); %#ok<AGROW>
  fprintf('rep%d %s R%d: HS %.12g; max diff %.3g; iterations %g\n',rep,name,r,loss.signalHS,max(differences),iterations);
 end
end
report=struct2table([rows{:}]); elapsed=toc(total);
writetable(report,fullfile(c.outputDir,'refit_comparison_max_v3.csv'));
save(fullfile(c.outputDir,'refitted_models_max_v3.mat'),'models','report','initSeconds','elapsed','c','job','-v7.3');
disk=load(fullfile(D.folder,'dataset.mat')); logercp.cleanup_dataset(disk.bundle); fprintf('refit rep%d complete in %.1fs\n',rep,elapsed);
end
