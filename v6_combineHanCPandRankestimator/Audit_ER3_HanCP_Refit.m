function report = Audit_ER3_HanCP_Refit(rep)
% Regenerate one original ambient sample and refit true and ER3-selected rank.
% The default is the first replication with ER3 rank 5 (replication 5).
root=fileparts(mfilename('fullpath'));addpath(fullfile(root,'dependencies'));
if nargin<1
    ranks=readtable(fullfile(root,'results','rank_trials.csv'),'TextType','string');
    rep=min(ranks.rep(ranks.method=="er3" & ranks.rank==5));
    assert(isscalar(rep)&&isfinite(rep));
end
s=load(fullfile(root,'inputs','original_configuration.mat'));c=s.bundle.cfg;
s=load(fullfile(root,'inputs','original_jobs',sprintf('rep_%04d.mat',rep)));old=s.bundle;
s=load(fullfile(root,'inputs','cp',sprintf('job_%05d.mat',rep)));cached=s.result;
cal=jsondecode(fileread(fullfile(root,'results','calibration.json')));
[selected,~]=scan_method(cached.sp,'er3',1,struct('erXi',cal.xi),8,.1);
maxNumCompThreads(old.threads);
c.outputDir=fullfile(root,'validation',sprintf('refit_rep%04d',rep));
if ~exist(c.outputDir,'dir'),mkdir(c.outputDir);end
job=old.job;total=tic;
fprintf('Regenerating original sample rep=%d seed=%d; threads=%d; ER3 rank=%d\n',rep,job.seed,old.threads,selected.rHat);
D=logercp.make_dataset(c,job);
gramDifference=max(abs(D.Q(:)-cached.Q(:)));
assert(gramDifference<1e-7,'Regenerated Gram differs.');
assert(isequaln(D.truth,cached.truth),'Regenerated latent truth differs.');
o=loger.options();o.rbar=11;o.eigenMethod='full';
sp=loger.spectra_gram(D.Q,D.d,c.TLogER,c.H,o);sp.lower=sp.lowerMagnitude;
[fresh,~]=scan_method(sp,'er3',1,struct('erXi',cal.xi),8,.1);
assert(fresh.rHat==selected.rHat && fresh.stopLag==selected.stopLag);
Q=D.Q;truth=D.truth;dataBlockDigests=D.hashes; %#ok<NASGU>
save(fullfile(c.outputDir,'regenerated_gram_truth.mat'),'Q','truth','dataBlockDigests','sp','job','gramDifference','-v7');
fprintf('Same sample verified; Gram max difference %.3g. Starting shared rank-six cPCA.\n',gramDifference);
t=tic;c0=logercp.stream_cpca(D,6,c.uhdOptions,c.memoryMiB);initSeconds=toc(t);
D=logercp.cache_dataset(D,c.contractionBackend,c.memoryMiB);
rows=struct([]);models=cell(2,2);ranks=[3 selected.rHat];
for ri=1:2
    r=ranks(ri);A=cellfun(@(x)x(:,1:r),c0.A,'UniformOutput',false);B=cell(size(A));nf=0;mg=Inf;
    for k=1:numel(A)
        [B{k},g]=cpfm.dual(A{k},c.uhdOptions.gramFloor);nf=nf+g.nFloored;mg=min(mg,g.minEigenvalue);
    end
    fit=struct('A',{A},'scores',logercp.stream_scores(D,B),'nFloored',nf,'minGramEigenvalue',mg);
    for alg=1:2
        if alg==1,name='cpca';else,name='hope';fit=logercp.stream_hope(D,A,c.uhdOptions);end
        models{ri,alg}=fit;
        loss=logercp.hs_errors(fit.A,fit.scores,D.truth,c.uhdOptions.h);
        previous=old.rows(strcmp({old.rows.policy},sprintf('fixed_R%d',r)) & strcmp({old.rows.algorithm},name));
        differences=[];
        for metric={'angle','signalHS','covHS','lagHS'}
            m=metric{1};differences(end+1)=abs(loss.(m)-previous.(m)); %#ok<AGROW>
            assert(differences(end)<=1e-6*max(1,abs(previous.(m))),'Refit loss mismatch.');
        end
        iterations=NaN;converged=NaN;
        if alg==2
            iterations=fit.iterations;converged=fit.converged;
            assert(iterations==previous.iterations && converged==previous.converged);
        end
        rows=[rows struct('rep',rep,'seed',job.seed,'rank',r,'algorithm',name, ...
            'maxErrorDifference',max(differences),'angle',loss.angle,'savedAngle',previous.angle, ...
            'signalHS',loss.signalHS,'savedSignalHS',previous.signalHS, ...
            'iterations',iterations,'converged',converged,'passed',true)]; %#ok<AGROW>
        fprintf('rep%d %s R%d: HS %.12g; max diff %.3g; iterations %g\n',rep,name,r,loss.signalHS,max(differences),iterations);
    end
end
report=struct2table(rows);elapsed=toc(total);
writetable(report,fullfile(c.outputDir,'refit_comparison.csv'));
save(fullfile(c.outputDir,'refitted_models.mat'),'models','report','initSeconds','elapsed','c','job','gramDifference','selected','-v7.3');
% Only delete newly generated block files in this audit's output folder.
assert(startsWith(D.folder,fullfile(root,'validation')));
disk=load(fullfile(D.folder,'dataset.mat'));logercp.cleanup_dataset(disk.bundle);
fprintf('FRESH_REFIT_PASS rep%d completed in %.1fs; temporary data blocks removed.\n',rep,elapsed);
end
