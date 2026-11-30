function report = diagnose_rank_sweep(outputDir)
%DIAGNOSE_RANK_SWEEP Read saved jobs; regenerate only small latent AR paths.
% Does not refit CP models, read large Y blocks, or change running experiments.
% All completed jobs are frozen at entry. Partial results are explicitly marked.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root);
deps=Setup_LogER_CP();
if nargin<1
    outputDir=fullfile(root,'validation','rank_sweep_diagnosis',datestr(now,'yyyymmdd_HHMMSS'));
end
assert(~exist(outputDir,'dir'),'Use a new output directory for each snapshot.');
mkdir(outputDir);
designs={'uhd','uhd_positive_ar'}; snapshots=cell(1,2);
for j=1:2
    folder=fullfile(root,'results',designs{j});
    snapshots{j}=[dir(fullfile(folder,'jobs','*.mat')); ...
        dir(fullfile(folder,'work_units','unit_*','jobs','*.mat'))];
end
rows=struct([]); rankRows=struct([]); latent=struct([]); counts=zeros(2,2);
old=rng; restore=onCleanup(@()rng(old)); %#ok<NASGU>
for j=1:2
    name=designs{j}; c=logercp.config('uhd',deps);
    if j==2, c.phi=[.65 .55 .45]; c.uhdOptions.h=1; end
    allJobs=logercp.jobs(c); seen=false(1,c.nRepUHD);
    for f=1:numel(snapshots{j})
        file=snapshots{j}(f); s=load(fullfile(file.folder,file.name),'bundle'); b=s.bundle;
        rep=b.job.rep;
        % Merged copies are identical to the worker source; use one per rep.
        if seen(rep), continue; end
        seen(rep)=true;
        for i=1:numel(b.rows)
            x=b.rows(i); x.design=name;
            assert(x.seed==allJobs(rep).seed && x.trueRank==3 && x.fitLag==c.uhdOptions.h);
            rows=append(rows,x);
        end
        for i=1:numel(b.rankRecords)
            x=b.rankRecords(i); x.design=name; rankRows=append(rankRows,x);
        end
    end
    counts(j,1)=sum(seen); p=find(~seen,1)-1;
    if isempty(p), p=c.nRepUHD; end
    counts(j,2)=p;
    % Exact RNG order of make_dataset up to the end of the factor generation.
    % No noise blocks, estimates, or outcomes are regenerated.
    for rep=1:c.nRepUHD
        rng(allJobs(rep).seed,'twister');
        [A,~]=cpfm.generate_loadings(c.dimsUHD,3,0); %#ok<ASGLU>
        F=loger.factors(c.TLogER+c.H,c.phi);
        w=sqrt(sqrt(2)*c.sigma2*c.a(:))*(prod(c.dimsUHD)/c.TLogER)^.25;
        S=w.*F; L=cpfm.sym_lag(S,c.uhdOptions.h);
        v=eig(L); pop=w.^2.*c.phi(:).^c.uhdOptions.h;
        x=struct('design',name,'rep',rep,'seed',allJobs(rep).seed, ...
            'fitSaved',seen(rep),'inCompletePrefix',rep<=p,'lag',c.uhdOptions.h, ...
            'sampleLag1',L(1,1),'sampleLag2',L(2,2),'sampleLag3',L(3,3), ...
            'sampleMinEigenvalue',min(v),'populationLag1',pop(1), ...
            'populationLag2',pop(2),'populationLag3',pop(3));
        latent=append(latent,x);
    end
end
R=struct2table(rows); Q=struct2table(rankRows); L=struct2table(latent);
writetable(R,fullfile(outputDir,'fit_snapshot.csv'));
writetable(Q,fullfile(outputDir,'rank_snapshot.csv'));
writetable(L,fullfile(outputDir,'latent_lag_all100.csv'));
summary=struct([]); rankSummary=struct([]);
for j=1:2
    for prefixOnly=[false true]
        tag='all_saved'; if prefixOnly, tag='complete_prefix'; end
        keep=strcmp(R.design,designs{j}); kq=strcmp(Q.design,designs{j});
        if prefixOnly, keep=keep & R.rep<=counts(j,2); kq=kq & Q.rep<=counts(j,2); end
        for alg={'cpca','hope'}
            for r=1:6
                x=R(keep & strcmp(R.algorithm,alg{1}) & strcmp(R.policy,sprintf('fixed_R%d',r)),:);
                z=struct('design',designs{j},'scope',tag,'algorithm',alg{1},'rank',r, ...
                    'N',height(x),'failedN',sum(strcmp(x.status,'failed')), ...
                    'nonconvergedN',sum(strcmp(x.status,'nonconverged')), ...
                    'meanSignalHS',mean(x.signalHS),'signalMCSE',std(x.signalHS)/sqrt(height(x)), ...
                    'meanCovHS',mean(x.covHS),'covMCSE',std(x.covHS)/sqrt(height(x)), ...
                    'medianAngle',median(x.angleMatched),'medianIterations',median(x.iterations), ...
                    'flooredFitN',sum(x.nFloored>0),'maxEigenResidual',max(x.eigResidual));
                summary=append(summary,z);
            end
        end
        for variant={'cal','infl'}
            x=Q(kq & strcmp(Q.variant,variant{1}),:);
            z=struct('design',designs{j},'scope',tag,'variant',variant{1}, ...
                'N',height(x),'correctN',sum(x.correct),'accuracy',mean(x.correct));
            rankSummary=append(rankSummary,z);
        end
    end
end
summary=struct2table(summary); rankSummary=struct2table(rankSummary);
writetable(summary,fullfile(outputDir,'summary.csv'));
writetable(rankSummary,fullfile(outputDir,'rank_summary.csv'));
% Compare metrics on the complete prefix, avoiding completion-time selection.
fig=figure('Visible','off','Color','w','Position',[40 40 1120 450]);
for m=1:2
    ax=subplot(1,2,m); hold(ax,'on');
    metrics={'meanSignalHS','meanCovHS'}; ses={'signalMCSE','covMCSE'};
    labels={'Signal HS RMSE (Eq.31 per time)','Covariance HS (Eq.30)'};
    for j=1:2
        x=summary(strcmp(summary.design,designs{j}) & strcmp(summary.scope,'complete_prefix') ...
            & strcmp(summary.algorithm,'hope'),:);
        errorbar(ax,x.rank,x.(metrics{m}),x.(ses{m}),'-o','LineWidth',1.5, ...
            'DisplayName',sprintf('%s, prefix N=%d/100',strrep(designs{j},'_',' '),counts(j,2)));
    end
    xline(ax,3,':','True rank','HandleVisibility','off'); set(ax,'YScale','log','XTick',1:6);
    xlabel(ax,'Prespecified rank R'); ylabel(ax,labels{m}); grid(ax,'on'); legend(ax,'Location','best');
end
annotation(fig,'textbox',[.02 .002 .96 .04],'String', ...
    'Saved-data snapshot; partial positive-AR results; finite nonconverged fits retained; error bars = 1 MCSE', ...
    'EdgeColor','none','FontSize',9);
exportgraphics(fig,fullfile(outputDir,'rank_sweep_diagnostic.png'),'Resolution',160);
exportgraphics(fig,fullfile(outputDir,'rank_sweep_diagnostic.pdf'),'ContentType','vector'); close(fig);
report=struct('createdAt',datestr(now,30),'matlabVersion',version,'designs',{designs}, ...
    'countsSavedAndPrefix',counts,'summary',summary,'rankSummary',rankSummary,'latent',L);
save(fullfile(outputDir,'diagnosis.mat'),'report');
disp(summary(strcmp(summary.algorithm,'hope') & strcmp(summary.scope,'all_saved'),:));
disp(rankSummary);
for j=1:2
    x=L(strcmp(L.design,designs{j}),:);
    fprintf('%s: negative factor-3 sample lag %d/100; nonpositive min signal-lag eigenvalue %d/100\n', ...
        designs{j},sum(x.sampleLag3<=0),sum(x.sampleMinEigenvalue<=0));
end
fprintf('Diagnostic output: %s\n',outputDir);
end
function x=append(x,y)
if isempty(x), x=y; else, x(end+1)=y; end
end
