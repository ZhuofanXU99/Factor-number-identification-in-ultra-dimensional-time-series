function files = Plot_LogER_Results(outputDir)
%PLOT_LOGER_RESULTS Rebuild publication figures from completed native results.
% No arguments: plot both paper_codex_v1 and stress_codex_v1.
% Accuracy bars are pointwise 95% Wilson intervals, conditional on calibration.
root=fileparts(mfilename('fullpath'));
if nargin==0
    files=[Plot_LogER_Results(fullfile(root,'results','paper_codex_v1')), ...
        Plot_LogER_Results(fullfile(root,'results','stress_codex_v1'))];
    return;
end
S=load(fullfile(outputDir,'experiment_results.mat'),'bundle'); result=S.bundle;
cfg=result.cfg; tab=struct2table(result.summary,'AsArray',true);
folder=fullfile(outputDir,'figures'); if ~exist(folder,'dir'), mkdir(folder); end
colors=[0,.40,.68;.88,.36,.06;.05,.57,.35;.63,.29,.65];
files={};
tab.accuracyWilsonLower=zeros(height(tab),1); tab.accuracyWilsonUpper=zeros(height(tab),1);
for j=1:height(tab)
    [tab.accuracyWilsonLower(j),tab.accuracyWilsonUpper(j)]=wilson(tab.accuracy(j),tab.N(j));
end
writetable(tab,fullfile(folder,'plot_summary_with_wilson.csv'));
if strcmp(cfg.profile,'paper')
    f=newFigure(1400,480); layout=tiledlayout(f,1,3,'TileSpacing','loose','Padding','loose');
    for c=1:3
        ax=nexttile(layout); hold(ax,'on');
        for v=1:2
            variants={'cal','infl'}; x=tab(strcmp(tab.caseName,cfg.cases(c).name) & strcmp(tab.variant,variants{v}),:);
            x=sortrows(x,'T'); drawRate(ax,x.T,x.accuracy,x.N,colors(v,:),variants{v});
        end
        title(ax,strrep(cfg.cases(c).name,'_',' ')); ylabel(ax,'Accuracy');
        set(ax,'XScale','log','XTick',cfg.T_values); xlim(ax,[140,1460]); xlabel(ax,'T'); ylim(ax,[0,1.03]); grid(ax,'on');
        if c==1, legend(ax,'Box','off','Location','southeast'); end
    end
    title(layout,sprintf('Paper design: actual-noise calibration, B=%d, N=%d per case and T',cfg.nCal,cfg.nRep));
    subtitle(layout,'Pointwise 95% Wilson intervals, conditional on the shared calibration at each T');
    files=[files,saveFigure(f,folder,'paper_accuracy')];
    f=newFigure(1400,1080); layout=tiledlayout(f,3,3,'TileSpacing','loose','Padding','loose');
    for c=1:3
        for metric=1:3
            ax=nexttile(layout); hold(ax,'on');
            for v=1:2
                variants={'cal','infl'}; variant=variants{v};
                x=tab(strcmp(tab.caseName,cfg.cases(c).name) & strcmp(tab.variant,variant),:); x=sortrows(x,'T');
                if metric==1
                    plot(ax,x.T,x.underRate,'-o','Color',colors(v,:),'LineWidth',1.5,'DisplayName',[variant,' under']);
                    plot(ax,x.T,x.overRate,'--s','Color',colors(v,:),'LineWidth',1.5,'DisplayName',[variant,' over']);
                    ylabel(ax,'Error proportion'); ylim(ax,[0,1]);
                elseif metric==2
                    plot(ax,x.T,x.acceptedRate,'-o','Color',colors(v,:),'LineWidth',1.5,'DisplayName',[variant,' accepted']);
                    plot(ax,x.T,x.terminalRate,'--s','Color',colors(v,:),'LineWidth',1.5,'DisplayName',[variant,' terminal']);
                    ylabel(ax,'Status proportion'); ylim(ax,[0,1]);
                else
                    errorbar(ax,x.T,x.meanStop,x.sdStop./sqrt(x.N),'-o','Color',colors(v,:), ...
                        'LineWidth',1.5,'DisplayName',variant); ylabel(ax,'Mean stopping lag'); ylim(ax,[0,25]);
                end
            end
            title(ax,strrep(cfg.cases(c).name,'_',' ')); set(ax,'XScale','log','XTick',cfg.T_values); xlim(ax,[140,1460]);
            xlabel(ax,'T'); grid(ax,'on'); if c==1
                if metric==1, loc='northwest'; elseif metric==2, loc='southwest'; else, loc='northeast'; end
                legend(ax,'Box','off','Location',loc,'FontSize',9);
            end
        end
    end
    title(layout,'Paper diagnostics: all data replicates, including terminal returns');
    subtitle(layout,sprintf('Actual calibration; H=%d, pair tolerance=%.2f, N=%d; stop bars are one conditional MCSE',cfg.H,cfg.estimator.pairTol,cfg.nRep));
    files=[files,saveFigure(f,folder,'paper_diagnostics')];
elseif strcmp(cfg.profile,'stress')
    methods={'actual','actual','goe_independent','goe_independent'};
    variants={'cal','infl','cal','infl'}; labels={'actual / cal','actual / infl','GOE / cal','GOE / infl'};
    f=newFigure(1450,900); layout=tiledlayout(f,2,3,'TileSpacing','loose','Padding','loose');
    for c=1:numel(cfg.cases)
        ax=nexttile(layout); hold(ax,'on');
        for v=1:4
            x=tab(strcmp(tab.caseName,cfg.cases(c).name) & strcmp(tab.calibration,methods{v}) & strcmp(tab.variant,variants{v}),:);
            x=sortrows(x,'T'); drawRate(ax,(1:height(x))'+(v-2.5)*.08,x.accuracy,x.N,colors(v,:),labels{v});
        end
        title(ax,strrep(cfg.cases(c).name,'_',' ')); ylabel(ax,'Accuracy');
        set(ax,'XTick',1:numel(cfg.T_values),'XTickLabel',cfg.T_values); xlim(ax,[.65,2.35]); ylim(ax,[0,1.03]); xlabel(ax,'T'); grid(ax,'on');
        if c==1, legend(ax,'Box','off','Location','southwest','FontSize',9); end
    end
    ax=nexttile(layout); axis(ax,'off');
    text(ax,0,1,{'N0: matching pure noise','W0: subcritical weak factors', ...
        'W1: population identification fails','S1: unequal signal strengths', ...
        'S2: near-boundary; identification fails','','GOE uses independent lags:', ...
        'a model-mismatched comparison.','','Wilson intervals condition on', ...
        'the calibration batch.'},'VerticalAlignment','top','FontSize',12,'Interpreter','none');
    title(layout,sprintf('Stress design: N=%d, B=%d, H=%d; pointwise 95%% Wilson intervals',cfg.nRep,cfg.nCal,cfg.H));
    files=[files,saveFigure(f,folder,'stress_accuracy')];
    f=newFigure(1100,490); layout=tiledlayout(f,1,2,'TileSpacing','loose','Padding','loose');
    for metric=1:2
        ax=nexttile(layout); hold(ax,'on');
        for v=1:4
            x=tab(strcmp(tab.caseName,'N0_pure_noise') & strcmp(tab.calibration,methods{v}) & strcmp(tab.variant,variants{v}),:);
            x=sortrows(x,'T'); rate=x.anyGateOpenRate;
            if metric==2, rate=x.overRate; end
            drawRate(ax,(1:height(x))'+(v-2.5)*.08,rate,x.N,colors(v,:),labels{v});
        end
        set(ax,'XTick',1:numel(cfg.T_values),'XTickLabel',cfg.T_values); xlim(ax,[.65,2.35]); xlabel(ax,'T');
        grid(ax,'on'); ylim(ax,[0,.25]); ylabel(ax,'Proportion');
        if metric==1
            title(ax,'Any gate opens across all 24 lags');
            yline(ax,cfg.alpha,':','alpha = 0.05','HandleVisibility','off'); legend(ax,'Box','off','Location','northwest','FontSize',9);
        else
            title(ax,'Final estimate is positive');
        end
    end
    title(layout,'Pure noise: full-scan gate event and final positive rank are different events');
    subtitle(layout,'Pointwise conditional Wilson intervals; 0.05 is an unconditional matching-model reference');
    files=[files,saveFigure(f,folder,'stress_noise_events')];
else
    error('loger:PlotProfile','Only paper and stress profiles have publication plots.');
end
fid=fopen(fullfile(folder,'FIGURE_NOTES.txt'),'w'); clean=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'Source: %s\nMATLAB: %s\nN=%d B=%d H=%d alpha=%.4f\n',outputDir,version,cfg.nRep,cfg.nCal,cfg.H,cfg.alpha);
fprintf(fid,'Accuracy/event intervals: pointwise 95%% Wilson, z=1.959963984540054.\n');
fprintf(fid,'All intervals and MCSEs condition on one shared calibration per size/method.\n');
fprintf(fid,'Mean stop bars: one sample-SD/sqrt(N) MCSE, not 95%% confidence intervals.\n');
fprintf(fid,'No trials excluded. GOE independent lags are a model-mismatched comparison.\n');
fprintf(fid,'W1 and S2 violate the stated population pairing identification condition.\n');
fprintf('Saved figures in %s\n',folder);
end

function f=newFigure(w,h)
f=figure('Visible','off','Color','white','Position',[50,50,w,h]);
set(f,'DefaultAxesFontSize',11,'DefaultAxesFontName','DejaVu Sans');
end

function drawRate(ax,x,p,n,color,label)
[lo,hi]=wilson(p,n);
style='-o'; markerSize=6;
if endsWith(label,'infl'), style='--s'; markerSize=4; end
errorbar(ax,x,p,p-lo,hi-p,style,'LineWidth',1.6,'Color',color, ...
    'MarkerFaceColor',color,'MarkerSize',markerSize,'CapSize',6,'DisplayName',label);
end

function [lo,hi]=wilson(p,n)
z=1.959963984540054; den=1+z^2./n;
center=(p+z^2./(2*n))./den;
half=z*sqrt(p.*(1-p)./n+z^2./(4*n.^2))./den;
lo=max(0,center-half); hi=min(1,center+half);
end

function files=saveFigure(f,folder,name)
drawnow;
axesList=findall(f,'Type','axes');
for j=1:numel(axesList)
    if ~isempty(axesList(j).YLabel.String)
        axesList(j).YLabel.Units='normalized';
        axesList(j).YLabel.Position=[-.16,.5,0];
    end
end
png=fullfile(folder,[name,'.png']); pdf=fullfile(folder,[name,'.pdf']);
exportgraphics(f,png,'Resolution',220,'BackgroundColor','white');
exportgraphics(f,pdf,'ContentType','vector','BackgroundColor','white');
close(f); files={png,pdf};
end
