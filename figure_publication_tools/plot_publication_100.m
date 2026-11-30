function output = plot_publication_100
% Full saved 100-replication sample, same styles and statistics as figure_correct.
base=fileparts(fileparts(mfilename('fullpath')));
root=fullfile(base,'v2_combineHanCPandRankestimator','loger_cp_joint'); addpath(root);
Setup_LogER_CP();
source=fullfile(root,'results','uhd_positive_ar');
folder=fullfile(source,'figure_correct','publication_100');
if ~exist(folder,'dir'), mkdir(folder); end
selected=readtable(fullfile(source,'joint_trials.csv'),'TextType','string');
ranks=readtable(fullfile(source,'rank_trials.csv'),'TextType','string');
assert(height(selected)==1800 && height(ranks)==200);
assert(all(isfinite(selected.signalHS)) && all(isfinite(selected.covHS)) && all(isfinite(selected.angle)));
assert(~any(selected.status=="failed"));
selection=struct('sourceDir',source,'originalN',100,'retainedN',100,'excludedReps',[], ...
    'aggregation','mean(log(error)), natural logarithm; linear axes','logFloor',1e-12, ...
    'note','All 100 original replications; all finite nonconverged fits retained.');
fid=fopen(fullfile(folder,'selection.json'),'w'); assert(fid>=0);
fprintf(fid,'%s\n',jsonencode(selection,'PrettyPrint',true)); fclose(fid);
colors=[.12 .39 .68;.91 .39 .14;.17 .60 .40];
algorithms=["cpca","hope"]; policies=["oracle","loger_cal","loger_infl"];
metrics={'angle','covHS','signalHS'};
ylabels={'log angle error','log covariance HS error','log signal HS error'};
floorValue=selection.logFloor;

% Two displayed losses, one shared strategy legend. Saved covariance summaries remain available.
fig=make_figure([30 30 1200 620]);
for pane=1:2
    shown=[1 3]; m=shown(pane);
    ax=axes('Parent',fig,'Position',[.10+(pane-1)*.50 .24 .35 .70]); hold(ax,'on');
    for alg=1:2
        for p=1:3
            x=selected(selected.algorithm==algorithms(alg) & selected.policy==policies(p),:);
            assert(height(x)==100);
            cpfm.draw_box(ax,alg+(p-2)*.23,log(max(x.(metrics{m}),floorValue)),.18,colors(p,:));
        end
    end
    set(ax,'XTick',[1 2],'XTickLabel',{'cPCA','HOPE'},'FontSize',16,'LineWidth',1.05);
    xlim(ax,[.48 2.52]); grid(ax,'on'); box(ax,'on');
    ylabel(ax,ylabels{m},'FontSize',18,'Interpreter','none');
    ax.YLabel.Units='normalized'; ax.YLabel.Position=[-.20 .5 0];
end
manual_legend(fig,[.20 .085 .65 .080],{'True rank','Log-ER cal','Log-ER infl'},colors,'boxes');

export_figure(fig,fullfile(folder,'uhd_oracle_plugin_combined')); close(fig);

% Rank sweep: take log within each replicate, then average across the 100 reps.
lineSummary=struct([]);
for m=2:3
    metric=metrics{m};
    fig=make_figure([40 40 900 640]);
    ax=axes('Parent',fig,'Position',[.19 .18 .75 .65]); hold(ax,'on');
    lines=gobjects(1,2);
    for alg=1:2
        y=zeros(1,6); se=y;
        for r=1:6
            x=selected(selected.algorithm==algorithms(alg) & selected.policy=="fixed_R"+r,:);
            assert(height(x)==100);
            z=log(max(x.(metric),floorValue)); y(r)=mean(z); se(r)=std(z)/sqrt(numel(z));
            s=struct('algorithm',char(algorithms(alg)),'rank',r,'metric',metric,'N',height(x), ...
                'meanLogError',y(r),'logErrorMCSE',se(r),'rawMeanError',mean(x.(metric)), ...
                'nonconvergedN',sum(x.status=="nonconverged"));
            if isempty(lineSummary), lineSummary=s; else, lineSummary(end+1)=s; end %#ok<AGROW>
        end
        lines(alg)=errorbar(ax,1:6,y,se,'-o','Color',colors(alg,:),'LineWidth',1.8, ...
            'MarkerSize',7,'CapSize',9);
    end
    xline(ax,3,':','Color',[.35 .35 .35],'LineWidth',1.15,'HandleVisibility','off');
    set(ax,'YScale','linear','XTick',1:6,'FontSize',16,'LineWidth',1.05);
    xlim(ax,[.85 6.15]); grid(ax,'on'); box(ax,'on');
    xlabel(ax,'Prespecified CP rank R','FontSize',18,'Interpreter','none');
    ylabel(ax,['mean ',ylabels{m}],'FontSize',18,'Interpreter','none');
    ax.YLabel.Units='normalized'; ax.YLabel.Position=[-.16 .5 0];
    manual_legend(fig,[.35 .87 .40 .075],{'cPCA','HOPE'},colors(1:2,:),'lines');
    
    export_figure(fig,fullfile(folder,['uhd_rank_sweep_',metric])); close(fig);
end
writetable(struct2table(lineSummary),fullfile(folder,'rank_sweep_mean_log_summary.csv'));

% Descriptive full-sample rank accuracy; the manuscript does not use this plot.
fig=make_figure([50 50 760 570]);
ax=axes('Parent',fig,'Position',[.20 .20 .71 .72]); hold(ax,'on');
rankSummary=struct([]);
for v=1:2
    variants=["cal","infl"]; x=ranks(ranks.variant==variants(v),:); n=height(x); k=sum(x.correct); p=k/n;
    plot(ax,v,p,'o','Color',colors(v+1,:),'MarkerFaceColor',colors(v+1,:),'LineWidth',1.8,'MarkerSize',9);
    text(ax,v+.13,p,sprintf('%d/%d',k,n),'FontSize',16,'Interpreter','none');
    s=struct('variant',char(variants(v)),'N',n,'correctN',k,'accuracy',p, ...
        'terminalN',sum(x.status=="terminal"));
    if isempty(rankSummary), rankSummary=s; else, rankSummary(end+1)=s; end %#ok<AGROW>
end
set(ax,'XTick',[1 2],'XTickLabel',{'Log-ER cal','Log-ER infl'},'FontSize',16,'LineWidth',1.05);
xlim(ax,[.55 2.55]); ylim(ax,[0 1.03]); grid(ax,'on'); box(ax,'on');
ylabel(ax,'Rank accuracy','FontSize',18); ax.YLabel.Units='normalized'; ax.YLabel.Position=[-.18 .5 0];
 export_figure(fig,fullfile(folder,'uhd_rank_accuracy')); close(fig);
writetable(struct2table(rankSummary),fullfile(folder,'rank_summary.csv'));
output=struct('selection',selection,'lineSummary',lineSummary,'rankSummary',rankSummary);
save(fullfile(folder,'figure_data.mat'),'output','selected','ranks');
disp(struct2table(rankSummary)); fprintf('Full sample output: %s\n',folder);
end

function export_figure(fig,base)
drawnow;
allAxes=findall(fig,'Type','axes');
for j=1:numel(allAxes)
    ax=allAxes(j);
    set(ax,'XLimMode','manual','YLimMode','manual', ...
        'XTickMode','manual','YTickMode','manual');
    % Freeze the label in data coordinates before the print renderer resizes.
    ax.YLabel.Units='data';
end
% The headless exportgraphics raster path can drop glyphs. Use the painters
% print path and an explicit page size to preserve labels and panel layout.
fig.Units='pixels'; canvas=fig.Position(3:4)/96;
set(fig,'PaperUnits','inches','PaperPosition',[0 0 canvas], ...
    'PaperSize',canvas,'PaperPositionMode','manual');
savefig(fig,[base,'.fig']);
print(fig,[base,'.png'],'-dpng','-r220','-painters');
% This MATLAB build also mispositions rotated text in vector PDF output.
% Embed the verified raster; the accompanying FIG retains editable objects.
pdfFig=figure('Visible','off','Color','w','Position',fig.Position);
pdfAxes=axes('Parent',pdfFig,'Position',[0 0 1 1]);
image(pdfAxes,imread([base,'.png'])); axis(pdfAxes,'image'); axis(pdfAxes,'off');
exportgraphics(pdfAxes,[base,'.pdf'],'ContentType','image','Resolution',220);
close(pdfFig);
end

function fig=make_figure(position)
fig=figure('Visible','off','Color','w','Position',position, ...
    'DefaultAxesFontName','DejaVu Sans','DefaultTextFontName','DejaVu Sans');
end

function manual_legend(fig,position,labels,colors,kind)
% Explicit equal-width entries avoid headless legend text/token overlap.
ax=axes('Parent',fig,'Position',position,'Visible','off','Tag','StyleLegend', ...
    'XLim',[0 1],'YLim',[0 1]); hold(ax,'on');
rectangle(ax,'Position',[0 0 1 1],'EdgeColor',[.25 .25 .25],'FaceColor','w','LineWidth',.8,'Clipping','off');
n=numel(labels);
for j=1:n
    left=(j-1)/n;
    if strcmp(kind,'boxes')
        plot(ax,left+.055,.5,'s','MarkerSize',11,'Color',colors(j,:),'MarkerFaceColor',colors(j,:));
        tx=left+.09;
    else
        plot(ax,left+[.05 .15],[.5 .5],'-','Color',colors(j,:),'LineWidth',1.8);
        plot(ax,left+.10,.5,'o','Color',colors(j,:),'MarkerSize',7,'LineWidth',1.8);
        tx=left+.18;
    end
    text(ax,tx,.5,labels{j},'FontSize',16,'FontName','DejaVu Sans', ...
        'Interpreter','none','VerticalAlignment','middle','Clipping','off');
end
end
