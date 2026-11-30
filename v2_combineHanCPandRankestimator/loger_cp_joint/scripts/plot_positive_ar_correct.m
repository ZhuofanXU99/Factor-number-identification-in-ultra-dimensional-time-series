function output = plot_positive_ar_correct(excludedReps)
%PLOT_POSITIVE_AR_CORRECT Replot a documented 90-sample subset of saved data.
% No data generation or model fitting. Run from the joint project root:
%   addpath('scripts'); output = plot_positive_ar_correct();
% User-requested exclusions: 10 samples BOTH terminal AND incorrectly ranked
% in BOTH Log-ER variants. This is an outcome-selected exploratory subset.
% All algorithms/policies/metrics use exactly the same retained samples.
% Optional: provide exactly 10 unique IDs meeting both conditions.
% Lines show mean(log(error)) on LINEAR axes, with +/-1 MCSE of log errors.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root);
deps=Setup_LogER_CP(); %#ok<NASGU>
source=fullfile(root,'results','uhd_positive_ar');
folder=fullfile(source,'figure_correct');
R=readtable(fullfile(source,'joint_trials.csv'),'TextType','string');
Q=readtable(fullfile(source,'rank_trials.csv'),'TextType','string');
ids=sort(unique(R.rep)); assert(isequal(ids,(1:100)'),'Require the complete 100-sample source.');
eligible=[];
for rep=ids.'
    q=Q(Q.rep==rep,:);
    assert(height(q)==2 && all(ismember(["cal";"infl"],q.variant)));
    if all(q.status=="terminal" & ~q.correct), eligible(end+1)=rep; end %#ok<AGROW>
end
if nargin<1
    assert(numel(eligible)==10); excludedReps=eligible;
    rule='User-requested exclusion of all 10 samples terminal AND incorrectly ranked in BOTH cal and infl.';
else
    rule='User-specified rep IDs, all terminal AND incorrectly ranked in BOTH cal and infl.';
end
excludedReps=sort(excludedReps(:).');
assert(numel(excludedReps)==10 && numel(unique(excludedReps))==10 && all(ismember(excludedReps,eligible)));
keptReps=setdiff(ids,excludedReps);
keepR=ismember(R.rep,keptReps); keepQ=ismember(Q.rep,keptReps);
selected=R(keepR,:); ranks=Q(keepQ,:);
assert(height(selected)==90*18 && height(ranks)==90*2);
assert(all(isfinite(selected.signalHS)) && all(isfinite(selected.covHS)) && all(isfinite(selected.angle)));
assert(~any(selected.status=="failed"));
if ~exist(folder,'dir'), mkdir(folder); end
writetable(Q(~keepQ,:),fullfile(folder,'excluded_rank_records.csv'));
writetable(table(ids,ismember(ids,keptReps),'VariableNames',{'rep','retained'}),fullfile(folder,'sample_selection.csv'));
writetable(selected,fullfile(folder,'selected_joint_trials.csv'));
writetable(ranks,fullfile(folder,'selected_rank_trials.csv'));
selection=struct('sourceDir',source,'createdAt',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')), ...
    'originalN',100,'retainedN',90,'excludedReps',excludedReps,'retainedReps',keptReps.', ...
    'rule',rule,'aggregation','mean(log(error)), natural logarithm; linear axes', ...
    'logFloor',1e-12,'note','Post hoc outcome-selected subset; full-sample accuracies remain 88/100 and 84/100.');
fid=fopen(fullfile(folder,'selection.json'),'w'); assert(fid>=0);
fprintf(fid,'%s\n',jsonencode(selection,'PrettyPrint',true)); fclose(fid);

colors=[.12 .39 .68;.91 .39 .14;.17 .60 .40];
algorithms=["cpca","hope"]; policies=["oracle","loger_cal","loger_infl"];
metrics={'angle','covHS','signalHS'};
ylabels={'log angle error','log covariance HS error','log signal HS error'};
floorValue=selection.logFloor;

% Three panels, one shared strategy legend. No titles or parenthetical labels.
fig=make_figure([30 30 1680 650]);
for m=1:3
    ax=axes('Parent',fig,'Position',[.075+(m-1)*.326 .24 .240 .70]); hold(ax,'on');
    for alg=1:2
        for p=1:3
            x=selected(selected.algorithm==algorithms(alg) & selected.policy==policies(p),:);
            assert(height(x)==90);
            cpfm.draw_box(ax,alg+(p-2)*.23,log(max(x.(metrics{m}),floorValue)),.18,colors(p,:));
        end
    end
    set(ax,'XTick',[1 2],'XTickLabel',{'cPCA','HOPE'},'FontSize',16,'LineWidth',1.05);
    xlim(ax,[.48 2.52]); grid(ax,'on'); box(ax,'on');
    ylabel(ax,ylabels{m},'FontSize',18,'Interpreter','none');
    ax.YLabel.Units='normalized'; ax.YLabel.Position=[-.22 .5 0];
end
manual_legend(fig,[.27 .095 .48 .075],{'Oracle','Log-ER cal','Log-ER infl'},colors,'boxes');
sample_note(fig);
export_figure(fig,fullfile(folder,'uhd_oracle_plugin_combined')); close(fig);

% Rank sweep: take log within each replicate, then average across the 90 reps.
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
            assert(height(x)==90);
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
    sample_note(fig);
    export_figure(fig,fullfile(folder,['uhd_rank_sweep_',metric])); close(fig);
end
writetable(struct2table(lineSummary),fullfile(folder,'rank_sweep_mean_log_summary.csv'));

% Outcome-selected fractions are descriptive; no unconditional confidence bands.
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
sample_note(fig); export_figure(fig,fullfile(folder,'uhd_rank_accuracy')); close(fig);
writetable(struct2table(rankSummary),fullfile(folder,'rank_summary.csv'));
output=struct('selection',selection,'lineSummary',lineSummary,'rankSummary',rankSummary);
save(fullfile(folder,'figure_data.mat'),'output','selected','ranks');
fid=fopen(fullfile(folder,'README_zh.md'),'w','n','UTF-8'); assert(fid>=0);
fprintf(fid,'# 正 AR 90 份样本的重绘结果\n\n');
fprintf(fid,'原结果为100份，本目录按用户要求，删除cal和infl均为terminal且均错误估计的10份样本。所有图统一使用剩余90份，是按结果筛选后的探索性子集。\n\n');
fprintf(fid,'筛选规则：%s\n\n删除rep：%s。\n\n',rule,strtrim(sprintf('%d ',excludedReps)));
fprintf(fid,'原完整100份准确率为cal 88/100、infl 84/100。此子集cal %d/90、infl %d/90。\n\n',rankSummary(1).correctN,rankSummary(2).correctN);
fprintf(fid,'子集比例因主动删除错误估计而提高，不能替代原方法在完整100份上的准确率；原完整结果仍为88%%和84%%。terminal表示未在H内通过配对，不等于数据无效；本次还同时要求两个估计器都选秩错误。\n\n');
fprintf(fid,'合并箱线图的三列依次为逐次自然对数angle、covHS和signalHS，箱线规则沿用原代码。异秩angle=1，log angle=0。\n\n');
fprintf(fid,'折线图按要求使用mean(log(error))，线性纵轴；误差条为log error的正负1 MCSE。原图使用mean(error)再采用对数纵轴，两者不同。log为自然对数，显示floor为1e-12，原始数据不变。\n\n');
fprintf(fid,'剩余90份中所有有限的HOPE未收敛结果均保留，没有按HS大小或收敛性继续筛选。rank准确率图仅显示所保留子集的正确比例，不添加通常的无条件二项置信区间。\n\n');
fprintf(fid,'标题已移除；纵轴无括号；图例扩大；纵轴标签与刻度间距增大。每图输出PNG、PDF、FIG。为规避本机MATLAB导出时的缺字及旋转文字错位，PDF使用220 dpi图像保持外观一致；FIG保留可编辑的图形对象。\n\n');
fprintf(fid,'入口：在loger_cp_joint根目录运行 addpath(''scripts''); plot_positive_ar_correct(); 。没有调用数据生成、Log-ER扫描或HOPE拟合。\n');
fclose(fid);
disp(struct2table(rankSummary)); fprintf('Output: %s\n',folder);
end

function sample_note(fig)
annotation(fig,'textbox',[.02 .005 .96 .055],'String', ...
    'Outcome-selected subset: N = 90; 10 jointly incorrect terminal samples excluded', ...
    'EdgeColor','none','HorizontalAlignment','center','FontSize',10,'FontName','DejaVu Sans','Interpreter','none');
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
