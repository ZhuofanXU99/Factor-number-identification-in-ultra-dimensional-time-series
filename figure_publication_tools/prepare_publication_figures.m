function prepare_publication_figures
% Restyle saved experiments only. No simulation, fitting or data exclusion.
base=fileparts(fileparts(mfilename('fullpath')));
joint=fullfile(base,'v2_combineHanCPandRankestimator','loger_cp_joint');
han=fullfile(base,'v2_HanCP','han_cp_reproduction','han_cp_reproduction');
addpath(han);
folder=fullfile(joint,'results','uhd_positive_ar','figure_correct');
backup=fullfile(folder,'.before_footer_removal');
if ~exist(backup,'dir'), mkdir(backup); end
names={'uhd_oracle_plugin_combined','uhd_rank_sweep_covHS','uhd_rank_sweep_signalHS','uhd_rank_accuracy'};
for k=1:numel(names)
    name=names{k};
    for ext={'.fig','.png','.pdf'}
        old=fullfile(folder,[name,ext{1}]); dst=fullfile(backup,[name,ext{1}]);
        if ~exist(dst,'file'), copyfile(old,dst); end
    end
    fig=openfig(fullfile(backup,[name,'.fig']),'invisible');
    notes=findall(fig,'Type','textboxshape');
    assert(numel(notes)==1,'Expected exactly one footer.'); delete(notes);
    export_publication(fig,fullfile(folder,name)); close(fig);
end
paper=fullfile(han,'results','paper'); out=fullfile(paper,'figures_revised');
if ~exist(out,'dir'), mkdir(out); end
R=readtable(fullfile(paper,'trials.csv'),'TextType','string');
assert(height(R)==4100 && all(R.status=="ok") && all(R.converged==1));
colors=[.12 .39 .68;.91 .39 .14;.17 .60 .40];
for k=1:3
    fig=figure('Visible','off','Color','w','Position',[40 40 1100 510], ...
        'DefaultAxesFontName','DejaVu Sans','DefaultTextFontName','DejaVu Sans');
    ax=axes('Parent',fig,'Position',[.125 .17 .66 .77]); hold(ax,'on');
    grid(ax,'on'); box(ax,'on');
    if k==1
        values=unique(R.delta(R.group==1));
        for j=1:numel(values)
            rows=R(R.group==1 & abs(R.delta-values(j))<1e-12,:); assert(height(rows)==100);
            cpfm.draw_box(ax,j-.18,rows.cpca,.30,colors(1,:));
            cpfm.draw_box(ax,j+.18,rows.hope,.30,colors(2,:));
        end
        ax.XTick=1:numel(values); ax.XTickLabel=arrayfun(@(x)sprintf('%.2g',x),values,'UniformOutput',false);
        xlabel(ax,char(948),'FontSize',18,'Interpreter','none');
        ylabel(ax,'estimation error for the loading vectors','FontSize',16,'Interpreter','none');
        ylim(ax,[0 1]); xlim(ax,[.4 numel(values)+.6]);
        labels={'cPCA','HOPE'};
    else
        values=unique(R.w(R.group==2)); samples=[100 400 1600]; offsets=[-.25 0 .25];
        for j=1:numel(values)
            for t=1:3
                rows=R(R.group==2 & R.w==values(j) & R.T==samples(t),:); assert(height(rows)==100);
                if k==2, y=rows.cpca; else, y=rows.hope; end
                cpfm.draw_box(ax,j+offsets(t),log(max(realmin,y)),.65/3,colors(t,:));
            end
        end
        ax.XTick=1:numel(values); ax.XTickLabel=arrayfun(@num2str,values,'UniformOutput',false);
        xlim(ax,[.4 numel(values)+.6]);
        xlabel(ax,'w','FontSize',18,'Interpreter','none');
        ylabel(ax,'log estimation error','FontSize',18,'Interpreter','none');
        labels={'T=100','T=400','T=1600'};
    end
    ax.FontSize=15; ax.LineWidth=1;
    ax.YLabel.Units='normalized'; ax.YLabel.Position=[-.12 .5 0];
    manual_legend(fig,[.81 .37 .175 .26],labels,colors);
    export_publication(fig,fullfile(out,sprintf('figure%d',k))); close(fig);
end
s=load(fullfile(joint,'results','uhd_positive_ar','configuration.mat'));
fprintf('Configuration variable names: %s\n',strjoin(fieldnames(s),', '));
fid=fopen(fullfile(base,'figure_publication_tools','configuration_inspection.txt'),'w');
fprintf(fid,'%s',evalc('disp(s.bundle)')); fclose(fid);
revise_plugin_figures;
fprintf('Publication exports completed.\n');
end

function manual_legend(fig,position,labels,colors)
ax=axes('Parent',fig,'Position',position,'Visible','off','Tag','StyleLegend', ...
    'XLim',[0 1],'YLim',[0 1]); hold(ax,'on');
rectangle(ax,'Position',[0 0 1 1],'EdgeColor',[.3 .3 .3],'FaceColor','w','LineWidth',.8);
for j=1:numel(labels)
    y=1-j/(numel(labels)+1);
    patch(ax,[.10 .26 .26 .10],y+[-.055 -.055 .055 .055],colors(j,:),'EdgeColor',colors(j,:));
    text(ax,.34,y,labels{j},'FontSize',15,'Interpreter','none','VerticalAlignment','middle','Clipping','off');
end
end

function export_publication(fig,base)
drawnow;
allAxes=findall(fig,'Type','axes');
for j=1:numel(allAxes)
    ax=allAxes(j);
    set(ax,'XLimMode','manual','YLimMode','manual','XTickMode','manual','YTickMode','manual');
    ax.YLabel.Units='data';
end
fig.Units='pixels'; canvas=fig.Position(3:4)/96;
set(fig,'PaperUnits','inches','PaperPosition',[0 0 canvas],'PaperSize',canvas,'PaperPositionMode','manual');
savefig(fig,[base,'.fig']); print(fig,[base,'.png'],'-dpng','-r220','-painters');
pdfFig=figure('Visible','off','Color','w','Position',fig.Position);
pdfAxes=axes('Parent',pdfFig,'Position',[0 0 1 1]);
image(pdfAxes,imread([base,'.png'])); axis(pdfAxes,'image'); axis(pdfAxes,'off');
exportgraphics(pdfAxes,[base,'.pdf'],'ContentType','image','Resolution',220); close(pdfFig);
end
