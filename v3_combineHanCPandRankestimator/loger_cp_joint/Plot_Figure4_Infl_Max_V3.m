function Plot_Figure4_Infl_Max_V3(csvFile,outputDir)
%PLOT_FIGURE4_INFL_MAX_V3 Portable MATLAB renderer; no project/toolbox dependency.
% Uses genuine saved fit losses, natural logs, and the original quartile rule.
% CSV must have variant, algorithm, rank_aggregation, rep, angle, signalHS.
root=fileparts(mfilename('fullpath'));
if nargin<1
    outputDir=fullfile(root,'results','uhd_positive_ar_max_v3');
    csvFile=fullfile(outputDir,'joint_trials_max_v3.csv');
elseif nargin<2
    assert(~istable(csvFile),'Supply outputDir with an input table.');
    outputDir=fileparts(csvFile);
end
if ~exist(outputDir,'dir'), mkdir(outputDir); end
if istable(csvFile), F=csvFile; else, F=readtable(csvFile,'TextType','string'); end
fig=figure('Visible','off','Color','w','Position',[40 40 1400 620]);
clean=onCleanup(@()close(fig)); %#ok<NASGU>
set(fig,'DefaultAxesFontName','DejaVu Sans');
colors=[.12 .39 .68;.91 .39 .14];
policies=["oracle","max"]; algorithms=["cpca","hope"];
metrics={'angle','signalHS'}; labels={'log angle error','log signal HS error'};
ax=gobjects(1,2);
for j=1:2
    ax(j)=axes(fig,'Position',[.10+(j-1)*.49 .23 .37 .72]); hold(ax(j),'on');
    for ai=1:2
        for pi=1:2
            B=sortrows(F(F.variant=="infl" & F.algorithm==algorithms(ai) & ...
                F.rank_aggregation==policies(pi),:),'rep');
            assert(height(B)==100 && isequal(B.rep,(1:100)'), ...
                'Figure 4 requires all 100 distinct replications in each box.');
            values=B.(metrics{j}); assert(all(isfinite(values) & values>=0));
            draw_box(ax(j),ai+(pi-1.5)*.22,log(max(values,1e-12)),.18,colors(pi,:));
        end
    end
    set(ax(j),'XTick',[1 2],'XTickLabel',{'cPCA','HOPE'},'FontSize',16,'LineWidth',1);
    xlim(ax(j),[.5 2.5]); ylabel(ax(j),labels{j},'FontSize',18);
    grid(ax(j),'on'); box(ax(j),'on');
end
% Position both entries explicitly: MATLAB's native legend may enlarge its
% border without increasing the space between columns on image export.
lg=axes(fig,'Position',[.28 .025 .48 .105],'XLim',[0 1],'YLim',[0 1], ...
    'Visible','off','Tag','Figure4Legend'); hold(lg,'on');
rectangle(lg,'Position',[.02 .12 .96 .76],'EdgeColor',[.25 .25 .25],'LineWidth',1);
names={'True rank','Log-ER max'};
for p=1:2
    x=.09+(p-1)*.46;
    patch(lg,x+[0 .055 .055 0],[.34 .34 .66 .66],colors(p,:), ...
        'EdgeColor',colors(p,:));
    text(lg,x+.075,.5,names{p},'FontName','DejaVu Sans','FontSize',16, ...
        'Interpreter','none','VerticalAlignment','middle');
end
drawnow;
for j=1:2
    ax(j).YLabel.Units='normalized'; ax(j).YLabel.Position=[-.18 .5 0];
end
assert(lg.Position(2)+lg.Position(4)<min(arrayfun(@(a)a.Position(2),ax)));
assert(isempty(findall(fig,'Type','textboxshape')),'Unexpected bottom annotation.');
base=fullfile(outputDir,'figure4_infl_max_v3');
savefig(fig,[base,'.fig']);
exportgraphics(fig,[base,'.png'],'Resolution',220);
% Embed the verified PNG in the PDF. A second text-layout pass in MATLAB's
% PDF exporter can clip tick labels despite a correct PNG on this platform.
pixels=imread([base,'.png']);
pdfFig=figure('Visible','off','Color','w', ...
    'Position',[40 40 size(pixels,2)/2 size(pixels,1)/2]);
pdfClean=onCleanup(@()close(pdfFig)); %#ok<NASGU>
pdfAx=axes(pdfFig,'Position',[0 0 1 1]); image(pdfAx,pixels);
axis(pdfAx,'image'); axis(pdfAx,'off');
exportgraphics(pdfAx,[base,'.pdf'],'ContentType','image','Resolution',220);
fprintf('Saved infl Figure 4: bottom legend; no footnote; all 100 samples per box.\n');
end
function draw_box(ax,x,y,width,color)
% Same linearly interpolated empirical quantiles as cpfm.quantiles.
y=sort(y(:)); n=numel(y); p=[.25 .5 .75]; at=1+(n-1)*p;
lo=floor(at); hi=ceil(at); q=y(lo).'+(at-lo).*(y(hi).'-y(lo).');
iq=q(3)-q(1);
wh=[min(y(y>=q(1)-1.5*iq)),max(y(y<=q(3)+1.5*iq))];
patch(ax,x+width*[-1 1 1 -1]/2,[q(1) q(1) q(3) q(3)],color,'EdgeColor',color);
plot(ax,x+width*[-1 1]/2,[q(2) q(2)],'-','Color',[.1 .1 .1],'LineWidth',1);
plot(ax,[x x],[wh(1) q(1)],'-','Color',color);
plot(ax,[x x],[q(3) wh(2)],'-','Color',color);
for t=wh, plot(ax,x+width*[-1 1]/3,[t t],'-','Color',color); end
out=y(y<wh(1) | y>wh(2)); plot(ax,repmat(x,size(out)),out,'.','Color',color,'MarkerSize',3);
end
