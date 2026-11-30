function revise_plugin_figures
% Keep angle and signal-HS panels from saved plots; no data resampling/refitting.
base=fileparts(fileparts(mfilename('fullpath')));
source=fullfile(base,'v2_combineHanCPandRankestimator','loger_cp_joint','results','uhd_positive_ar');
folders={fullfile(source,'figure_correct'),fullfile(source,'figure_correct','publication_100')};
name='uhd_oracle_plugin_combined';
for j=1:numel(folders)
    folder=folders{j}; backup=fullfile(folder,'.before_two_error_revision');
    if ~exist(backup,'dir'), mkdir(backup); end
    for ext={'.fig','.png','.pdf'}
        dst=fullfile(backup,[name,ext{1}]);
        if ~exist(dst,'file'), copyfile(fullfile(folder,[name,ext{1}]),dst); end
    end
    fig=openfig(fullfile(folder,[name,'.fig']),'invisible');
    ax=findall(fig,'Type','axes'); a=[]; s=[]; legendAx=[];
    for k=1:numel(ax)
        if strcmp(ax(k).Tag,'StyleLegend'), legendAx=ax(k); continue; end
        label=string(ax(k).YLabel.String);
        if contains(label,'covariance'), delete(ax(k));
        elseif contains(label,'angle'), a=ax(k);
        elseif contains(label,'signal'), s=ax(k);
        end
    end
    assert(~isempty(a) && ~isempty(s) && ~isempty(legendAx));
    beforeAngle=signature(a); beforeSignal=signature(s);
    fig.Units='pixels'; fig.Position=[30 30 1200 620];
    a.Units='normalized'; s.Units='normalized';
    a.Position=[.10 .24 .35 .70]; s.Position=[.60 .24 .35 .70];
    for axisHandle=[a s]
        axisHandle.YLabel.Units='normalized'; axisHandle.YLabel.Position=[-.20 .5 0];
        axisHandle.FontSize=16; axisHandle.YLabel.FontSize=18;
        axisHandle.Title.String='';
    end
    legendAx.Units='normalized'; legendAx.Position=[.20 .085 .65 .080];
    tx=findall(legendAx,'Type','text');
    for k=1:numel(tx)
        if strcmp(tx(k).String,'Oracle'), tx(k).String='True rank'; end
    end
    export_figure(fig,fullfile(folder,name)); close(fig);
    check=openfig(fullfile(folder,[name,'.fig']),'invisible');
    axesAll=findall(check,'Type','axes'); assert(numel(axesAll)==3);
    for k=1:numel(axesAll)
        label=string(axesAll(k).YLabel.String);
        if contains(label,'angle'), assert(isequaln(signature(axesAll(k)),beforeAngle));
        elseif contains(label,'signal'), assert(isequaln(signature(axesAll(k)),beforeSignal));
        else
            assert(strcmp(axesAll(k).Tag,'StyleLegend'));
            tx=findall(axesAll(k),'Type','text'); found=false;
            for t=1:numel(tx)
                if isempty(tx(t).String), continue; end
                assert(~contains(string(tx(t).String),'Oracle'));
                found=found || strcmp(tx(t).String,'True rank');
                extent=tx(t).Extent;
                assert(extent(1)>=0 && extent(1)+extent(3)<=1,'Legend text outside border.');
            end
            assert(found);
        end
    end
    assert(isempty(findall(check,'Type','textboxshape'))); close(check);
    fprintf('PASS: %s -- two panels, True rank label, values unchanged, legend fits.\n',folder);
end
end

function data=signature(ax)
objects=findall(ax,'Type','line','-or','Type','patch'); data=cell(numel(objects),3);
for i=1:numel(objects)
    data{i,1}=objects(i).Type; data{i,2}=objects(i).XData; data{i,3}=objects(i).YData;
end
end

function export_figure(fig,base)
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
