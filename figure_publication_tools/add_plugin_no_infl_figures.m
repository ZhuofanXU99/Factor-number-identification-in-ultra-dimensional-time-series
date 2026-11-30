function add_plugin_no_infl_figures
% Add two-policy variants of the saved 90- and 100-replication figures.
% Run from CP_TimeSeries_Exp:
%   addpath('figure_publication_tools'); add_plugin_no_infl_figures;
% Original figures and all data remain unchanged. Only the infl graphics are
% removed; the retained boxes move together to center each two-box group.
base=fileparts(fileparts(mfilename('fullpath')));
folder=fullfile(base,'v2_combineHanCPandRankestimator','loger_cp_joint', ...
    'results','uhd_positive_ar','figure_correct');
folders={folder,fullfile(folder,'publication_100')};
name='uhd_oracle_plugin_combined';
green=[.17 .60 .40];
for j=1:numel(folders)
    fig=openfig(fullfile(folders{j},[name,'.fig']),'invisible');
    cleanup=onCleanup(@() close(fig));
    % openfig may resize to the headless screen; restore the original canvas.
    fig.Units='pixels'; fig.Position=[30 30 1200 620];
    panels=findall(fig,'Type','axes','-not','Tag','StyleLegend');
    assert(numel(panels)==2,'Expected angle and signal-HS panels.');
    expected=cell(1,2); labels=cell(1,2);
    for k=1:2
        ax=panels(k); labels{k}=ax.YLabel.String;
        assert(contains(string(labels{k}),'angle') || contains(string(labels{k}),'signal'));
        assert(numel(findall(ax,'Type','patch'))==6,'Expected three boxes per algorithm.');
        objects=findall(ax,'Type','line','-or','Type','patch');
        for n=1:numel(objects)
            obj=objects(n); x=obj.XData;
            if strcmp(obj.Type,'patch'), color=obj.FaceColor; else, color=obj.Color; end
            isGreen=isnumeric(color) && isequal(size(color),[1 3]) && max(abs(color-green))<1e-12;
            % Median lines are black, so identify them by the box center.
            isInfl=false;
            if ~isempty(x)
                center=(min(x(:))+max(x(:)))/2;
                isInfl=any(abs(center-[1.23 2.23])<1e-10);
                assert(any(abs(center-[.77 1 1.23 1.77 2 2.23])<1e-10), ...
                    'Unexpected box position.');
            end
            if isGreen || isInfl
                delete(obj);
            else
                y=obj.YData;
                obj.XData=x+.115;
                assert(isequaln(obj.YData,y),'A retained error value changed.');
            end
        end
        assert(numel(findall(ax,'Type','patch'))==4);
        expected{k}=signature(ax);
    end

    legendAx=findall(fig,'Type','axes','Tag','StyleLegend');
    assert(isscalar(legendAx));
    texts=findall(legendAx,'Type','text');
    for k=1:numel(texts)
        if strcmp(texts(k).String,'Log-ER infl')
            delete(texts(k));
        elseif ~isempty(texts(k).String)
            assert(ismember(string(texts(k).String),["True rank","Log-ER cal"]));
            texts(k).Position(1)=texts(k).Position(1)*1.5;
        end
    end
    markers=findall(legendAx,'Type','line');
    assert(numel(markers)==3);
    for k=1:numel(markers)
        if max(abs(markers(k).Color-green))<1e-12
            delete(markers(k));
        else
            markers(k).XData=markers(k).XData*1.5;
        end
    end
    legendAx.Units='normalized'; legendAx.Position=[.30 .085 .45 .080];
    output=fullfile(folders{j},[name,'_no_infl']);
    export_figure(fig,output);
    clear cleanup;

    check=openfig([output,'.fig'],'invisible');
    cleanup=onCleanup(@() close(check));
    axesAll=findall(check,'Type','axes'); assert(numel(axesAll)==3);
    for k=1:numel(axesAll)
        ax=axesAll(k);
        if strcmp(ax.Tag,'StyleLegend')
            texts=findall(ax,'Type','text'); found=strings(0);
            for n=1:numel(texts)
                if isempty(texts(n).String), continue; end
                found(end+1)=string(texts(n).String); %#ok<AGROW>
                extent=texts(n).Extent;
                assert(extent(1)>=0 && extent(1)+extent(3)<=1,'Legend text outside border.');
            end
            assert(isequal(sort(found),sort(["True rank","Log-ER cal"])));
        else
            index=find(strcmp(labels,ax.YLabel.String)); assert(isscalar(index));
            assert(isequaln(signature(ax),expected{index}),'Export changed retained boxes.');
            assert(numel(findall(ax,'Type','patch'))==4);
        end
    end
    clear cleanup;
    fprintf('PASS: %s -- four boxes per panel; retained values unchanged; two-entry legend fits.\n',output);
end
end

function data=signature(ax)
objects=findall(ax,'Type','line','-or','Type','patch'); data=cell(numel(objects),3);
for k=1:numel(objects)
    data{k,1}=objects(k).Type; data{k,2}=objects(k).XData; data{k,3}=objects(k).YData;
end
end

function export_figure(fig,base)
% Use the same export path as the existing publication figures.
drawnow;
allAxes=findall(fig,'Type','axes');
for k=1:numel(allAxes)
    ax=allAxes(k);
    set(ax,'XLimMode','manual','YLimMode','manual','XTickMode','manual','YTickMode','manual');
    ax.YLabel.Units='data';
end
fig.Units='pixels'; canvas=fig.Position(3:4)/96;
set(fig,'PaperUnits','inches','PaperPosition',[0 0 canvas],'PaperSize',canvas,'PaperPositionMode','manual');
savefig(fig,[base,'.fig']); print(fig,[base,'.png'],'-dpng','-r220','-painters');
pdfFig=figure('Visible','off','Color','w','Position',fig.Position);
cleanup=onCleanup(@() close(pdfFig));
pdfAxes=axes('Parent',pdfFig,'Position',[0 0 1 1]);
image(pdfAxes,imread([base,'.png'])); axis(pdfAxes,'image'); axis(pdfAxes,'off');
exportgraphics(pdfAxes,[base,'.pdf'],'ContentType','image','Resolution',220);
end
