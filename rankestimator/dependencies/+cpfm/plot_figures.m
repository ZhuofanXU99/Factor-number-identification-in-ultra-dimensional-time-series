function plot_figures(state,outDir)
%PLOT_FIGURES Recreate the three main-paper layouts, with explicit run metadata.
R=state.records; c=state.config; ok=strcmp({R.status},'ok');
colors=[0.35 0.35 0.35;0.63 0.63 0.63;0.82 0.82 0.82];
for number=1:3
    fig=figure('Visible','off','Color','w','Position',[100 100 1050 480]);
    cleanup=onCleanup(@()close(fig)); %#ok<NASGU>
    ax=axes(fig); hold(ax,'on'); grid(ax,'on');
    if number==1
        for j=1:numel(c.deltaGrid)
            use=ok & [R.group]==1 & abs([R.delta]-c.deltaGrid(j))<1e-12;
            cpfm.draw_box(ax,j-0.18,[R(use).cpca],0.30,colors(1,:));
            cpfm.draw_box(ax,j+0.18,[R(use).hope],0.30,colors(3,:));
        end
        ax.XTick=1:numel(c.deltaGrid); ax.XTickLabel=arrayfun(@(x)sprintf('%.2g',x),c.deltaGrid,'UniformOutput',false);
        xlabel(ax,'\delta'); ylabel(ax,'Loading projector error'); labels={'cPCA','HOPE'}; cc=colors([1 3],:);
        ylim(ax,[0 1]);
    else
        offsets=linspace(-0.25,0.25,numel(c.TGrid)); width=0.65/numel(c.TGrid);
        if numel(c.TGrid)==1, offsets=0; end
        for j=1:numel(c.wGrid)
            for t=1:numel(c.TGrid)
                use=ok & [R.group]==2 & [R.T]==c.TGrid(t) & [R.w]==c.wGrid(j);
                if number==2, y=[R(use).cpca]; else, y=[R(use).hope]; end
                cpfm.draw_box(ax,j+offsets(t),log(max(realmin,y)),width,colors(1+mod(t-1,3),:));
            end
        end
        ax.XTick=1:numel(c.wGrid); ax.XTickLabel=arrayfun(@num2str,c.wGrid,'UniformOutput',false);
        xlabel(ax,'w'); ylabel(ax,'Natural log of loading projector error');
        labels=arrayfun(@(t)sprintf('T=%d',t),c.TGrid,'UniformOutput',false); cc=colors(1+mod(0:numel(labels)-1,3),:);
    end
    handles=gobjects(1,numel(labels));
    for j=1:numel(labels), handles(j)=patch(ax,NaN,NaN,cc(j,:)); end
    legend(ax,handles,labels,'Location','eastoutside'); ax.FontSize=11;
    title(ax,sprintf('Figure %d reconstruction | %s | n=%d/cell | psi=%g',number,c.preset,c.replications,c.psi(1)));
    xlabelText=get(get(ax,'XLabel'),'String');
    xlabel(ax,{xlabelText,sprintf('Failures: %d; nonconverged: %d (all configurations)',sum(~ok),sum([R(ok).converged]==0))});
    name=fullfile(outDir,sprintf('figure%d',number));
    savefig(fig,[name,'.fig']); print(fig,[name,'.png'],'-dpng','-r160');
    set(fig,'PaperPositionMode','auto'); print(fig,[name,'.pdf'],'-dpdf','-bestfit');
    clear cleanup;
end
end
