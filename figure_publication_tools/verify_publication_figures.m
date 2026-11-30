function verify_publication_figures
base=fileparts(fileparts(mfilename('fullpath')));
joint=fullfile(base,'v2_combineHanCPandRankestimator','loger_cp_joint');
folder=fullfile(joint,'results','uhd_positive_ar','figure_correct');
paper=fullfile(base,'v2_HanCP','han_cp_reproduction','han_cp_reproduction','results','paper');
names={'uhd_oracle_plugin_combined','uhd_rank_sweep_covHS','uhd_rank_sweep_signalHS','uhd_rank_accuracy'};
for j=1:numel(names)
    old=openfig(fullfile(folder,'.before_footer_removal',[names{j},'.fig']),'invisible');
    if j==1
        oldAxes=findall(old,'Type','axes');
        for k=1:numel(oldAxes)
            if contains(string(oldAxes(k).YLabel.String),'covariance'), delete(oldAxes(k)); end
        end
    end
    new=openfig(fullfile(folder,[names{j},'.fig']),'invisible');
    assert(isequaln(plot_values(old),plot_values(new)),'Changed saved plot data.');
    assert(isempty(findall(new,'Type','textboxshape'))); close(old); close(new);
end
for j=1:3
    old=openfig(fullfile(paper,sprintf('figure%d.fig',j)),'invisible');
    new=openfig(fullfile(paper,'figures_revised',sprintf('figure%d.fig',j)),'invisible');
    a=plot_values(old); b=plot_values(new);
    assert(isequal(size(a),size(b)) && max(abs(a-b))<1e-12,'Changed Han plot data.');
    ax=findall(new,'Type','axes');
    for k=1:numel(ax)
        assert(isempty(ax(k).Title.String));
        if strcmp(ax(k).Tag,'StyleLegend')
            tx=findall(ax(k),'Type','text');
            for t=1:numel(tx)
                if isempty(tx(t).String), continue; end
                extent=tx(t).Extent;
                assert(extent(1)>=0 && extent(1)+extent(3)<=1 && extent(2)>=0 && extent(2)+extent(4)<=1,'Legend clipping.');
            end
        end
    end
    close(old); close(new);
end
s=load(fullfile(joint,'results','uhd_positive_ar','configuration.mat'));
fid=fopen(fullfile(base,'figure_publication_tools','configuration_inspection.txt'),'w');
fprintf(fid,'%s',evalc('disp(s.bundle.cfg); disp(s.bundle.cfg.uhdOptions); disp(s.bundle.calibration)')); fclose(fid);
full=load(fullfile(folder,'publication_100','figure_data.mat'));
assert(height(full.selected)==1800 && height(full.ranks)==200 && full.output.selection.retainedN==100);
assert(all([full.output.lineSummary.N]==100));
fprintf('PASS: 4 revised figures preserve every retained plotted value; 3 Han figures agree within 1e-12.\n');
fprintf('PASS: titles removed; Han legend text lies inside border; full-sample summaries use 100 replications.\n');
end

function values=plot_values(fig)
values=[];
for kind={'line','patch','errorbar'}
    objects=findall(fig,'Type',kind{1});
    for j=1:numel(objects)
        ax=ancestor(objects(j),'axes');
        if ~isempty(ax) && strcmp(ax.Tag,'StyleLegend'), continue; end
        x=objects(j).XData; y=objects(j).YData;
        good=isfinite(x)&isfinite(y);
        xv=x(good); yv=y(good); values=[values;xv(:);yv(:)]; %#ok<AGROW>
        if strcmp(kind{1},'errorbar')
            values=[values;objects(j).YNegativeDelta(:);objects(j).YPositiveDelta(:)]; %#ok<AGROW>
        end
    end
end
values=sort(values(:));
end
