function [fig,outputBase] = style_rank_sweep(resultFolder,metric,style)
%STYLE_RANK_SWEEP Edit an existing rank-sweep FIG; no simulation or CP fitting.
% Run from the project root, for example:
%   addpath('scripts');
%   s=struct('title','Rank selection and signal recovery', ...
%       'xlabel','Prespecified rank R','ylabel','Mean signal HS RMSE', ...
%       'legend',{{'cPCA','HOPE'}},'fontSize',13,'legendLocation','northeast');
%   style_rank_sweep('results/uhd_positive_ar','signalHS',s);
% Output: results/uhd_positive_ar/figures_edited/*.fig, *.png, *.pdf.
% The source FIG's data, uncertainty bars and sample-status notes are retained.
% Re-run this script AFTER the final 100-rep source figures are generated to
% style the final results; editing a 2-rep figure does not add later samples.
if nargin<1, resultFolder=fullfile('results','uhd_positive_ar'); end
if nargin<2, metric='signalHS'; end
if nargin<3, style=struct; end
metric=validatestring(metric,{'signalHS','covHS'});
defaults=struct('title','','xlabel','Prespecified CP rank R','ylabel','', ...
    'legend',{{'cPCA','HOPE'}},'fontSize',12,'legendLocation','best', ...
    'yScale','log','lineWidth',1.6,'cpcaColor',[.12 .39 .68], ...
    'hopeColor',[.91 .39 .14]);
names=fieldnames(style);
for j=1:numel(names)
    assert(isfield(defaults,names{j}),'Unknown style field: %s',names{j});
    defaults.(names{j})=style.(names{j});
end
s=defaults;
assert(numel(s.legend)==2,'Provide two legend labels, in cPCA/HOPE order.');
s.yScale=validatestring(s.yScale,{'log','linear'});
if isempty(s.ylabel)
    if strcmp(metric,'signalHS'), s.ylabel='Mean signal HS RMSE';
    else, s.ylabel='Mean covariance HS error'; end
end
name=['uhd_rank_sweep_',metric];
source=fullfile(resultFolder,'figures',[name,'.fig']);
assert(exist(source,'file')==2,'Missing source FIG: %s',source);
fig=openfig(source,'new','invisible');
try
    ax=findall(fig,'Type','axes');
    assert(numel(ax)==1,'This helper expects a single-axis rank-sweep figure.');
    curves=gobjects(1,2); algorithms={'cpca','hope'};
    for j=1:2
        h=findall(ax,'Type','errorbar','DisplayName',algorithms{j});
        assert(numel(h)==1,'Expected exactly one %s curve.',algorithms{j});
        curves(j)=h;
    end
    xlabel(ax,s.xlabel,'Interpreter','none'); ylabel(ax,s.ylabel,'Interpreter','none');
    if ~isempty(s.title), title(ax,s.title,'Interpreter','none'); end
    set(ax,'FontSize',s.fontSize,'YScale',s.yScale);
    set(curves,'LineWidth',s.lineWidth);
    curves(1).Color=s.cpcaColor; curves(2).Color=s.hopeColor;
    legend(ax,curves,s.legend,'Location',s.legendLocation,'Interpreter','none');
    folder=fullfile(resultFolder,'figures_edited');
    if ~exist(folder,'dir'), mkdir(folder); end
    outputBase=fullfile(folder,name);
    savefig(fig,[outputBase,'.fig']);
    exportgraphics(fig,[outputBase,'.png'],'Resolution',300);
    exportgraphics(fig,[outputBase,'.pdf'],'ContentType','vector');
    fprintf('Edited source: %s\nSaved as: %s.{fig,png,pdf}\n',source,outputBase);
    if nargout==0, close(fig); end
catch ME
    close(fig); rethrow(ME);
end
end
