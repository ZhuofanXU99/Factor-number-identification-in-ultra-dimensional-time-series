function Plot_Max_Joint_Results(F,dst)
%PLOT_MAX_JOINT_RESULTS Rebuild figures from audited MATLAB fit records.
if nargin==0
    root=fileparts(mfilename('fullpath')); Setup_LogER_CP();
    for name={'uhd_positive_ar','uhd'}
        dst=fullfile(root,'results',[name{1},'_max_v3']);
        s=load(fullfile(dst,'joint_replay_max_v3.mat'),'F');
        plot_fits(s.F,dst); plot_differences(s.F,dst);
    end
else
    plot_fits(F,dst); plot_differences(F,dst);
end
end
function plot_fits(F,dst)
colors=[.12 .39 .68;.91 .39 .14;.17 .60 .40;.55 .30 .65];
for variant=["cal","infl"]
 for compare=0:1
  if variant=="cal" && compare==0
   Plot_Figure4_Cal_Max_V3(F,dst);
   continue;
  end
  if variant=="infl" && compare==0
   Plot_Figure4_Infl_Max_V3(F,dst);
   continue;
  end
  if compare, policies=["min","avgceil","max"]; labels={'Legacy min','Ceil-average','Max'};
  else, policies=["oracle","max"]; labels={'True rank','Log-ER max'}; end
  fig=figure('Visible','off','Color','w','Position',[40 40 1280 580]);
  set(fig,'DefaultAxesFontName','DejaVu Sans');
  for j=1:2
   ax=axes(fig,'Position',[.09+(j-1)*.49 .19 .39 .70]); hold(ax,'on');
   metrics={'angle','signalHS'}; names={'log angle error','log signal HS error'};
   for ai=1:2
    algs=["cpca","hope"];
    for pi=1:numel(policies)
     B=F(F.variant==variant & F.algorithm==algs(ai) & F.rank_aggregation==policies(pi),:);
     assert(height(B)==100); vals=log(max(B.(metrics{j}),1e-12));
     cpfm.draw_box(ax,ai+(pi-(numel(policies)+1)/2)*.22,vals,.18,colors(pi,:));
    end
   end
   set(ax,'XTick',[1 2],'XTickLabel',{'cPCA','HOPE'},'FontSize',15,'LineWidth',1);
   xlim(ax,[.5 2.5]); ylabel(ax,names{j},'FontSize',17); grid(ax,'on'); box(ax,'on');
   if j==1
    handles=gobjects(1,numel(policies));
    for p=1:numel(policies), handles(p)=patch(ax,NaN,NaN,colors(p,:)); end
    legend(ax,handles,labels,'Position',[.30 .91 .40 .06],'Orientation','horizontal','FontSize',12);
   end
  end
  annotation(fig,'textbox',[.05 .015 .9 .06],'String','N = 100; all finite outputs retained, including iteration-limit fits', ...
      'HorizontalAlignment','center','EdgeColor','none','FontName','DejaVu Sans','FontSize',11);
  if compare, name=['aggregation_comparison_',char(variant),'_max_v3'];
  else, name=['figure4_',char(variant),'_max_v3']; end
  export_plot(fig,fullfile(dst,name)); close(fig);
 end
end
end
function plot_differences(F,dst)
fig=figure('Visible','off','Color','w','Position',[30 30 1100 520]);
for ai=1:2
 algs=["cpca","hope"]; ax=subplot(1,2,ai,'Parent',fig); hold(ax,'on');
 A=F(F.variant=="cal" & F.algorithm==algs(ai),:); M=sortrows(A(A.rank_aggregation=="max",:),'rep');
 for j=1:2
  modes=["min","avgceil"]; B=sortrows(A(A.rank_aggregation==modes(j),:),'rep');
  d=log(max(M.signalHS,1e-12))-log(max(B.signalHS,1e-12));
  plot(ax,M.rep,d,'.','DisplayName',char(modes(j)+" to max"),'MarkerSize',12);
 end
 yline(ax,0,'k:'); xlabel(ax,'Replication'); ylabel(ax,'Change in log signal HS error');
 title(ax,char(algs(ai))); legend(ax,'Location','southwest'); grid(ax,'on'); set(ax,'FontSize',12);
end
export_plot(fig,fullfile(dst,'paired_signal_differences_cal_max_v3')); close(fig);
end
function export_plot(fig,file)
drawnow; savefig(fig,[file,'.fig']); exportgraphics(fig,[file,'.png'],'Resolution',180);
exportgraphics(fig,[file,'.pdf'],'ContentType','image','Resolution',220);
end
