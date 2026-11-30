function Plot_Max_Rank_Results()
root=fileparts(mfilename('fullpath')); src=fullfile(root,'results','paper_max_v3');
R=readtable(fullfile(src,'replicates_max_v3.csv'),'TextType','string');
R=R(R.variant=="cal" & R.calibration=="actual",:);
fig=figure('Visible','off','Color','w','Position',[30 30 1250 450]);
colors=[.12 .39 .68;.17 .60 .40;.91 .39 .14];
for k=1:3
 ax=subplot(1,3,k,'Parent',fig); hold(ax,'on'); A=R(startsWith(R.caseName,"P"+k+"_"),:);
 ts=unique(A.T); modes={'min','avgceil','max'};
 for m=1:3
  y=zeros(size(ts)); for j=1:numel(ts), B=A(A.T==ts(j),:); y(j)=mean(B.(['rank_',modes{m}])==B.rank_target); end
  plot(ax,1:4,100*y,'-o','Color',colors(m,:),'DisplayName',modes{m},'LineWidth',1.7);
 end
 set(ax,'XTick',1:4,'XTickLabel',string(ts),'FontSize',12); ylim(ax,[40 102]); xlim(ax,[.8 4.2]);
 xlabel(ax,'T'); ylabel(ax,'Exact recovery (%)'); title(ax,sprintf('Case %d: r_s = %d',k,A.rank_target(1))); grid(ax,'on');
 if k==1, legend(ax,'Location','southeast'); end
end
savefig(fig,fullfile(src,'table2_accuracy_comparison_max_v3.fig'));
exportgraphics(fig,fullfile(src,'table2_accuracy_comparison_max_v3.png'),'Resolution',180);
exportgraphics(fig,fullfile(src,'table2_accuracy_comparison_max_v3.pdf'),'ContentType','image','Resolution',220); close(fig);
end
