function label_supplement_figures(folder)
%LABEL_SUPPLEMENT_FIGURES Keep plots generated from MAT but label changed design.
files=dir(fullfile(folder,'figures','*.fig'));
for j=1:numel(files)
 p=fullfile(files(j).folder,files(j).name); fig=openfig(p,'invisible');
 axesList=findall(fig,'Type','axes');
 for a=axesList.'
  titleText=get(get(a,'Title'),'String');
  if ischar(titleText) && contains(titleText,'P1:')
   title(a,strrep(titleText,'P1:','Positive-AR supplement:'));
  end
 end
 annotation(fig,'textbox',[.02 .95 .96 .045],'String', ...
  'Supplement: \phi=(0.65,0.55,0.45), h_{CP}=1; same UHD size/strength/noise', ...
  'EdgeColor','none','HorizontalAlignment','center','FontSize',10);
 savefig(fig,p); base=p(1:end-4); set(fig,'PaperPositionMode','auto');
 print(fig,[base,'.png'],'-dpng','-r170');print(fig,[base,'.pdf'],'-dpdf','-bestfit');close(fig);
end
end
