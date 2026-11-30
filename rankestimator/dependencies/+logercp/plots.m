function plots(result)
%PLOTS Data-only figures. Natural logs are clipped for display, never in CSV.
c=result.cfg; folder=fullfile(c.outputDir,'figures'); if ~exist(folder,'dir'), mkdir(folder); end
rows=result.rows; colors=[.12 .39 .68;.91 .39 .14;.17 .60 .40];
note=sprintf('%s; jobs %d/%d; failed rows %d; nonconverged rows %d', ...
    result.status,result.completedJobs,result.expectedJobs, ...
    sum(strcmp({rows.status},'failed')),sum(strcmp({rows.status},'nonconverged')));
han=rows(strcmp({rows.family},'han'));
metrics={'signalHS','covHS'}; labels={'signal HS RMSE (Eq.31 per time)','covariance HS (Eq.30)'};
for m=1:2
    metric=metrics{m};
    if ~isempty(han)
        ts=unique([han.T]); ws=unique([han.w]);
        fig=figure('Visible','off','Color','w','Position',[40 40 1300 650]);
        for t=1:numel(ts)
            for row=1:2
                ax=subplot(2,numel(ts),(row-1)*numel(ts)+t); hold(ax,'on');
                for w=1:numel(ws)
                    for alg=1:2
                        names={'cpca','hope'};
                        x=han([han.T]==ts(t) & [han.w]==ws(w) & strcmp({han.algorithm},names{alg}));
                        if row==1, value=[x.angle]; else, value=[x.(metric)]; end
                        cpfm.draw_box(ax,w+(alg-1.5)*.28,to_log(value,c.logPlotFloor),.24,colors(alg,:));
                    end
                end
                set(ax,'XTick',1:numel(ws),'XTickLabel',arrayfun(@num2str,ws,'UniformOutput',false));
                grid(ax,'on'); box(ax,'on'); xlabel(ax,'w');
                if row==1, ylabel(ax,'ln angle error'); else, ylabel(ax,['ln ',labels{m}]); end
                title(ax,sprintf('T=%d',ts(t)));
                if t==1 && row==1, legend_keys(ax,colors(1:2,:),{'cPCA','HOPE'}); end
            end
        end
        annotation(fig,'textbox',[.02 .002 .96 .035],'String',note,'EdgeColor','none','FontSize',8);
        export_figure(fig,fullfile(folder,['han_combined_',metric])); close(fig);
    end
end
u=rows(strcmp({rows.family},'uhd'));
if ~isempty(u)
    for m=1:2
        metric=metrics{m};
        fig=figure('Visible','off','Color','w','Position',[80 80 730 500]); ax=axes('Parent',fig); hold(ax,'on');
        for alg=1:2
            names={'cpca','hope'}; y=nan(size(c.rankGrid)); se=y;
            for j=1:numel(c.rankGrid)
                x=u(strcmp({u.policy},sprintf('fixed_R%d',c.rankGrid(j))) & strcmp({u.algorithm},names{alg}));
                z=[x.(metric)]; z=z(isfinite(z)); if ~isempty(z), y(j)=mean(z); se(j)=std(z)/sqrt(numel(z)); end
            end
            errorbar(ax,c.rankGrid,max(y,c.logPlotFloor),min(se,max(0,y-c.logPlotFloor)),se,'-o','Color',colors(alg,:),'LineWidth',1.5,'DisplayName',names{alg});
        end
        set(ax,'YScale','log','XTick',c.rankGrid); grid(ax,'on'); box(ax,'on');
        xlabel(ax,'Prespecified CP rank R'); ylabel(ax,['Mean ',labels{m},' (log axis)']);
        title(ax,sprintf('P1: d=(%s), T_{LogER}=%d, N_{obs}=%d, h_{CP}=%d', ...
            strtrim(sprintf('%d ',c.dimsUHD)),c.TLogER,c.TLogER+c.H,c.uhdOptions.h));
        yr=ylim(ax); plot(ax,[numel(c.a) numel(c.a)],yr,'k:','HandleVisibility','off');
        legend(ax,'show','Location','best');
        annotation(fig,'textbox',[.02 .002 .96 .035],'String',note,'EdgeColor','none','FontSize',8);
        export_figure(fig,fullfile(folder,['uhd_rank_sweep_',metric])); close(fig);
        fig=figure('Visible','off','Color','w','Position',[80 80 1100 470]);
        for pane=1:2
            ax=subplot(1,2,pane); hold(ax,'on');
            for alg=1:2
                names={'cpca','hope'};
                for p=1:3
                    policies={'oracle','loger_cal','loger_infl'};
                    x=u(strcmp({u.algorithm},names{alg}) & strcmp({u.policy},policies{p}));
                    if pane==1, value=[x.angle]; else, value=[x.(metric)]; end
                    cpfm.draw_box(ax,alg+(p-2)*.22,to_log(value,c.logPlotFloor),.18,colors(p,:));
                end
            end
            set(ax,'XTick',[1 2],'XTickLabel',{'cPCA','HOPE'}); xlim(ax,[.5 2.5]);
            grid(ax,'on'); box(ax,'on');
            if pane==1, ylabel(ax,'ln padded angle error (mismatched rank = 1)');
            else, ylabel(ax,['ln ',labels{m}]); end
            if pane==1, legend_keys(ax,colors,{'True rank','Log-ER cal','Log-ER infl'}); end
        end
        annotation(fig,'textbox',[.02 .002 .96 .04],'String',note,'EdgeColor','none','FontSize',8);
        export_figure(fig,fullfile(folder,['uhd_oracle_plugin_',metric])); close(fig);
    end
end
rr=result.rankRecords;
if ~isempty(rr)
    fig=figure('Visible','off','Color','w','Position',[100 100 650 440]); ax=axes('Parent',fig); hold(ax,'on');
    for v=1:2
        names={'cal','infl'}; x=rr(strcmp({rr.variant},names{v})); N=numel(x);
        if N==0, continue; end
        p=mean([x.correct]);
        z=1.95996398454005; den=1+z^2/N;
        mid=(p+z^2/(2*N))/den; half=z*sqrt(p*(1-p)/N+z^2/(4*N^2))/den;
        errorbar(ax,v,p,max(0,p-(mid-half)),max(0,(mid+half)-p),'o','Color',colors(v+1,:),'LineWidth',1.6);
        text(ax,v+.08,p,sprintf('%d/%d',sum([x.correct]),N),'FontSize',10);
    end
    set(ax,'XTick',[1 2],'XTickLabel',{'cal','infl'}); xlim(ax,[.5 2.7]); ylim(ax,[0 1.07]);
    ylabel(ax,'Rank accuracy; conditional Wilson 95% interval'); grid(ax,'on'); box(ax,'on');
    title(ax,'P1: new samples; one shared calibration');
    annotation(fig,'textbox',[.02 .002 .96 .035],'String',note,'EdgeColor','none','FontSize',8);
    export_figure(fig,fullfile(folder,'uhd_rank_accuracy')); close(fig);
end
fid=fopen(fullfile(folder,'FIGURE_NOTES.txt'),'w'); assert(fid>=0);
clean=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\nNatural logs; display floor %.3g. Raw zero losses remain zero in CSV.\n',note,c.logPlotFloor);
fprintf(fid,'Rank-sweep curves use MEAN RAW loss on a logarithmic axis; error bars are +/-1 MCSE, not 95% CIs.\n');
fprintf(fid,'All finite nonconverged fits are included and counted. Failed fits have no drawable loss; inspect summary N.\n');
fprintf(fid,'Eq.31 is evaluated per time; signalHS is sqrt(mean squared frame error). Eq.30 uses population factor variance.\n');
fprintf(fid,'Oracle/plugin policies with equal rank reuse an identical fit; times are not additive over policies.\n');
fprintf(fid,'All paired MCSE and rank intervals condition on the one shared calibration batch.\n');
end
function z=to_log(z,floorValue)
z=z(isfinite(z)); z=log(max(z,floorValue));
end
function legend_keys(ax,colors,names)
h=gobjects(1,numel(names));
for j=1:numel(names), h(j)=plot(ax,NaN,NaN,'s','MarkerFaceColor',colors(j,:),'Color',colors(j,:)); end
legend(ax,h,names,'Location','best');
end
function export_figure(fig,path)
set(fig,'PaperPositionMode','auto'); print(fig,[path,'.png'],'-dpng','-r170');
print(fig,[path,'.pdf'],'-dpdf','-bestfit'); savefig(fig,[path,'.fig']);
end
