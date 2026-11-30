function figures(c,bg,rank,sp,path,models,metrics,folder)
figdir=fullfile(folder,'figures');if ~isfolder(figdir),mkdir(figdir);end
set(groot,'defaultFigureVisible','off','defaultAxesFontSize',10,'defaultTextInterpreter','none','defaultLegendInterpreter','none');
f=figure('Position',[30 30 1200 800]);tiledlayout(2,2,'TileSpacing','compact');
nexttile;plot(1:c.H,loger.log_scores(sp.upper(:,1)),'-o',1:c.H,loger.log_scores(sp.lowerMagnitude(:,1)),'-s');yline(rank.cT,'k--');xline(rank.stopLag,'k:');xlabel('Lag (hour)');ylabel('Leading log score');legend('Upper','Lower','Calibrated threshold','Stop','Location','best');
nexttile;plot(1:c.H,[path.rPlus],'-o',1:c.H,[path.rMinus],'-s');xline(rank.stopLag,'k:');xlabel('Lag (hour)');ylabel('Branch count');legend('Upper','Lower','Location','best');
nexttile;j=rank.stopLag;plot(1:c.rbar+1,sp.upper(j,:),'-o',1:c.rbar+1,sp.lowerMagnitude(j,:),'-s');yline(rank.gateMagnitude,'k--');xlabel('Ordered edge');ylabel('Eigenvalue magnitude');
nexttile;plot(1:c.rbar,path(j).ratiosPlus,'-o',1:c.rbar,path(j).ratiosMinus,'-s');xlabel('Candidate rank');ylabel('Ridge log-score ratio');
sgtitle(sprintf('%s | Log-ER max | r=%d | %s at lag %d',bg.name,rank.rs,rank.status,rank.stopLag));emit(f,figdir,'rank_diagnostics');
% All levels remain in plotting data; representative maps use fixed 300 hPa.
coeff=reshape(bg.coefficients,[c.dims 6]);mu=reshape(bg.mean,c.dims);l=8;
f=figure('Position',[30 30 1300 760]);tiledlayout(2,3,'TileSpacing','compact');
nexttile;map(c,mu(:,:,l),'Season mean / K');nexttile;map(c,2*coeff(:,:,l,2),'Linear end-to-end change / K');nexttile;map(c,hypot(coeff(:,:,l,3),coeff(:,:,l,4)),'24 h amplitude / K');nexttile;map(c,hypot(coeff(:,:,l,5),coeff(:,:,l,6)),'12 h amplitude / K');
nexttile;plot(bg.time,bg.regional_raw(l,:),bg.time,bg.regional_background(l,:));ylabel('K');legend('Area mean temperature','Fitted background','Location','best');
nexttile;plot(bg.time,bg.regional_residual(l,:));ylabel('K');title('Area mean residual');sgtitle(sprintf('%s | seasonal background | 300 hPa',bg.name));emit(f,figdir,'background');
f=figure('Position',[30 30 1250 750]);tiledlayout(2,3,'TileSpacing','compact');
for p=1:3,l=[1 8 12];l=l(p);nexttile;curves=squeeze(bg.monthly_daily_curve(l,:,:));plot(0:23,curves-mean(curves,1));xlabel('UTC hour');ylabel('K relative to monthly mean');title(sprintf('%d hPa: monthly daily shape',c.pressure(l)));legend('Month 1','Month 2','Month 3','Location','best');end
for p=1:3,l=[1 8 12];l=l(p);nexttile;v=bg.regional_residual(l,:);plot(0:168,acf(v,168));xlabel('Lag / hour');ylabel('ACF');title(sprintf('%d hPa: area residual',c.pressure(l)));end
sgtitle([bg.name ' | preprocessing diagnostics (not iid validation)']);emit(f,figdir,'daily_and_acf');
if isfield(bg,'representative_background')
 f=figure('Position',[30 30 1250 760]);tiledlayout(2,3,'TileSpacing','compact');levels=[1 8 12];
 for p=1:3,l=levels(p);j=(l-1)*9+5;nexttile;plot(bg.time,bg.representative_raw(j,:),bg.time,bg.representative_background(j,:));title(sprintf('Fixed 40N, 40W | %d hPa',c.pressure(l)));ylabel('K');legend('Observed','Background','Location','best');end
 for p=1:3,l=levels(p);j=(l-1)*9+5;nexttile;plot(bg.time,bg.representative_residual(j,:));ylabel('Residual / K');end
 sgtitle([bg.name ' | fixed central grid point']);emit(f,figdir,'fixed_point_background');
end
for m=1:2
 model=models{m};mt=metrics{m};alg=lower(model.algorithm);coefficientLabel='native';if ~isempty(mt.native)&&mt.native.R2_anom<0,coefficientLabel='native; negative R2 diagnostic';end;
 if isempty(mt.native)&&~isempty(mt.postfit_LS)
  model.scores=model.postfit_scores;model.weights=sqrt(mean(model.scores.^2,2));model.factors=model.scores./max(model.weights,realmin);mt.native=mt.postfit_LS;coefficientLabel='postfit-LS; native unavailable';
 end
 if isempty(mt.native)
  if ~isempty(model.A)
   for j=1:model.rank
    f=figure('Position',[30 30 1250 740]);tiledlayout(2,3);A=model.A;
    for k=1:3,nexttile;coords={c.latitude,c.longitude,c.pressure};if k<3,plot(coords{k},A{k}(:,j));else,plot(A{k}(:,j),coords{k});set(gca,'YDir','reverse','YScale','log');end;title(sprintf('Mode %d normalized loading',k));end
    levels=[1 8 12];for l=levels,nexttile;map(c,A{1}(:,j)*A{2}(:,j)'*A{3}(l,j),sprintf('%d hPa: unit loading, not K',c.pressure(l)));end
    sgtitle(sprintf('%s | %s component %d | native coefficients unavailable',bg.name,model.algorithm,j));emit(f,figdir,sprintf('%s_component_%02d',alg,j));
   end
  end
  continue;
 end
 f=figure('Position',[30 30 1250 800]);tiledlayout(2,2,'TileSpacing','compact');nexttile;plot(mt.native.layer_R2,c.pressure,'-o');set(gca,'YDir','reverse');xlabel('Anomaly R2');ylabel('hPa');nexttile;plot(mt.native.layer_RMSE,c.pressure,'-o');set(gca,'YDir','reverse');xlabel('Residual RMSE / K');ylabel('hPa');
 nexttile;l=8;plot(bg.time,bg.regional_residual(l,:),bg.time,mt.native.regional_reconstruction(l,:));ylabel('K');legend('Anomaly','CP common part','Location','best');title('300 hPa area mean');
 nexttile;v=bg.regional_residual(l,:)-mt.native.regional_reconstruction(l,:);plot(0:168,acf(v,168));xlabel('Lag / hour');ylabel('Residual ACF');sgtitle(sprintf('%s | %s | %s | %s | R2 %.3f',bg.name,model.algorithm,coefficientLabel,model.status,mt.native.R2_anom));emit(f,figdir,[alg '_reconstruction']);
 for j=1:model.rank
  f=figure('Position',[30 30 1350 1050]);tiledlayout(3,3,'TileSpacing','compact');A=model.A;scale=std(model.scores(j,:),0,2);ll=[1 8 12];maps=zeros(c.dims(1),c.dims(2),3);for p=1:3,maps(:,:,p)=A{1}(:,j)*A{2}(:,j)'*A{3}(ll(p),j)*scale;end;cl=max(abs(maps(:)));if cl==0,cl=1;end
  for p=1:3,nexttile;map(c,maps(:,:,p),sprintf('%d hPa / K per coefficient SD',c.pressure(ll(p))));clim([-cl cl]);colormap(gca,diverging());end
  nexttile;plot(c.latitude,A{1}(:,j));xlabel('Latitude');ylabel('Loading');nexttile;plot(c.longitude,A{2}(:,j));xlabel('Longitude');ylabel('Loading');nexttile;plot(A{3}(:,j),c.pressure,'-o');set(gca,'YDir','reverse','YScale','log');ylabel('Pressure / hPa');xlabel('Loading');
  nexttile;plot(bg.time,model.factors(j,:));ylabel('Normalized factor');xlabel('UTC date');nexttile;zoom=1:min(168,numel(bg.time));plot(bg.time(zoom),model.factors(j,zoom));title('Fixed first seven days');nexttile;plot(0:168,acf(model.factors(j,:),168));xlabel('Lag / hour');ylabel('Factor ACF');
  sgtitle(sprintf('%s | %s component %d/%d | %s | %s',bg.name,model.algorithm,j,model.rank,coefficientLabel,model.status));emit(f,figdir,sprintf('%s_component_%02d',alg,j));
 end
 if m==2&&isfield(model.details,'change')
  f=figure('Position',[30 30 1100 450]);tiledlayout(1,2);nexttile;semilogy(model.details.change);yline(c.hopeTol,'k--');xlabel('Iteration');ylabel('Projector change');nexttile;semilogy(model.details.modeRcond);xlabel('Iteration (0 = initialization)');ylabel('Mode Gram rcond');legend('Latitude','Longitude','Pressure','Location','best');sgtitle([bg.name ' | HOPE | ' model.status]);emit(f,figdir,'hope_iterations');
 end
end
plotdata=struct('background',bg,'rank',rank,'spectra',sp,'models',{models},'metrics',{metrics});save(fullfile(figdir,'plot_data.mat'),'plotdata','-v7.3');
end
function map(c,z,label)
imagesc(c.longitude,c.latitude,z);axis xy;axis tight;colorbar;xlabel('Longitude');ylabel('Latitude');title(label);
end
function a=acf(v,L)
Lvalid=min(L,numel(v)-1);v=v(:)-mean(v);den=v'*v;a=nan(L+1,1);if den==0,return;end;for h=0:Lvalid,a(h+1)=v(1:end-h)'*v(h+1:end)/den;end
end
function emit(f,folder,name)
set(findall(f,'Type','Text'),'Interpreter','none');
exportgraphics(f,fullfile(folder,[name '.png']),'Resolution',140);exportgraphics(f,fullfile(folder,[name '.pdf']),'ContentType','vector');close(f);
end

function cm=diverging()
z=linspace(0,1,129)';cm=[.15+.85*z .3+.7*z ones(129,1);ones(128,1) 1-.8*z(2:end) 1-.85*z(2:end)];
end
