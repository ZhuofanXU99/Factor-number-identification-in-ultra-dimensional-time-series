function metrics=summarize(c,D,bg,model,folder)
metrics=struct('algorithm',model.algorithm,'status',model.status,'rank',model.rank,'native',[],'postfit_LS',[]);
for whichScore=1:2
 if whichScore==1,scores=model.scores;available=~strcmp(model.native_status,'UNAVAILABLE');label='native';else,scores=model.postfit_scores;available=~strcmp(model.postfit_status,'UNAVAILABLE');label='postfit_LS';end
 if ~available,continue;end
 V=cpfm.basis(model.A);acc=zeros(12,7);weighted=zeros(1,7);predRegion=zeros(12,D.n);ns=c.dims(1)*c.dims(2);W=repmat(cosd(c.latitude),c.dims(2),1);W=W/sum(W);
 for b=1:numel(D.starts)
  ix=D.starts(b)+(0:D.counts(b)-1);z=logercp.read_block(D,b);shat=V(ix,:)*scores;err=z-shat;[lat,~,lev]=ind2sub(c.dims,ix);weights=cosd(c.latitude(lat));
  for l=unique(lev)
   mask=lev==l;zz=z(mask,:);ee=err(mask,:);vv=shat(mask,:);bgc=bg.coefficients(ix(mask),:)*bg.design.D'-bg.mean(ix(mask));base=zz+bgc;
   acc(l,:)=acc(l,:)+[sum(zz(:).^2) sum(ee(:).^2) sum(abs(ee(:))) numel(ee) sum(base(:).^2) sum(vv(:).^2) sum(bgc(:).^2)];
   local=mod(ix(mask)-1,ns)+1;predRegion(l,:)=predRegion(l,:)+W(local)'*vv;
  end
  bgc=bg.coefficients(ix,:)*bg.design.D'-bg.mean(ix);base=z+bgc;
  weighted=weighted+[sum(weights.*sum(z.^2,2)) sum(weights.*sum(err.^2,2)) sum(weights.*sum(abs(err),2)) sum(weights)*D.n sum(weights.*sum(base.^2,2)) sum(weights.*sum(shat.^2,2)) sum(weights.*sum(bgc.^2,2))];
 end
 totals=sum(acc,1);m=struct('R2_anom',1-totals(2)/totals(1),'RMSE_K',sqrt(totals(2)/totals(4)),'MAE_K',totals(3)/totals(4),'R2_background',1-totals(1)/totals(5),'R2_background_CP',1-totals(2)/totals(5),'weighted_R2_anom',1-weighted(2)/weighted(1),'weighted_RMSE_K',sqrt(weighted(2)/weighted(4)),'weighted_MAE_K',weighted(3)/weighted(4),'weighted_R2_background',1-weighted(1)/weighted(5),'weighted_R2_background_CP',1-weighted(2)/weighted(5),'layer_accumulators',acc,'total_accumulators',totals,'weighted_accumulators',weighted,'layer_R2',1-acc(:,2)./acc(:,1),'layer_RMSE',sqrt(acc(:,2)./acc(:,4)),'layer_MAE',acc(:,3)./acc(:,4),'regional_reconstruction',predRegion,'representative_reconstruction',V(bg.representative_rows,:)*scores);
 repResidual=bg.representative_raw-bg.coefficients(bg.representative_rows,:)*bg.design.D'-m.representative_reconstruction;
 repResidual=repResidual-mean(repResidual,2);den=sum(repResidual.^2,2);m.representative_mean_acf1=mean(sum(repResidual(:,1:end-1).*repResidual(:,2:end),2)./den,'omitnan');m.representative_mean_acf24=mean(sum(repResidual(:,1:end-24).*repResidual(:,25:end),2)./den,'omitnan');
 metrics.(label)=m;
 layer=table(c.pressure,m.layer_R2,m.layer_RMSE,m.layer_MAE,'VariableNames',{'pressure_hpa','R2_anom','RMSE_K','MAE_K'});writetable(layer,fullfile(folder,[lower(model.algorithm) '_' label '_layer.csv']));
end
metrics.loading_coordinates=sum(c.dims)*model.rank;metrics.factor_coordinates=D.n*model.rank;metrics.background_coefficients=6*c.d;metrics.total_numeric_model_coordinates=metrics.loading_coordinates+metrics.factor_coordinates+metrics.background_coefficients;
save(fullfile(folder,['metrics_' lower(model.algorithm) '.mat']),'metrics');
end
