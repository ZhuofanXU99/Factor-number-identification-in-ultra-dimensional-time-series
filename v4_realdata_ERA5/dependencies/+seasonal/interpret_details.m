function interpret_details(c)
rows=struct([]);comparison=struct([]);fid=fopen(fullfile(c.root,'COMPONENT_INTERPRETATION_ZH.md'),'w');clean=onCleanup(@()fclose(fid));
fprintf(fid,'# 四季成分的数值描述\n\n以下描述来自全部自动选中成分，采用固定符号与单位范数；正负方向可整体翻转，物理解释应依赖相对空间/垂直关系。经纬度峰值指载荷绝对值最大位置，不意味着该区域之外没有贡献。最大逐格点变化为原生系数增加一标准差时的 K 变化幅度，不能相加为总解释率。未收敛 HOPE 只作诊断。\n\n');
for s=1:4
 name=c.names{s};folder=fullfile(c.root,'results',name);models=cell(1,2);fprintf(fid,'## %s\n\n',name);
 for m=1:2
  algs={'cpca','hope'};z=load(fullfile(folder,['model_' algs{m} '.mat']));model=z.model;models{m}=model;
  fprintf(fid,'**%s：%s，r=%d。**\n\n',model.algorithm,model.status,model.rank);met=load(fullfile(folder,['metrics_' algs{m} '.mat']));if ~isempty(met.metrics.native)&&met.metrics.native.R2_anom<0,fprintf(fid,'该方法的dual重建R²为负（%.4g）；下列原生系数/贡献仅用于诊断放大与抵消，不据此作可靠物理模式解释。\n\n',met.metrics.native.R2_anom);end;
  coefficientConvention='native';
  if strcmp(model.native_status,'UNAVAILABLE')
   if strcmp(model.postfit_status,'UNAVAILABLE'),fprintf(fid,'原生及postfit系数均不可用，不作因子变化解释。\n\n');continue;end
   fprintf(fid,'原生mode-dual系数不可用；以下明确采用 **postfit-LS辅助表示**，不是原生Han恢复的成功结果。\n\n');model.scores=model.postfit_scores;coefficientConvention='postfit-LS';
  end
  if model.rank==0,fprintf(fid,'合法零阶；本配置没有返回需要展示的共同成分。\n\n');continue;end
  fprintf(fid,'| 成分 | 纬度峰 | 经度峰 | 气压峰 | 100/500 hPa相位 | 最大1SD贡献 K | 因子ACF(24h) |\n|---|---|---|---|---|---|---|\n');
  for j=1:model.rank
   A=model.A;[~,i1]=max(abs(A{1}(:,j)));[~,i2]=max(abs(A{2}(:,j)));[~,i3]=max(abs(A{3}(:,j)));f=model.scores(j,:);sd=std(f,0,2);f=f-mean(f);den=sum(f.^2);ac=zeros(1,3);lags=[6 24 72];for k=1:3,h=lags(k);ac(k)=sum(f(1:end-h).*f(1+h:end))/den;end
   contribution=sd*max(abs(A{1}(:,j)))*max(abs(A{2}(:,j)))*max(abs(A{3}(:,j)));sgn=sign(A{3}(1,j)*A{3}(12,j));phase='同相';if sgn<0,phase='反相';elseif sgn==0,phase='零载荷';end
   row=struct('season',name,'algorithm',model.algorithm,'status',model.status,'coefficient_convention',coefficientConvention,'component',j,'latitude_abs_peak',c.latitude(i1),'longitude_abs_peak',c.longitude(i2),'pressure_abs_peak_hpa',c.pressure(i3),'vertical_sign_100_500',sgn,'coefficient_sd',sd,'max_grid_1sd_K',contribution,'factor_acf6',ac(1),'factor_acf24',ac(2),'factor_acf72',ac(3),'loading_pressure_100',A{3}(1,j),'loading_pressure_300',A{3}(8,j),'loading_pressure_500',A{3}(12,j));if isempty(rows),rows=row;else,rows(end+1)=row;end
   fprintf(fid,'| %d | %.2f°N | %.2f°W | %d hPa | %s | %.4g | %.3f |\n',j,c.latitude(i1),abs(c.longitude(i2)),c.pressure(i3),phase,contribution,ac(2));
  end
  fprintf(fid,'\n');
 end
 if ~isempty(models{1}.A)&&~isempty(models{2}.A)
  mt=seasonal.match_components(models{1}.A,models{2}.A);mt.season=name;mt.cpca_status=models{1}.status;mt.hope_status=models{2}.status;if isempty(comparison),comparison=mt;else,comparison(end+1)=mt;end
  if ~isempty(mt.pairs),fprintf(fid,'两方法在描述性阈值0.5下匹配 %d 对成分，匹配相似度范围 %.3f–%.3f。该匹配不能替代 HOPE 收敛检验。\n\n',size(mt.pairs,1),min(mt.pairs(:,3)),max(mt.pairs(:,3)));end
 end
end
if ~isempty(rows),writetable(struct2table(rows),fullfile(c.root,'component_summary.csv'));end
save(fullfile(c.root,'within_season_method_matching.mat'),'comparison');era5exp.json_write(fullfile(c.root,'within_season_method_matching.json'),comparison);
fprintf(fid,'## 解读边界\n\n这些是加载结构与时间依赖的直接描述，没有将成分预先命名为NAO、阻塞、极涡或其他气象系统。因子较高的24h ACF可以来自天气过程持续性，并不证明仍存在日周期；判断日周期应结合谐波幅度和频谱。压力层不代表等距高度，100–500hPa也不是近地面温度。\n');
end
