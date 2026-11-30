function recovery_diagnostics(c)
rows=struct([]);fid=fopen(fullfile(c.root,'COEFFICIENT_RECOVERY_DIAGNOSTICS_ZH.md'),'w');clean=onCleanup(@()fclose(fid));
fprintf(fid,'# 为什么同一组载荷会有很不同的重建结果\n\n令 V 为完整 CP 字典、U 为各模态 dual 的CP字典。Han式恢复为 f=Uᵀz，重建为 VUᵀz；联合最小二乘为 f=(VᵀV)⁻¹Vᵀz，重建为 V(VᵀV)⁻¹Vᵀz。前者通常是斜投影，后者是正交投影。两者在严格CP信号空间内都能恢复系数，但对空间外的变化/误差可能有完全不同的放大。\n\n不构造d×d投影矩阵即可计算：G=VᵀV、H=UᵀU，均由模态Gram的Hadamard积得到；||VUᵀ||F²=trace(GH)，联合LS正交投影的平方Frobenius范数为r。下表给出 trace(GH)/r。它只度量固定载荷下各向同性扰动的几何放大，相当于理想iid单位方差输入的总重建能量相对LS的倍数；不是ERA5真实噪声方差估计，也不是误差归因的完整证明。\n\n| 季节 | 方法 | 状态 | 最小mode rcond | 字典rcond | dual几何放大/LS |\n|---|---|---|---|---|---|\n');
for s=1:4,for alg={'cpca','hope'}
 file=fullfile(c.root,'results',c.names{s},['model_' alg{1} '.mat']);z=load(file);m=z.model;r=m.rank;G=ones(r);H=ones(r);rc=NaN;gain=NaN;dualResidual=NaN;rowGains=[];
 if r>0&&~isempty(m.A)
  for k=1:3,G=G.*(m.A{k}'*m.A{k});end;rc=rcond(G);
  if isfield(m,'B')&&numel(m.B)==3
   cross=ones(r);for k=1:3,H=H.*(m.B{k}'*m.B{k});cross=cross.*(m.B{k}'*m.A{k});end;dualResidual=norm(cross-eye(r),'fro');gain=trace(G*H)/r;rowGains=diag(H)./diag(G\eye(r));assert(gain>=1-1e-7&&dualResidual<1e-4);
  end
 end
 minrc=NaN;if isfield(m,'mode_rcond'),minrc=min(m.mode_rcond);end
 row=struct('season',c.names{s},'algorithm',m.algorithm,'status',m.status,'rank',r,'min_mode_rcond',minrc,'dictionary_rcond',rc,'native_geometric_noise_gain_over_LS',gain,'native_left_inverse_residual',dualResidual,'min_coefficient_noise_gain_ratio',min([rowGains;NaN],[],'omitnan'),'max_coefficient_noise_gain_ratio',max([rowGains;NaN],[],'omitnan'));
 if isempty(rows),rows=row;else,rows(end+1)=row;end
 fprintf(fid,'| %s | %s | %s | %.3g | %.3g | %.4g |\n',row.season,row.algorithm,row.status,minrc,rc,gain);
end,end
writetable(struct2table(rows),fullfile(c.root,'coefficient_recovery_diagnostics.csv'));
fprintf(fid,'\n这些量说明：某些模态分别接近共线时，逐模态求逆可大幅放大扰动，而完整CP字典仍可能相对良态。因而postfit-LS的表示有用，并不能证明原生dual恢复有用；HOPE收敛也不保证这个放大量小。完整报告仍以原生和postfit-LS分别命名，不替换失败结果。\n');
end
