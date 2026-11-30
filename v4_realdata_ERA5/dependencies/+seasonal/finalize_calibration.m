function cal=finalize_calibration(c,n)
 [key,meta]=seasonal.calibration_key(c,n);folder=fullfile(c.root,'cache',sprintf('null_n%d_%s',n,key(1:12)));bc=c.Bcal;if n==720,bc=c.Bpilot;end
 draws=cell(bc+c.Bcheck,1);for i=1:numel(draws),s=load(fullfile(folder,sprintf('draw_%04d.mat',i)));assert(strcmp(s.key,key));draws{i}=s.draw;end
 M=cellfun(@(z)z.M,draws);k=ceil((bc+1)*(1-c.alpha));ss=sort(M(1:bc));bare=ss(k);floorValue=(n-c.H)^(-2/3)/2;cT=max(bare,floorValue);
 finalRank=zeros(c.Bcheck,1);rankStatus=cell(c.Bcheck,1);gate=false(c.Bcheck,1);firstZero=false(c.Bcheck,1);
 for b=1:c.Bcheck
  draw=draws{bc+b};gate(b)=draw.M>cT;firstZero(b)=all(loger.log_scores([draw.up(1),draw.lo(1)])<=cT);
  if firstZero(b),rankStatus{b}='accepted';continue;end
  rng(draw.seed,'twister');ds=seasonal.design(n);K=seasonal.project_gram(loger.wishart_gram(n,c.d),ds.Q);sp=seasonal.spectra(K,c.d,c.H,ds.Q,c.rbar);o=loger.options();o.rbar=c.rbar;rr=loger.scan_spectra(sp,cT,o);finalRank(b)=rr.rs;rankStatus{b}=rr.status;
 end
 cal=struct('status','VERIFIED','pilot',n==720,'signature',meta,'key',key,'N',n,'T',n-c.H,'Bcal',bc,'Bcheck',c.Bcheck,'order_index',k,'bare_quantile',bare,'positive_floor',floorValue,'cT',cT,'any_gate_open_count',sum(gate),'any_gate_open_rate',mean(gate),'any_gate_open_wilson95',wilson(sum(gate),c.Bcheck),'final_positive_count',sum(finalRank>0),'final_positive_rate',mean(finalRank>0),'final_positive_wilson95',wilson(sum(finalRank>0),c.Bcheck),'zero_rank_rate',mean(finalRank==0),'first_lag_zero_count',sum(firstZero),'finalRank',finalRank,'rankStatus',{rankStatus},'max_eigen_residual',max(cellfun(@(z)z.maxResidual,draws)),'fallback_count',sum(cellfun(@(z)z.fallbackCount,draws)),'total_draw_cpu_seconds',sum(cellfun(@(z)z.seconds,draws)));
 save(fullfile(folder,'calibration.mat'),'cal','M','draws');era5exp.json_write(fullfile(folder,'calibration.json'),cal);fprintf('CALIBRATION_READY n=%d cT=%.9g gate=%d/%d positive=%d/%d\n',n,cT,sum(gate),c.Bcheck,sum(finalRank>0),c.Bcheck);
end
function ci=wilson(k,n)
z=1.95996398454;p=k/n;a=(p+z^2/(2*n))/(1+z^2/n);b=z*sqrt(p*(1-p)/n+z^2/(4*n^2))/(1+z^2/n);ci=[max(0,a-b) min(1,a+b)];
end
