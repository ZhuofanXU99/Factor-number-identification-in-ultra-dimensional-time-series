function cal=finalize_calibration(c,name)
[key,meta,folder]=eastasia.calibration_key(c,name);file=fullfile(folder,'calibration.mat');if isfile(file),s=load(file,'cal');cal=s.cal;assert(strcmp(cal.key,key));return;end
bc=c.Bcal;if strcmp(name,'PILOT720'),bc=c.Bpilot;end
draws=cell(bc+c.Bcheck,1);for i=1:numel(draws),s=load(fullfile(folder,sprintf('draw_%04d.mat',i)));assert(strcmp(s.key,key));draws{i}=s.draw;end
M=cellfun(@(z)z.M,draws);k=ceil((bc+1)*(1-c.alpha));ss=sort(M(1:bc));bare=ss(k);floorValue=meta.T^(-2/3)/2;cT=max(bare,floorValue);
finalRank=zeros(c.Bcheck,1);rankStatus=cell(c.Bcheck,1);gate=false(c.Bcheck,1);firstZero=false(c.Bcheck,1);
for b=1:c.Bcheck
 draw=draws{bc+b};gate(b)=draw.M>cT;firstZero(b)=all(loger.log_scores([draw.up(1),draw.lo(1)])<=cT);
 if firstZero(b),rankStatus{b}='accepted';continue;end
 rng(draw.seed,'twister');time=eastasia.times(name);ds=eastasia.design(time);K=seasonal.project_gram(loger.wishart_gram(numel(time),c.d),ds.Q);sp=eastasia.spectra(K,c.d,time,c.H,ds.Q,c.rbar);o=loger.options();o.rbar=c.rbar;o.pairTol=c.pairTol;rr=loger.scan_spectra(sp,cT,o);finalRank(b)=rr.rs;rankStatus{b}=rr.status;
end
cal=struct('status','VERIFIED','name',name,'signature',meta,'key',key,'N',meta.N,'T',meta.T,'Bcal',bc,'Bcheck',c.Bcheck,'order_index',k,'bare_quantile',bare,'positive_floor',floorValue,'cT',cT,'any_gate_open_count',sum(gate),'any_gate_open_rate',mean(gate),'any_gate_open_wilson95',wilson(sum(gate),c.Bcheck),'final_positive_count',sum(finalRank>0),'final_positive_rate',mean(finalRank>0),'final_positive_wilson95',wilson(sum(finalRank>0),c.Bcheck),'finalRank',finalRank,'rankStatus',{rankStatus},'max_eigen_residual',max(cellfun(@(z)z.maxResidual,draws)),'fallback_count',sum(cellfun(@(z)z.fallbackCount,draws)),'total_draw_cpu_seconds',sum(cellfun(@(z)z.seconds,draws)));
save(file,'cal','M');era5exp.json_write(fullfile(folder,'calibration.json'),cal);fprintf('CALIBRATION_READY %s cT=%.8g gate=%d/%d positive=%d/%d\n',name,cT,sum(gate),c.Bcheck,sum(finalRank>0),c.Bcheck);
end
function ci=wilson(k,n)
z=1.95996398454;p=k/n;a=(p+z^2/(2*n))/(1+z^2/n);b=z*sqrt(p*(1-p)/n+z^2/(4*n^2))/(1+z^2/n);ci=[max(0,a-b) min(1,a+b)];
end
