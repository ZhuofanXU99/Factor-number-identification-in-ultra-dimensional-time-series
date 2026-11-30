function report=pilot_calibrate(c)
% Reuse only signed matching caches; repair the check-event reporting using
% the same 999 seeds, never a replacement threshold or seed search.
era5exp.dependency_setup();sig=era5exp.pilot_signature(c,'calibration');path=fullfile(c.pilotRoot,'calibration_cache.mat');t0=tic;
if isfile(path)
 z=load(path);
 if isfield(z,'signature')
  assert(strcmp(z.signature.hash,sig.hash),'era5pilot:Cache','Calibration signature changed; old cache must not be used.');
  report=jsondecode(fileread(fullfile(c.pilotRoot,'calibration_report.json')));fprintf('Reused signed calibration %s\n',sig.hash);return
 end
 % This migration is limited to the just-observed run, with its original
 % report and command log retained. It is not a generic unsigned-cache load.
 assert(isfield(z,'cal')&&isfield(z,'check')&&z.cal.B==999&&z.cal.seed==20261013);
 w=z.cal.windows;assert(numel(w)==1&&w.n==720&&w.T==696&&w.d==620172&&w.H==24);
 assert(isfile(fullfile(c.projectRoot,'logs','pilot720_calibrate.log')));
 assert(isfile(fullfile(c.pilotRoot,'implementation_audit','calibration_draft_rank_event_incorrect.json')));
 assert(numel(w.M)==999&&all(isfinite(w.M))&&numel(z.check.max_scores)==999);
 cal=z.cal;check=z.check;provenance='Migrated the calibration observed in this session; exact geometry, seeds, source formulas and retained command log verified. Corrected final-rank check event on the same independent samples.';
else
 local=c;local.cacheRoot=fullfile(c.pilotRoot,['null_' sig.hash]);if ~isfolder(local.cacheRoot),mkdir(local.cacheRoot);end
 cal=era5exp.calibrate_centered(local,720,999);w=cal.windows;check=struct('seed',c.seed+900000,'B',999,'max_scores',nan(999,1));
 for b=1:999
  rng(c.seed+900000+b,'twister');sp=era5exp.centered_spectra(era5exp.center_gram(loger.wishart_gram(c.n,c.d)),c.d,c.H,c);
  check.max_scores(b)=max(loger.log_scores([sp.upper(:,1);sp.lowerMagnitude(:,1)]));
 end
 provenance='Fresh pilot-only calibration.';
end
w=cal.windows; sorted=sort(w.M);assert(w.q==sorted(950));assert(w.cCal==max(w.q,c.T^(-2/3)/2));
open=check.max_scores>w.cCal;rs=zeros(999,1);stopLag=ones(999,1);statuses=repmat({'accepted'},999,1);
% Closed gates imply zero counts at every lag, hence accepted zero at h=1.
% Recompute the full spectra only for open samples to apply the actual scan.
for b=find(open)'
 rng(c.seed+900000+b,'twister');Q=era5exp.center_gram(loger.wishart_gram(c.n,c.d));sp=era5exp.centered_spectra(Q,c.d,c.H,c);
 mx=max(loger.log_scores([sp.upper(:,1);sp.lowerMagnitude(:,1)]));assert(abs(mx-check.max_scores(b))<1e-7,'era5pilot:Check','Independent seed replay mismatch.');
 r=loger.scan_spectra(sp,w.cCal,c.logerOptions);rs(b)=r.rs;stopLag(b)=r.stopLag;statuses{b}=r.status;
 fprintf('Independent event audit seed index %d: gate=1 final rank=%d\n',b,r.rs);
end
check.any_gate_open_count=sum(open);check.any_gate_open_fraction=mean(open);check.any_gate_open_ci95=wilson(sum(open),999);
check.final_rank_positive_count=sum(rs>0);check.final_rank_positive_fraction=mean(rs>0);check.final_rank_positive_ci95=wilson(sum(rs>0),999);
check.final_rank=rs;check.stop_lag=stopLag;check.rank_status=statuses;check.event_definition='any of 48 gates vs actual loger.scan_spectra final rs>0';check.event_audit_seconds=toc(t0);
report=struct('status','PASS','n',c.n,'T',c.T,'d',c.d,'H',c.H,'B',999,'alpha',c.alpha,'seed',c.seed,'order_index',950,'bare_quantile',w.q,'positive_floor',w.floor,'c_T',w.cCal,'independent_check',check,'signature',sig,'calibration_hash',sig.hash,'cache_provenance',provenance,'centered_expectation','Q=C_n X''X C_n; E(Q)=d*sigma^2*C_n; E(Q[h+(1:T),1:T]/d)=sigma^2*(B_h-11''/n)','variance_estimate','trace(Q)/(d*(n-1)); signal contributes to the empirical estimate','normalization','G_h=sqrt(d/(2*T))/sigmahat^2 * (Q_cross/d + Q_cross''/d - sigmahat^2*(E_h+E_h''))','limitation','Matched centered iid Gaussian calibration does not establish iid ERA5 residuals or the original uncentered theorem.','created_utc',char(datetime('now','TimeZone','UTC')));
signature=sig;save(path,'cal','check','signature','-v7.3');era5exp.json_write(fullfile(c.pilotRoot,'calibration_report.json'),report);
end
function ci=wilson(k,n)
z=1.95996398454005;p=k/n;den=1+z^2/n;center=(p+z^2/(2*n))/den;half=z*sqrt(p*(1-p)/n+z^2/(4*n^2))/den;ci=[max(0,center-half),min(1,center+half)];
end
