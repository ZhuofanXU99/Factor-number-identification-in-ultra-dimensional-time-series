function report=selftest(c)
rng(c.seed,'twister');n=72;d=360;H=8;ds=seasonal.design(n);Q=ds.Q;P=eye(n)-Q*Q';X=randn(d,n);Z=X-(X*Q)*Q';K=seasonal.project_gram(X'*X,Q);
report=struct('status','RUNNING');report.gram_relative_error=norm(K-Z'*Z,'fro')/norm(K,'fro');assert(report.gram_relative_error<1e-12);report.orthogonality=norm(Z*Q,'fro')/norm(Z,'fro');assert(report.orthogonality<1e-12);
maxerr=0;for h=1:H
 [G,s2]=seasonal.build_gh(K,d,H,h,Q);T=n-H;E=P(h+(1:T),1:T);C=Z(:,h+(1:T))'*Z(:,1:T)/d;exact=sqrt(d/(2*T))/s2*(C+C'-s2*(E+E'));maxerr=max(maxerr,norm(G-exact,'fro')/norm(exact,'fro'));
end
report.gh_relative_error=maxerr;assert(maxerr<1e-12);
% Mean-only adapter must recover the verified old correction exactly.
qm=ones(n,1)/sqrt(n);Km=seasonal.project_gram(X'*X,qm);report.old_adapter_error=norm(seasonal.build_gh(Km,d,H,3,qm)-era5exp.build_centered_gh(Km,d,H,3),'fro');assert(report.old_adapter_error<1e-10);
% Full dense eig and production edges agree, including branch decisions.
sp=seasonal.spectra(K,d,H,Q,4);for h=1:H
 ev=sort(eig(seasonal.build_gh(K,d,H,h,Q)),'descend');assert(max(abs(sp.upper(h,:)'-ev(1:5)))<1e-8);assert(max(abs(sp.lowerMagnitude(h,:)'+ev(end:-1:end-4)))<1e-8);
end
% Independent draws: Wishart and direct Gaussian moments and score laws.
nm=24;dm=96;des=seasonal.design(nm);Pm=eye(nm)-des.Q*des.Q';B=600;meanD=zeros(nm);meanW=meanD;trD=zeros(B,1);trW=trD;scD=trD;scW=trD;
for b=1:B
 E=randn(dm,nm);kd=seasonal.project_gram(E'*E,des.Q);kw=seasonal.project_gram(loger.wishart_gram(nm,dm),des.Q);meanD=meanD+kd/dm/B;meanW=meanW+kw/dm/B;trD(b)=trace(kd);trW(b)=trace(kw);
 scD(b)=max(loger.log_scores(abs(eig(seasonal.build_gh(kd,dm,3,1,des.Q)))));scW(b)=max(loger.log_scores(abs(eig(seasonal.build_gh(kw,dm,3,1,des.Q)))));
end
report.direct_expected_gram_error=norm(meanD-Pm,'fro')/norm(Pm,'fro');report.wishart_expected_gram_error=norm(meanW-Pm,'fro')/norm(Pm,'fro');assert(max([report.direct_expected_gram_error report.wishart_expected_gram_error])<.05);
report.trace_means=[mean(trD) mean(trW)];report.trace_theory=dm*(nm-des.p);report.trace_variances=[var(trD) var(trW)];report.trace_variance_theory=2*dm*(nm-des.p);report.score_mean_difference=mean(scD)-mean(scW);report.score_mean_difference_se=sqrt(var(scD)/B+var(scW)/B);assert(abs(report.score_mean_difference)<6*report.score_mean_difference_se+.001);
% Known rank signal; stream contractions and native recovery are exact.
dims=[8 7 6];n=120;r=2;A=cell(1,3);for k=1:3,[A{k},~]=qr(randn(dims(k),r),0);end
f=zeros(r,n);for t=2:n,f(:,t)=.85*f(:,t-1)+randn(r,1);end
Y=cpfm.basis(A)*f+.01*randn(prod(dims),n);des=seasonal.design(n);Y=Y-(Y*des.Q)*des.Q';D=struct('storage','memory','Y',Y,'Q',Y'*Y,'dims',dims,'d',prod(dims),'n',n,'starts',1:50:prod(dims),'counts',[]);D.counts=min(50,D.d-D.starts+1);
Bmode=cellfun(@(a)cpfm.dual(a,0),A,'UniformOutput',false);for k=1:3
 out=logercp.stream_project(D,Bmode,k);for j=1:r,expected=cpfm.project_mode(cpfm.prepare(reshape(Y,[dims n])),Bmode,j,k);assert(norm(out((j-1)*dims(k)+(1:dims(k)),:)-expected,'fro')<1e-10);end
end
[cp,~]=era5exp.call_cpca(D,r,c);o=cpfm.options(struct('backend','dense','recoverSignal',false));ref=cpfm.cpca(reshape(Y,[dims n]),r,o);for k=1:3,assert(max(1-abs(sum(cp.A{k}.*ref.A{k},1)))<1e-8);end
ct=c;ct.hopeMaxIter=2;ct.verbose=false;[ho,~]=era5exp.call_hope(D,cp,ct);ref=cpfm.hope(reshape(Y,[dims n]),cp,struct('backend','dense','recoverSignal',false,'maxIter',2));for k=1:3,assert(max(1-abs(sum(ho.A{k}.*ref.A{k},1)))<1e-8);end
Dc=logercp.cache_dataset(D,'cached',1024);for k=1:3,assert(norm(logercp.stream_project(Dc,Bmode,k)-logercp.stream_project(D,Bmode,k),'fro')<1e-10);end
[hc,~]=era5exp.call_hope(Dc,cp,ct);for k=1:3,assert(max(1-abs(sum(ho.A{k}.*hc.A{k},1)))<1e-8);end
report.cached_contraction_verified=true;
scores=cpfm.basis(Bmode)'*Y;rr=cpfm.recover(reshape(Y,[dims n]),A,Bmode,false);assert(norm(scores-rr.scores,'fro')<1e-10);
% Coordinated norm/sign convention leaves V*scores unchanged.
AA=A;ss=scores;for k=1:3,for j=1:r,scale=(-1)^(k+j)*(1+k/10);AA{k}(:,j)=A{k}(:,j)*scale;ss(j,:)=ss(j,:)/scale;end,end
assert(norm(cpfm.basis(AA)*ss-cpfm.basis(A)*scores,'fro')<1e-10);
[zero,~]=era5exp.call_cpca(D,0,c);assert(all(cellfun(@isempty,zero.A)));bad=struct('A',{cellfun(@(z)[z z],A,'UniformOutput',false)});[failed,~]=era5exp.call_hope(D,bad,ct);assert(strcmp(failed.status,'failed'));assert(strcmp(ho.status,'nonconverged')||strcmp(ho.status,'ok'));
over=struct('A',{cellfun(@(d)randn(d,7),num2cell(dims),'UniformOutput',false)});[incompatible,~]=era5exp.call_hope(D,over,ct);assert(strcmp(incompatible.status,'rank_incompatible'));
o=loger.options();o.rbar=4;zsp=sp;zsp.upper(:)=0;zsp.lowerMagnitude(:)=0;zz=loger.scan_spectra(zsp,.02,o);assert(zz.rs==0&&zz.accepted);
strongsp=seasonal.spectra(D.Q,D.d,4,des.Q,4);so=loger.options();so.rbar=4;strong=loger.scan_spectra(strongsp,.02,so);assert(strong.anyGateOpen&&strong.rs>0);report.strong_fixture_selected_rank=strong.rs;report.strong_fixture_status=strong.status;
report.status='PASS';report.tests={'projected Gram vs direct regression','residual orthogonality','lag expectation correction','mean-only backward equivalence','dense eigen vs iterative edges','exact Wishart moments and score distribution','stream vs dense contractions','stream vs dense cPCA','two HOPE iterations vs native reference','native recovery','sign and scale invariance','zero rank and singular failure handling'};
era5exp.json_write(fullfile(c.root,'validation','selftest.json'),report);save(fullfile(c.root,'validation','selftest.mat'),'report','scD','scW','trD','trW');disp(report);
end
