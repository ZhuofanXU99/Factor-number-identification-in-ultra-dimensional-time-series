function result=integration_test(c)
rng(8701);cc=c;cc.dims=[8 9 12];cc.d=prod(cc.dims);cc.latitude=linspace(20,60,8)';cc.longitude=linspace(-80,0,9)';cc.H=4;cc.rbar=4;cc.verbose=false;cc.hopeMaxIter=3;n=96;ds=seasonal.design(n);r=2;
A=cell(1,3);for k=1:3,[A{k},~]=qr(randn(cc.dims(k),r),0);end
f=filter(1,[1 -.9],randn(r,n),[],2);raw=230+randn(cc.d,6)*ds.D'+cpfm.basis(A)*f+randn(cc.d,n)*.01;beta=(raw*ds.Q)/ds.R';Z=raw-beta*ds.D';
D=struct('storage','memory','Y',Z,'Q',Z'*Z,'dims',cc.dims,'d',cc.d,'n',n,'starts',1:73:cc.d,'counts',[]);D.counts=min(73,cc.d-D.starts+1);tmp=fullfile(c.root,'validation','integration');if ~isfolder(tmp),mkdir(tmp);end
bg=struct('design',ds,'coefficients',beta,'mean',mean(raw,2),'time',datetime(2025,3,1,'TimeZone','UTC')+hours((0:n-1)'),'name','SYNTHETIC_INTEGRATION_ONLY','representative_rows',1:10,'representative_raw',raw(1:10,:),'regional_raw',zeros(12,n),'regional_background',zeros(12,n),'regional_residual',zeros(12,n),'monthly_daily_curve',zeros(12,24,3));
for l=1:12,ix=(l-1)*72+(1:72);bg.regional_raw(l,:)=mean(raw(ix,:),1);bg.regional_background(l,:)=mean(beta(ix,:),1)*ds.D';bg.regional_residual(l,:)=mean(Z(ix,:),1);end
model=struct('algorithm','cPCA','rank',r,'status','SUCCESS','A',{A},'details',struct());model=seasonal.recover(D,model,cc);metrics=seasonal.summarize(cc,D,bg,model,tmp);direct=Z-cpfm.basis(model.A)*model.scores;expected=1-sum(direct(:).^2)/sum(Z(:).^2);assert(abs(metrics.native.R2_anom-expected)<1e-12);assert(metrics.postfit_LS.R2_anom>=metrics.native.R2_anom-1e-12);
rec=cpfm.recover(reshape(Z,[cc.dims n]),model.A,model.B,false);assert(norm(rec.scores-model.scores,'fro')<1e-10);
sp=seasonal.spectra(D.Q,cc.d,cc.H,ds.Q,cc.rbar);o=loger.options();o.rbar=cc.rbar;[rank,path]=loger.scan_spectra(sp,.02,o);
seasonal.figures(cc,bg,rank,sp,path,{model,model},{metrics,metrics},tmp);
% Unequal rank, reordered and sign-flipped modes must match jointly.
B=A;for k=1:3,B{k}=B{k}(:,[2 1]);end;B{1}(:,1)=-B{1}(:,1);mt=seasonal.match_components(A,B);assert(size(mt.pairs,1)==2&&all(mt.pairs(:,2)==[2;1])&&max(abs(mt.pairs(:,3)-1))<1e-10);assert(max(mt.principal_angles_degrees)<1e-5);
Bt=cellfun(@(a)a(:,1),B,'UniformOutput',false);mt=seasonal.match_components(A,Bt);assert(size(mt.pairs,1)==1&&numel(mt.unmatched_a)==1);
result=struct('status','PASS','native_R2_direct_error',abs(metrics.native.R2_anom-expected),'native_reference_error',norm(rec.scores-model.scores,'fro'),'metrics_and_figures','synthetic, not real ERA5','matching','permutation, sign, subspace and unequal-rank branches verified');era5exp.json_write(fullfile(c.root,'validation','integration_test.json'),result);
end
