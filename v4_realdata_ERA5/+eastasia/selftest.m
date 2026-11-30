function selftest()
c=eastasia.config();rng(741);t=datetime(2025,4,1,'TimeZone','UTC')+hours((0:79)');des=eastasia.design(t);Y=randn(180,80);K=seasonal.project_gram(Y'*Y,des.Q);H=4;
for h=1:H
 G=eastasia.build_gh(K,180,t,H,h,des.Q);G0=seasonal.build_gh(K,180,H,h,des.Q);assert(norm(G-G0,'fro')<1e-11);
end
% Gapped temporal expectation must match the explicit projection matrix.
tgap=t;tgap(41:end)=tgap(41:end)+days(200);dg=eastasia.design(tgap);P=eye(80)-dg.Q*dg.Q';Yp=Y*P;Kg=Yp'*Yp;
for h=1:H
 [a,b]=eastasia.pairs(tgap,h,H);assert(numel(a)==72);assert(all(tgap(b)-tgap(a)==hours(h)));s=trace(Kg)/(180*74);
 direct=sqrt(180/(2*numel(a)))/s*(Yp(:,b)'*Yp(:,a)/180+Yp(:,a)'*Yp(:,b)/180-s*(P(b,a)+P(a,b)));
 assert(norm(direct-eastasia.build_gh(Kg,180,tgap,H,h,dg.Q),'fro')<1e-10);
end
% cPCA: temporal reduction agrees with original for contiguous input and
% with dense spatial lag covariance for gapped input, including eigenvalues.
D=struct('storage','memory','Y',Yp,'Q',Kg,'d',180,'dims',[6 6 5],'n',80,'time',tgap,'starts',1,'counts',180);o=cpfm.options(struct('h',1,'recoverSignal',false));
f=eastasia.cpca(D,2,o,1000);[a,b]=eastasia.pairs(tgap,1);S=(Yp(:,a)*Yp(:,b)'+Yp(:,b)*Yp(:,a)')/(2*numel(a));ev=sort(eig((S+S')/2),'descend');assert(norm(f.eigenvalues-ev(1:2))<1e-9);
D.time=t;f=eastasia.cpca(D,2,o,1000);f0=logercp.stream_cpca(D,2,o,1000);assert(norm(f.eigenvalues-f0.eigenvalues)<1e-10);
% Exact representable tensor signals recover under both LS and original duals.
A={randn(6,2),randn(6,2),randn(5,2)};A=cellfun(@(a)a./vecnorm(a),A,'UniformOutput',false);F=randn(2,80);D.Y=cpfm.basis(A)*F;[fls,~]=era5exp.extract_coefficients(D,A);B=cellfun(@(a)cpfm.dual(a,0),A,'UniformOutput',false);fn=logercp.stream_scores(D,B);assert(norm(fls-F,'fro')<1e-10&&norm(fn-F,'fro')<1e-10);
% MAM and forecast dates, training-only extrapolation, raw NetCDF sentinels.
mt=eastasia.times('MAM');[a,b]=eastasia.pairs(mt,24,24);assert(numel(mt)==2208&&numel(a)==2160);assert(all(mt(b)-mt(a)==hours(24)));pt=eastasia.times('PILOT720');pd=eastasia.design(pt);future=eastasia.design(pt(end)+hours([6;24]),pd.reference);assert(norm(future.D(:,3:6)-[cos(2*pi*[5;23]/24),sin(2*pi*[5;23]/24),cos(4*pi*[5;23]/24),sin(4*pi*[5;23]/24)],'fro')<1e-12);
file=fullfile(c.processedRoot,'era5_t_20250401_01.nc');audit=jsondecode(fileread(strrep(file,'.nc','.audit.json')));
for j=1:numel(audit.sentinels),s=audit.sentinels(j);x=era5exp.read_one(c,file,s.time_index);assert(abs(double(x(s.latitude_index,s.longitude_index,s.pressure_index))-s.value)<1e-8);end
report=struct('status','PASS','tests',{{'contiguous companion equivalence','gapped explicit projected companion','gapped cPCA dense equivalence','contiguous cPCA original equivalence','LS and native dual exact synthetic recovery','MAM lag exclusion','train-only future design','NetCDF GRIB sentinels'}},'utc',char(datetime('now','TimeZone','UTC')));era5exp.json_write(fullfile(c.root,'validation','selftest.json'),report);disp('SELFTEST PASS');
end
