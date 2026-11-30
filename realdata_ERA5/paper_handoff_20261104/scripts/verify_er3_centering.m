function verify_er3_centering()
% Targeted algebra checks against the exact packaged empirical implementation.
% No model fitting or real-data forecast scores are changed.
root=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'provenance','source_code'));
assert(strcmp(which('eastasia.build_gh'),fullfile(root,'provenance','source_code','+eastasia','build_gh.m')));
rng(20261104,'twister');n=96;d=137;H=24;X=randn(d,n);
base=datetime(2025,3,1,'TimeZone','UTC')+hours((0:n-1)');
rows=struct([]);
for kind={'contiguous','gapped','no_background'}
 name=kind{1};time=base;
 if strcmp(name,'gapped'),time(49:end)=time(49:end)+days(100);end
 des=eastasia.design(time);U=des.Q;
 if strcmp(name,'no_background'),U=zeros(n,0);end
 p=size(U,2);M=eye(n)-U*U';Y=X*M;K=Y'*Y;
 [rotation,~]=qr(randn(p));Ur=U*rotation;
 for h=[1 6 12 24]
  [a,b]=eastasia.pairs(time,h,H);T=numel(a);
  [G,s2]=eastasia.build_gh(K,d,time,H,h,U);
  expected_s2=sum(Y(:).^2)/(d*(n-p));
  direct=sqrt(d/(2*T))/expected_s2*(Y(:,b)'*Y(:,a)/d+Y(:,a)'*Y(:,b)/d-expected_s2*(M(b,a)+M(a,b)));
  B=double(b==a');E=B-U(b,:)*U(a,:)';C=K(b,a)/d;
  plain=sqrt(d/(2*T))/s2*(C+C'-s2*(B+B'));
  correction=sqrt(d/(2*T))*(U(b,:)*U(a,:)'+U(a,:)*U(b,:)');
  noiseK=d*2.5*M;
  zeroG=eastasia.build_gh(noiseK,d,time,H,h,U);
  rotated=eastasia.build_gh(K,d,time,H,h,Ur);
  er=norm(G-direct,'fro')/max(1,norm(direct,'fro'));
  delta=norm((G-plain)-correction,'fro')/max(1,norm(G,'fro'));
  assert(er<1e-12&&delta<1e-12);
  assert(norm(E-M(b,a),'fro')<1e-12);
  assert(abs(s2-expected_s2)<1e-12);
  assert(norm(zeroG,'fro')<1e-10&&norm(G-rotated,'fro')<1e-10);
  assert(all(time(b)-time(a)==hours(h)));
  if strcmp(name,'gapped'),assert(T==48);else,assert(T==72);end
  if p==0,assert(norm(G-plain,'fro')<1e-12);
  else,assert(norm(G-plain,'fro')>1e-3);end
  rows=[rows struct('case_name',name,'lag',h,'n',n,'p',p,'T',T,...
   'projector_formula_relative_error',er,'correction_identity_relative_error',delta,...
   'noise_expectation_G_fro',norm(zeroG,'fro'),...
   'omitting_projection_G_difference_fro',norm(G-plain,'fro'),...
   'basis_rotation_G_difference_fro',norm(G-rotated,'fro'))];
 end
end
report=struct('status','PASS','matlab_version',version,...
 'implementation',which('eastasia.build_gh'),...
 'scope','Deterministic finite-dimensional algebra on synthetic arrays, not a real-data refit or proof of GOE calibration under ERA5 noise.',...
 'checks',rows);
fid=fopen(fullfile(root,'check','er3_centering.json'),'w');
assert(fid>=0);cleaner=onCleanup(@()fclose(fid));
fprintf(fid,'%s\n',jsonencode(report,'PrettyPrint',true));
fprintf('ER3_CENTERING_PASS: %d checks; maximum projector relative error %.3g\n',...
 numel(rows),max([rows.projector_formula_relative_error]));
end
