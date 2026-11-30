function ws_fit(season)
% Refit the complete pipeline twice: development train, final train+validation.
[root,c,p]=ws_setup();s=p.cases(strcmp({p.cases.case_id},season));
meta=jsondecode(fileread(fullfile(root,'cache',season,'metadata.json')));
assert(meta.n==s.total_n&&meta.d==c.d);
for phase={'development','final'}
 name=phase{1};folder=fullfile(root,'results',season,name);if ~isfolder(folder),mkdir(folder);end
 if isfile(fullfile(folder,'complete.json')),fprintf('CACHED %s %s\n',season,name);continue;end
 if strcmp(name,'development'),n=s.train_n;else,n=s.final_n;end
 timer=tic;T=n-p.er3.H;
 time=datetime(meta.start_unix+(0:n-1)'*3600,'ConvertFrom','posixtime','TimeZone','UTC');
 des=eastasia.design(time);
 fid=fopen(meta.binary_path,'r','ieee-le');assert(fseek(fid,meta.offset_hours*c.d*4,'bof')==0);[X,count]=fread(fid,[c.d,n],'single=>double');fclose(fid);assert(count==c.d*n);
 starts=1:c.blockRows:c.d;counts=min(c.blockRows,c.d-starts+1);Q=zeros(n);background=zeros(c.d,6);energy=0;
 for b=1:numel(starts)
  ix=starts(b)+(0:counts(b)-1);raw=X(ix,:);z=raw*des.Q; background(ix,:)=z/des.R';res=raw-z*des.Q';X(ix,:)=res;Q=Q+res'*res;energy=energy+sum(res(:).^2);
 end
 Q=(Q+Q')/2;orthogonality=norm(Q*des.Q,'fro')/max(1,norm(Q,'fro'));assert(orthogonality<1e-10);
 fprintf('PREPROCESSED %s %s n=%d T=%d seconds=%.1f\n',season,name,n,T,toc(timer));
 sp=struct('T',T,'H',p.er3.H,'upper',zeros(p.er3.H,T),'lower',zeros(p.er3.H,T),'degenerate',false);
 for h=1:p.er3.H
  G=eastasia.build_gh(Q,c.d,time,p.er3.H,h,des.Q);ev=sort(eig(G),'descend');sp.upper(h,:)=ev';sp.lower(h,:)=-ev(end:-1:1)';
  if mod(h,6)==0,fprintf('SPECTRUM %s %s lag=%d seconds=%.1f\n',season,name,h,toc(timer));end
 end
 z=load(fullfile(root,'calibration',sprintf('T%d',T),'pool.mat'),'xi');xi=z.xi;
 cap=min([sum(sp.upper>0,2);sum(sp.lower>0,2)])-4;assert(cap>=24);
 [rank,path]=scan_method(sp,'er3',1,struct('erXi',xi),cap,p.er3.pairTol);assert(~rank.anyNoPlateau&&~rank.anyConfirmedAtCap);
 R=max([24;rank.rHat]);assert(R>0&&R<n-6);
 save(fullfile(folder,'selection.mat'),'sp','rank','path','cap','xi','-v7');
 writetable(struct2table(path),fullfile(folder,'rank_path.csv'));
 era5exp.json_write(fullfile(folder,'rank.json'),rank);
 fprintf('RANK %s %s ER3=%d R=%d sides=%d,%d\n',season,name,rank.rHat,R,rank.rPlusStop,rank.rMinusStop);
 D=struct('storage','memory','dims',c.dims,'d',c.d,'n',n,'time',time,'Q',Q,'starts',starts,'counts',counts,'Y',X);
 [VV,LL]=eig(Q);[lambda,ix]=sort(diag(LL),'descend');lambda=lambda(1:R);VV=VV(:,ix(1:R));eof_basis=X*(VV./sqrt(lambda)');clear VV LL ix;
 eof_orthogonality=norm(eof_basis'*eof_basis-eye(R),'fro');assert(eof_orthogonality<1e-8);
 o=cpfm.options(struct('h',1,'gramFloor',0,'recoverSignal',false));cp=eastasia.cpca(D,R,o,c.memoryMiB);cp_basis=cpfm.basis(cp.A);
 Gcp=cp_basis'*cp_basis;condition=rcond(Gcp);assert(condition>1e-10);
 cp_cross=cp_basis'*X;eof_scores=eof_basis'*X;
 w=era5exp.weights(c.latitude,c.dims);w=w(:);
 weighted_energy=w'*sum(X.^2,2);
 time_unix=posixtime(time);design=des.D;reference_origin=posixtime(des.reference.origin);reference_center=des.reference.center;reference_scale=des.reference.scale;
 rank_value=rank.rHat;dims=c.dims;latitude=c.latitude;longitude=c.longitude;pressure=c.pressure;
 % Numeric-only HDF5 artifacts allow independent Python projection and scoring.
 save(fullfile(folder,'model.mat'),'eof_basis','cp_basis','background','eof_scores','cp_cross','Gcp','time_unix','design','reference_origin','reference_center','reference_scale','rank_value','dims','latitude','longitude','pressure','weighted_energy','lambda','-v7.3');
 save(fullfile(folder,'cp_factors.mat'),'cp','-v7');
 clear X D eof_basis cp_basis background;
 audit=struct('season',season,'phase',name,'n',n,'T',T,'ER3_rank',rank.rHat,'search_cap',cap,'xi',xi,'max_fitted_rank',R,'background_orthogonality',orthogonality,'eof_orthogonality',eof_orthogonality,'cp_dictionary_rcond',condition,'cp_lift_residual',cp.eigInfo.liftResidual,'seconds',toc(timer),'raw_sha256',meta.raw_sha256,'protocol_sha256',loger.file_sha256(fullfile(root,'protocol.json')));
 era5exp.json_write(fullfile(folder,'complete.json'),audit);
 fprintf('FIT_COMPLETE %s %s seconds=%.1f\n',season,name,toc(timer));
end
end
