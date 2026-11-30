function [D,bg]=prepare(c,name,n)
if nargin<2,for s=1:4,seasonal.prepare(c,c.names{s},c.N(s));end;return;end
folder=fullfile(c.root,'results',name);if ~isfolder(folder),mkdir(folder);end
file=fullfile(folder,'prepared.mat');manifest=jsondecode(fileread(fullfile(c.root,'data','DATA_MANIFEST.json')));assert(strcmp(manifest.status,'VERIFIED'));idx=era5exp.time_index(c);
if strcmp(name,'PILOT'),start=datetime(2025,3,1,'TimeZone','UTC');else,j=find(strcmp(c.names,name));start=datetime(c.starts{j},'TimeZone','UTC');end
hit=idx.time>=start&idx.time<start+hours(n);ix=find(hit);assert(numel(ix)==n&&all(diff(idx.time(ix))==hours(1)));des=seasonal.design(n);
manifestHash=loger.file_sha256(fullfile(c.root,'data','DATA_MANIFEST.json'));signature=seasonal.digest([manifestHash manifest.index_sha256 seasonal.digest(des.D) loger.file_sha256(which('seasonal.prepare'))]);
if isfile(file),z=load(file);assert(strcmp(z.signature,signature),'Preparation signature mismatch');D=z.D;bg=z.bg;fprintf('PREPARE_REUSED %s\n',name);return;end
tt=tic;fprintf('PREPARE_READ %s N=%d\n',name,n);X=zeros(c.d,n,'single');
for i=1:n
 z=era5exp.read_one(c,idx.file{ix(i)},idx.file_index(ix(i)));assert(all(isfinite(z(:))));X(:,i)=z(:);
 if mod(i,240)==0,fprintf('READ %s %d/%d\n',name,i,n);end
end
readSeconds=toc(tt);blockFolder=fullfile(folder,'residual_blocks');if ~isfolder(blockFolder),mkdir(blockFolder);end
D=struct('storage','disk','folder',blockFolder,'dims',c.dims,'d',c.d,'n',n,'Q',zeros(n),'starts',1:c.blockRows:c.d,'counts',[]);D.counts=min(c.blockRows,c.d-D.starts+1);D.block_sha256=cell(size(D.starts));
bg=struct('design',des,'coefficients',zeros(c.d,6),'mean',zeros(c.d,1),'time',idx.time(ix),'latitude',c.latitude,'longitude',c.longitude,'pressure',c.pressure,'name',name,'raw_layer_min',Inf(12,1),'raw_layer_max',-Inf(12,1),'centered_energy',zeros(12,1),'residual_energy',zeros(12,1),'background_energy',zeros(12,1),'daily_curve',zeros(12,24),'monthly_daily_curve',nan(12,24,3),'linear_rms_K',zeros(12,1),'harmonic24_rms_K',zeros(12,1),'harmonic12_rms_K',zeros(12,1));
% Fixed spatial quartiles, every level; selected before examining observations.
[aa,bb,pp]=ndgrid([41 81 121],[81 161 241],1:12);bg.representative_rows=sub2ind(c.dims,aa(:),bb(:),pp(:));bg.representative_raw=double(X(bg.representative_rows,:));bg.regional_raw=zeros(12,n);latWeights=repmat(cosd(c.latitude),321,1);latWeights=latWeights/sum(latWeights);
tt=tic;
for b=1:numel(D.starts)
 rows=D.starts(b)+(0:D.counts(b)-1);raw=double(X(rows,:));coeff=(raw*des.Q)/des.R';z=raw-(raw*des.Q)*des.Q';assert(norm(z*des.Q,'fro')<1e-9*max(1,norm(z,'fro')));bg.coefficients(rows,:)=coeff;bg.mean(rows)=mean(raw,2);D.Q=D.Q+z'*z;
 fid=fopen(fullfile(blockFolder,sprintf('block_%05d.bin',b)),'w','ieee-le');assert(fid>=0);cnt=fwrite(fid,z,'double');fclose(fid);assert(cnt==numel(z));D.block_sha256{b}=seasonal.file_hash(fullfile(blockFolder,sprintf('block_%05d.bin',b)));
 [~,~,lev]=ind2sub(c.dims,rows);for l=unique(lev)
  mask=lev==l;v=raw(mask,:);zz=z(mask,:);bc=coeff(mask,:)*des.D'-mean(v,2);cen=v-mean(v,2);bg.raw_layer_min(l)=min(bg.raw_layer_min(l),min(v(:)));bg.raw_layer_max(l)=max(bg.raw_layer_max(l),max(v(:)));bg.centered_energy(l)=bg.centered_energy(l)+sum(cen(:).^2);bg.residual_energy(l)=bg.residual_energy(l)+sum(zz(:).^2);bg.background_energy(l)=bg.background_energy(l)+sum(bc(:).^2);
 end
end
for l=1:12
 rows=(l-1)*prod(c.dims(1:2))+(1:prod(c.dims(1:2)));v=double(X(rows,:));bg.regional_raw(l,:)=latWeights'*v;
 for h=0:23,bg.daily_curve(l,h+1)=mean(v(:,h+1:24:end),'all');end
 bc=bg.coefficients(rows,:);bg.linear_rms_K(l)=sqrt(mean(bc(:,2).^2)*mean(des.D(:,2).^2));bg.harmonic24_rms_K(l)=sqrt(mean(bc(:,3).^2+bc(:,4).^2)/2);bg.harmonic12_rms_K(l)=sqrt(mean(bc(:,5).^2+bc(:,6).^2)/2);
 months=month(bg.time);um=unique(months,'stable');for m=1:numel(um),for h=0:23,bg.monthly_daily_curve(l,h+1,m)=mean(v(:,months==um(m)&hour(bg.time)==h),'all');end,end
end
clear X;D.Q=(D.Q+D.Q')/2;bg.representative_background=bg.coefficients(bg.representative_rows,:)*des.D';bg.representative_residual=bg.representative_raw-bg.representative_background;
bg.regional_background=zeros(12,n);for l=1:12,rows=(l-1)*prod(c.dims(1:2))+(1:prod(c.dims(1:2)));bg.regional_background(l,:)=(latWeights'*bg.coefficients(rows,:))*des.D';end
bg.regional_residual=bg.regional_raw-bg.regional_background;bg.read_seconds=readSeconds;bg.regression_gram_seconds=toc(tt);bg.index_sha256=manifest.index_sha256;bg.data_manifest_sha256=manifestHash;bg.projection_orthogonality=norm(D.Q*des.Q,'fro')/max(1,norm(D.Q,'fro'));assert(bg.projection_orthogonality<1e-10);
save(file,'D','bg','signature','-v7.3');
back=table(c.pressure,1-bg.residual_energy./bg.centered_energy,sqrt(bg.residual_energy/(c.dims(1)*c.dims(2)*n)),bg.linear_rms_K,bg.harmonic24_rms_K,bg.harmonic12_rms_K,'VariableNames',{'pressure_hpa','background_R2_centered','residual_RMS_K','linear_component_RMS_K','harmonic24_RMS_K','harmonic12_RMS_K'});writetable(back,fullfile(folder,'background_layer_summary.csv'));

summary=struct('name',name,'N',n,'T',n-c.H,'p',6,'d',c.d,'d_over_T',c.d/(n-c.H),'d_over_T_logT3',c.d/((n-c.H)*log(n-c.H)^3),'read_seconds',readSeconds,'regression_gram_seconds',bg.regression_gram_seconds,'orthogonality',bg.projection_orthogonality,'signature',signature,'residual_block_bytes',8*c.d*n,'peak_process_resident_MiB',seasonal.peak_memory(),'background_removed_fraction',1-sum(bg.residual_energy)/sum(bg.centered_energy));era5exp.json_write(fullfile(folder,'preprocessing_report.json'),summary);fprintf('PREPARED %s background fraction %.4f\n',name,summary.background_removed_fraction);
end
