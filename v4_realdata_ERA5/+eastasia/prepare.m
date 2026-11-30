function [D,bg,signature]=prepare(c,name)
time=eastasia.times(name);n=numel(time);des=eastasia.design(time);folder=fullfile(c.root,'results',name);if ~isfolder(folder),mkdir(folder);end
idx=readtable(c.indexPath,'TextType','string','Delimiter',',','ReadVariableNames',true);idx.time=datetime(idx.time,'InputFormat','yyyy-MM-dd''T''HH:mm:ssXXX','TimeZone','UTC');[ok,ix]=ismember(time,idx.time);assert(all(ok),'Requested window incomplete');assert(numel(unique(idx.time))==height(idx));
files=unique(idx.file(ix));hashes=cell(numel(files),1);
for j=1:numel(files),audit=jsondecode(fileread(strrep(files{j},'.nc','.audit.json')));assert(strcmp(audit.status,'verified'));hashes{j}=audit.output_sha256;assert(strcmp(loger.file_sha256(files{j}),hashes{j}));end
signature=seasonal.digest(jsonencode(struct('name',name,'files',{cellstr(files)},'hashes',{hashes},'design',seasonal.digest(des.D),'prepare_code',loger.file_sha256(which('eastasia.prepare')))));
file=fullfile(folder,'prepared.mat');if isfile(file),z=load(file);assert(strcmp(z.signature,signature));D=z.D;bg=z.bg;return;end
timer=tic;X=zeros(c.d,n,'single');
for j=1:n,x=era5exp.read_one(c,idx.file{ix(j)},idx.file_index(ix(j)));assert(all(isfinite(x(:))));X(:,j)=x(:);if mod(j,240)==0,fprintf('READ %s %d/%d\n',name,j,n);end;end
D=struct('storage','disk','dims',c.dims,'d',c.d,'n',n,'time',time,'Q',zeros(n),'starts',1:c.blockRows:c.d,'counts',[],'folder',fullfile(folder,'residual_blocks'));D.counts=min(c.blockRows,c.d-D.starts+1);D.block_sha256=cell(size(D.starts));if ~isfolder(D.folder),mkdir(D.folder);end
bg=struct('name',name,'time',time,'design',des,'coefficients',zeros(c.d,6),'mean',zeros(c.d,1),'energy',zeros(c.d,1),'centered_energy',zeros(c.d,1),'latitude',c.latitude,'longitude',c.longitude,'pressure',c.pressure);
[aa,bb,pp]=ndgrid(unique(round(c.dims(1)*[.25 .5 .75])),unique(round(c.dims(2)*[.25 .5 .75])),1:12);bg.sample_rows=sub2ind(c.dims,aa(:),bb(:),pp(:));bg.sample_raw=double(X(bg.sample_rows,:));bg.regional_raw=zeros(12,n);bg.regional_background=zeros(12,n);
for b=1:numel(D.starts)
 rows=D.starts(b)+(0:D.counts(b)-1);raw=double(X(rows,:));P=raw*des.Q;z=raw-P*des.Q';bg.coefficients(rows,:)=P/des.R';bg.mean(rows)=mean(raw,2);bg.energy(rows)=sum(z.^2,2);bg.centered_energy(rows)=sum((raw-mean(raw,2)).^2,2);D.Q=D.Q+z'*z;
 assert(norm(z*des.Q,'fro')<1e-8*max(1,norm(z,'fro')));path=fullfile(D.folder,sprintf('block_%05d.bin',b));fid=fopen(path,'w','ieee-le');assert(fid>=0);cnt=fwrite(fid,z,'double');fclose(fid);assert(cnt==numel(z));D.block_sha256{b}=loger.file_sha256(path);
end
D.Q=(D.Q+D.Q')/2;np=prod(c.dims(1:2));w=repmat(cosd(c.latitude),c.dims(2),1);w=w/sum(w);
for l=1:12,rows=(l-1)*np+(1:np);bg.regional_raw(l,:)=w'*double(X(rows,:));bg.regional_background(l,:)=(w'*bg.coefficients(rows,:))*des.D';end
clear X;bg.sample_background=bg.coefficients(bg.sample_rows,:)*des.D';bg.sample_residual=bg.sample_raw-bg.sample_background;bg.elapsed_seconds=toc(timer);bg.orthogonality=norm(D.Q*des.Q,'fro')/max(1,norm(D.Q,'fro'));assert(bg.orthogonality<1e-10);
save(file,'D','bg','signature','-v7.3');
[a,~]=eastasia.pairs(time,1,c.H);summary=struct('name',name,'N',n,'T',numel(a),'dimensions',c.dims,'d',c.d,'background_columns',{des.columns},'trend_axis','actual UTC time including MAM gap','background_removed_fraction',1-sum(bg.energy)/sum(bg.centered_energy),'orthogonality',bg.orthogonality,'elapsed_seconds',bg.elapsed_seconds,'signature',signature,'fit_role','in-sample seasonal descriptive; training-only pilot');era5exp.json_write(fullfile(folder,'preprocessing_report.json'),summary);
lev=reshape(bg.energy,[],12);raw=reshape(bg.centered_energy,[],12);tbl=table(c.pressure,1-sum(lev)'./sum(raw)',sqrt(mean(lev)'/n),'VariableNames',{'pressure_hpa','background_R2_centered','residual_RMS_K'});writetable(tbl,fullfile(folder,'background_layer_summary.csv'));fprintf('PREPARED %s %d hours\n',name,n);
end
