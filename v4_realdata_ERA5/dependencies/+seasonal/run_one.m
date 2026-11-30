function run_one(c,name,n)
runTimer=tic;folder=fullfile(c.root,'results',name);if ~isfolder(folder),mkdir(folder);end;runLock=seasonal.acquire_lock(folder); %#ok<NASGU>
v=jsondecode(fileread(fullfile(c.root,'validation','selftest.json')));assert(strcmp(v.status,'PASS'));
[D,bg]=seasonal.prepare(c,name,n);folder=fullfile(c.root,'results',name);cal=seasonal.load_calibration(c,n);
assert(strcmp(bg.name,name)&&D.n==n);if strcmp(name,'PILOT'),expectedStart=datetime(2025,3,1,'TimeZone','UTC');else,j=find(strcmp(c.names,name));expectedStart=datetime(c.starts{j},'TimeZone','UTC');end;assert(isequal(bg.time,expectedStart+hours((0:n-1)')),'Cached season time axis mismatch');
core={'seasonal.spectra','seasonal.recover','seasonal.fit_pair','era5exp.call_cpca','era5exp.call_hope','era5exp.extract_coefficients','logercp.stream_cpca','logercp.cache_dataset','logercp.stream_project','cpfm.recover'};sig=cal.key;for k=1:numel(core),sig=[sig loger.file_sha256(which(core{k}))];end;sig=seasonal.digest([sig bg.index_sha256 bg.data_manifest_sha256 seasonal.digest(bg.design.D)]);
manifest=fullfile(folder,'run_manifest.json');if isfile(manifest),m=jsondecode(fileread(manifest));assert(strcmp(m.signature,sig),'Run implementation changed; create a new version before reusing models');end
era5exp.json_write(manifest,struct('status','RUNNING','signature',sig,'calibration_key',cal.key,'pilot',strcmp(name,'PILOT'),'matlab',version,'threads',c.threads,'N',n,'T',n-c.H,'coefficient_primary','native mode dual contraction','coefficient_secondary','postfit-LS','forecast',false));
rankFile=fullfile(folder,'rank.mat');
if isfile(rankFile),s=load(rankFile);rank=s.rank;sp=s.sp;path=s.path;
else
 sp=seasonal.spectra(D.Q,c.d,c.H,bg.design.Q,c.rbar);o=loger.options();o.rbar=c.rbar;o.pairTol=c.pairTol;[rank,path]=loger.scan_spectra(sp,cal.cT,o);save(rankFile,'rank','sp','path','cal');era5exp.json_write(fullfile(folder,'rank_diagnostics.json'),struct('rank',rank,'spectra',sp,'path',path,'calibration',cal));writetable(struct2table(rmfield(path,{'ratiosPlus','ratiosMinus'})),fullfile(folder,'rank_path.csv'));
end
fprintf('RANK %s r=%d %s lag=%d counts=(%d,%d)\n',name,rank.rs,rank.status,rank.stopLag,rank.count_plus,rank.count_minus);
% Materialize one season only for repeated contractions; disk checkpoint remains.
t=tic;D.Y=zeros(D.d,D.n);for b=1:numel(D.starts),ix=D.starts(b)+(0:D.counts(b)-1);assert(strcmp(seasonal.file_hash(fullfile(D.folder,sprintf('block_%05d.bin',b))),D.block_sha256{b}),'Residual block hash mismatch');D.Y(ix,:)=logercp.read_block(D,b);end;D.storage='memory';fprintf('LOADED_RESIDUAL %s %.1fs\n',name,toc(t));
t=tic;D=logercp.cache_dataset(D,'cached',c.memoryMiB);fprintf('CACHED_EXACT_MODE_MATRICES %s %.1fs\n',name,toc(t));models=seasonal.fit_pair(c,D,folder,rank);D=rmfield(D,'mode');metrics=cell(1,2);
for j=1:2,metrics{j}=seasonal.summarize(c,D,bg,models{j},folder);end
seasonal.figures(c,bg,rank,sp,path,models,metrics,folder);
era5exp.json_write(manifest,struct('status','COMPLETE','signature',sig,'calibration_key',cal.key,'pilot',strcmp(name,'PILOT'),'matlab',version,'threads',c.threads,'N',n,'T',n-c.H,'rank',rank.rs,'method_status',{{models{1}.status,models{2}.status}},'coefficient_primary','native mode dual contraction','coefficient_secondary','postfit-LS','forecast',false,'read_seconds',bg.read_seconds,'preprocess_seconds',bg.regression_gram_seconds,'run_wall_seconds',toc(runTimer),'peak_process_resident_MiB',seasonal.peak_memory()));
end
