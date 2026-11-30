function run_spectra()
[root,v4,~,c]=setup_paths();p=jsondecode(fileread(fullfile(root,'protocol.json')));
for ss=1:numel(p.seasons)
 name=p.seasons{ss};folder=fullfile(root,'results',name);if ~isfolder(folder),mkdir(folder);end
 source=fullfile(v4,'results',name);z=load(fullfile(source,'prepared.mat'),'D','bg','signature');D=z.D;bg=z.bg;input_signature=z.signature;
 old=jsondecode(fileread(fullfile(source,'rank_diagnostics.json')));
 assert(strcmp(input_signature,jsondecode(fileread(fullfile(source,'run_manifest.json'))).input_signature));
 file=fullfile(folder,'spectra.mat');timer=tic;
 if isfile(file),q=load(file,'sp');sp=q.sp;
 else,sp=eastasia.spectra(D.Q,D.d,D.time,c.H,bg.design.Q,max(p.sensitivity.rbar)+3);sp.lower=sp.lowerMagnitude;save(file,'sp','input_signature','-v7');end
 sp.lower=sp.lowerMagnitude;
 err=max([max(abs(sp.upper(:,1:17)-old.spectra.upper),[],'all'),max(abs(sp.lower(:,1:17)-old.spectra.lowerMagnitude),[],'all')]);
 relerr=err/max(1,max(abs(old.spectra.upper),[],'all'));assert(relerr<1e-10);
 cal=struct('logC',old.calibration.cT,'erXi',NaN);
 [out,path]=scan_method(sp,'loger',1,cal,c.rbar,c.pairTol);
 oldpath=readtable(fullfile(source,'rank_path.csv'));
 assert(isequal([path.rPlus]',oldpath.rPlus)&&isequal([path.rMinus]',oldpath.rMinus));
 assert(out.rHat==old.rank.rs && out.stopLag==old.rank.stopLag && strcmp(out.status,old.rank.status));
 audit=struct('season',name,'status','PASS','input_signature',input_signature,'N',D.n,'T',sp.T,'d',D.d,'edge_count',size(sp.upper,2),'spectrum_max_abs_error',err,'spectrum_relative_error',relerr,'loger_rank',out.rHat,'all_24_loger_branches_match',true,'seconds',toc(timer));
 era5exp.json_write(fullfile(folder,'spectrum_audit.json'),audit);
 fprintf('SPECTRA_COMPLETE %s T=%d values=%d baseline=%d error=%.3g %.1fs\n',name,sp.T,size(sp.upper,2),out.rHat,err,toc(timer));
end
end
