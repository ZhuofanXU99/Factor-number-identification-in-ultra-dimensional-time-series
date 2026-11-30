function out= audit(c)
%AUDIT Record environment, dependency and protocol readiness facts.
out=struct('created_utc',char(datetime('now','TimeZone','UTC')),'stage','audit','config',c,'matlab',version,'projectRoot',c.projectRoot);
out.dataFiles=dir(fullfile(c.processedRoot,'*.nc')); out.rawFiles=dir(fullfile(c.rawRoot,'*.grib'));
out.dependencies=struct('loger',false,'cpfm',false,'ncread',exist('ncread','file')==2);
try, d=era5exp.dependency_setup(); out.dependencies.loger=exist('loger.estimate_gram','file')==2; out.dependencies.cpfm=exist('cpfm.hope','file')==2; out.dependencyPaths=d; catch ME, out.dependencyError=ME.message; end
v=era5exp.make_origins(c,'validation'); t=era5exp.make_origins(c,'test'); out.protocol=struct('archive_hours',c.archiveHours,'d',c.d,'dims',c.dims,'n_values',c.nValues,'H',c.H,'hCP',c.hCP,'validation_origins',height(v),'test_origins',height(t),'methods',{c.methods});
out.dataReady=~isempty(out.dataFiles); if ~out.dataReady, out.blocker='No converted ERA5 NetCDF blocks found; configure CDS and run scripts/download_era5.py then scripts/convert_era5.py.'; end
out.signature=era5exp.signature(c); era5exp.json_write(fullfile(c.reportsRoot,'audit.json'),out); write_audit_md(c,out);
end
function write_audit_md(c,o)
fid=fopen(fullfile(c.reportsRoot,'interface_audit.md'),'w'); assert(fid>0); cl=onCleanup(@()fclose(fid));
fprintf(fid,'# ERA5 interface and readiness audit\n\nGenerated UTC: `%s`\n\nMATLAB: `%s`\n\n',o.created_utc,o.matlab);
fprintf(fid,'## Fixed protocol\n\n- Grid: %d x %d x %d; d=%d; archive hours=%d\n- Training windows: %s; Log-ER H=%d; CP lag=%d\n- Preprocessing: `%s`; calibration: `%s`\n- Validation origins: %d; test origins: %d\n\n',c.dims(1),c.dims(2),c.dims(3),c.d,c.archiveHours,mat2str(c.nValues),c.H,c.hCP,c.preprocessing,c.calibration,o.protocol.validation_origins,o.protocol.test_origins);
fprintf(fid,'## Existing implementation mapping\n\n| Adapter | Existing implementation |\n|---|---|\n| `call_loger` | `v2_rankestimator/loger_project/+loger/estimate_gram.m` |\n| `call_cpca` | `v2_HanCP/.../+cpfm/cpca.m` |\n| `call_hope` | `v2_HanCP/.../+cpfm/hope.m` |\n| `extract_coefficients` | conditional least squares over `cpfm.basis` |\n\n');
if isfield(o,'blocker'), fprintf(fid,'## Current blocker\n\n%s\n',o.blocker); else, fprintf(fid,'## Data readiness\n\nConverted NetCDF blocks are present.\n'); end
end
function save_json(path,x)
try, txt=jsonencode(x,'PrettyPrint',true); catch, txt=jsonencode(x); end
fid=fopen(path,'w'); assert(fid>0); fprintf(fid,'%s\n',txt); fclose(fid);
end
