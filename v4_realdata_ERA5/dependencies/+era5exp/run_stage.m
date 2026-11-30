function out=run_stage(c,phase)
%RUN_STAGE Rolling validation/test driver with checkpointed origin records.
if strcmp(phase,'validation'), expected=3*3*365*2*8; else, expected=365*2*8; end
out=struct('stage',phase,'status','BLOCKED','created_utc',char(datetime('now','TimeZone','UTC')),'records_expected',expected,'records_written',0,'reason','');
try,ad=era5exp.audit_data(c);catch ME,ad=struct('status','BLOCKED','issues',{{ME.message}});end
if ~strcmp(ad.status,'PASS'),out.reason='Data audit failed: ';if isfield(ad,'issues'),out.reason=[out.reason,strjoin(ad.issues,'; ')];end;write_status(c,out,phase);return;end
if strcmp(phase,'test') && ~isfile(fullfile(c.resultsRoot,'frozen_config.json')),out.reason='frozen_config.json missing; validation must select n/p before test.';write_status(c,out,phase);return;end
orig=era5exp.make_origins(c,phase);out.status='RUNNING';out.reason='';all=struct([]);
% Validation explores every (n,p). Test is bound to the pair frozen from
% validation, so no test error can influence selection.
if strcmp(phase,'test')
 fc=jsondecode(fileread(fullfile(c.resultsRoot,'frozen_config.json')));
 assert(isfield(fc,'nStar')&&isfield(fc,'pStar'),'era5exp:Freeze','Frozen config lacks nStar/pStar.');
 nList=fc.nStar;pList=fc.pStar;
else
 nList=c.nValues;pList=c.arOrders;
end
for ni=1:numel(nList)
 n=nList(ni);cal=era5exp.load_calibration(c,n);for oi=1:height(orig)
  o=orig.origin(oi);for pi=1:numel(pList)
   p=pList(pi); key=sprintf('%s_n%d_p%d',datestr(o,'yyyymmddHH'),n,p); checkpoint=fullfile(c.resultsRoot,phase,[key '.mat']);if isfile(checkpoint),continue;end
   try,res=era5exp.run_origin_real(c,cal,o,n,p,phase);catch ME,res=struct('rows',struct([]),'error',ME.message);end
   era5exp.atomic_save(checkpoint,res);if ~isempty(res.rows),if isempty(all),all=res.rows;else,all=[all,res.rows];end,end; %#ok<AGROW>
  end
  out.records_written=out.records_written+2*8;if mod(oi,10)==0,fprintf('%s n=%d origin %d/%d\n',phase,n,oi,height(orig));end
 end,end
% Aggregate every checkpoint, including records produced before a resume.
files=dir(fullfile(c.resultsRoot,phase,'*_n*_p*.mat'));all=struct([]);
for k=1:numel(files)
 s=load(fullfile(files(k).folder,files(k).name));
 if isfield(s,'bundle')&&isfield(s.bundle,'rows')&&~isempty(s.bundle.rows)
  if isempty(all),all=s.bundle.rows;else,all=[all,s.bundle.rows];end %#ok<AGROW>
 end
end
out.records_written=numel(all);out.status='COMPLETE';if isempty(all),out.status='NO_ROWS';else,era5exp.write_result_csv(all,fullfile(c.resultsRoot,phase,'origin_metrics.csv'));writetable(era5exp.summarize_results(all),fullfile(c.resultsRoot,phase,'summary.csv'));end
write_status(c,out,phase);
end
function write_status(c,out,phase)
p=fullfile(c.resultsRoot,phase);if ~exist(p,'dir'),mkdir(p);end;fid=fopen(fullfile(p,'RUN_STATUS.txt'),'w');fprintf(fid,'Stage: %s\nStatus: %s\nExpected records: %d\nWritten estimate: %d\nReason: %s\n',phase,out.status,out.records_expected,out.records_written,out.reason);fclose(fid);save(fullfile(p,'stage_status.mat'),'out');
end
