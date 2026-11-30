function out=report(c)
%REPORT Produce a factual status report and list all available artifacts.
out=struct('created_utc',char(datetime('now','TimeZone','UTC')),'data_ready',isfile(fullfile(c.processedRoot,'time_index.csv')),'artifacts',[],'notes',{{}}); files=dir(fullfile(c.reportsRoot,'*')); files=files(~[files.isdir]); out.artifacts={files.name};
if ~out.data_ready, out.notes{end+1}='Real ERA5 results are not available because no processed time index exists.'; end
out.notes{end+1}='Synthetic development/calibration artifacts are explicitly labeled and must not be reported as ERA5 evidence.'; fid=fopen(fullfile(c.reportsRoot,'ERA5_STATUS.md'),'w'); fprintf(fid,'# ERA5 real-data status\n\nGenerated UTC: `%s`\n\nData ready: `%d`\n\n',out.created_utc,out.data_ready); for i=1:numel(out.notes), fprintf(fid,'- %s\n',out.notes{i}); end; fprintf(fid,'\nArtifacts:\n\n'); for i=1:numel(out.artifacts), fprintf(fid,'- `%s`\n',out.artifacts{i}); end; fclose(fid); save_json(fullfile(c.reportsRoot,'report.json'),out);
end
function save_json(p,x), fid=fopen(p,'w'); fprintf(fid,'%s\n',jsonencode(x,'PrettyPrint',true)); fclose(fid); end
