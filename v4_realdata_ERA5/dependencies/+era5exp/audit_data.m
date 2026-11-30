function out=audit_data(c)
%AUDIT_DATA Check converted files, coordinates, dimensions, UTC index and coverage.
out=struct('status','BLOCKED','files',0,'hours',0,'issues',{{}},'checked_utc',char(datetime('now','TimeZone','UTC')));files=dir(fullfile(c.processedRoot,'*.nc'));out.files=numel(files);p=fullfile(c.processedRoot,'time_index.csv');if ~isfile(p),out.issues{end+1}='time_index.csv missing';return;end
try
 idx=readtable(p,'TextType','string','Delimiter',',','ReadVariableNames',true);out.hours=height(idx);assert(height(idx)==c.archiveHours,'archive length %d/%d',height(idx),c.archiveHours);tt=datetime(idx.time,'InputFormat','yyyy-MM-dd''T''HH:mm:ssXXX','TimeZone','UTC');assert(all(diff(tt)==hours(1)),'UTC index has gaps/duplicates');assert(tt(1)==c.start&&tt(end)==c.stop,'UTC bounds');
 assert(~isempty(files),'no NetCDF blocks');
 for j=1:min(numel(files),3)
  f=fullfile(files(j).folder,files(j).name);info=ncinfo(f,'temperature');
  names=lower(string({info.Dimensions.Name}));
  assert(numel(names)==4 && numel(unique(names))==4 && all(ismember(["latitude" "longitude" "pressure" "time"],names)), ...
      'semantic dimensions');
  lens=zeros(1,4);for k=1:4,lens(k)=info.Dimensions(k).Length;end
  assert(lens(find(names=="latitude",1))==c.dims(1) && lens(find(names=="longitude",1))==c.dims(2) && ...
      lens(find(names=="pressure",1))==c.dims(3),'grid dimensions');
 end
 out.status='PASS';catch ME,out.issues{end+1}=ME.message;end
end
