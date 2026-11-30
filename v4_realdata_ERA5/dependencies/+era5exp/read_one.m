function x=read_one(c,file,ind)
%READ_ONE Named-axis NetCDF read of one [latitude longitude pressure] field.
path=char(file);if ~isfile(path),path=fullfile(c.processedRoot,path);end
assert(isfile(path),'era5exp:Data','Missing %s',path);
info=ncinfo(path,'temperature');
assert(numel(info.Dimensions)==4,'era5exp:Data','Temperature must have four dimensions.');
names=lower(string({info.Dimensions.Name}));
need=["latitude" "longitude" "pressure" "time"];
assert(all(ismember(need,names)) && numel(unique(names))==4, ...
    'era5exp:Data','Temperature dimensions are not latitude/longitude/pressure/time in %s.',path);
sz=[info.Dimensions.Length];
% Build the read request from dimension names. MATLAB's NetCDF interface
% reports the dimensions in reverse display order for this file, so the
% time axis must never be inferred from its position.
start=ones(1,4); count=sz;
it=find(names=="time",1); start(it)=ind; count(it)=1;
y=ncread(path,'temperature',start,count);
% Put the result in the project-wide [latitude longitude pressure time]
% convention, retaining a singleton time axis until the final reshape.
order=[find(names=="latitude",1),find(names=="longitude",1), ...
       find(names=="pressure",1),it];
y=permute(y,order);
y=reshape(y,[c.dims 1]);
x=single(y(:,:,:,1));
end
