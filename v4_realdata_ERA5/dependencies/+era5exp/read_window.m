function X=read_window(c,origin,n)
%READ_WINDOW Load exactly the n hourly fields ending at origin (UTC).
assert(isdatetime(origin)&&origin.TimeZone=="UTC");t0=origin-hours(n-1);idx=era5exp.time_index(c);hit=idx.time>=t0&idx.time<=origin;assert(sum(hit)==n,'era5exp:Window','Window incomplete or unavailable.');rows=idx(hit,:);X=zeros([c.dims n],'single');
for j=1:height(rows),X(:,:,:,j)=era5exp.read_one(c,rows.file{j},rows.file_index(j));end
end
