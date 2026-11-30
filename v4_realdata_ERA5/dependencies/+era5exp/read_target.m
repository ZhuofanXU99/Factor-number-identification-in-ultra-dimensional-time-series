function X=read_target(c,target)
%READ_TARGET Read one future target, separately from training-window reads.
idx=era5exp.time_index(c);hit=idx.time==target;assert(sum(hit)==1,'era5exp:Target','Target unavailable or duplicated.');X=era5exp.read_one(c,idx.file{hit},idx.file_index(hit));
end
