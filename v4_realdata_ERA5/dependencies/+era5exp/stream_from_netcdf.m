function D=stream_from_netcdf(c,idx)
%STREAM_FROM_NETCDF Read one bounded training window and build stream contract.
X=era5exp.read_window(c,idx.origin,idx.n);[D,mu,pre]=era5exp.preprocess_window(X,c);D.mu=mu;D.preprocess=pre;D.origin=idx.origin;clear X;
end
