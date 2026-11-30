function [D,mu,info]=preprocess_window(X,c)
%PREPROCESS_WINDOW Spatial-block double centering/Gram; time is final axis.
% D is the existing logercp memory-dataset contract; no d-by-d object.
if nargin<2,c=era5exp.config();end
sz=size(X); n=sz(end); dims=sz(1:end-1); d=prod(dims); raw=reshape(X,d,n); Y=zeros(d,n); mu=zeros(d,1); Q=zeros(n);
for first=1:c.blockRows:d
 ix=first:min(d,first+c.blockRows-1); z=double(raw(ix,:)); mu(ix)=mean(z,2); z=z-mu(ix); Y(ix,:)=z; Q=Q+z'*z;
end
D=struct('storage','memory','Y',Y,'dims',dims,'d',d,'n',n,'Q',(Q+Q')/2,'starts',1:c.blockRows:d,'counts',[]); D.counts=min(c.blockRows,d-D.starts+1);
mu=reshape(mu,dims); info=struct('id',c.preprocessing,'n',n,'centered',true,'degreesOfFreedom',n-1);
end
