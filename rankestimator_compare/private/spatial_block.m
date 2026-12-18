function [L,G]=spatial_block(s,block)
width=4096;
ii=(1+(block-1)*width):min(block*width,s.d);
[i,j,k]=ind2sub(s.dims,ii);
cols=s.idx; L=(s.A{1}(i,cols).*s.A{2}(j,cols).*s.A{3}(k,cols))/s.chol;
u=s.stream(7); u.Substream=block; G=randn(u,numel(ii),s.n);
end
