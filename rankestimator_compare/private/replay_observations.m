function Y=replay_observations(s,Tproj,offset,g,rho)
% Gaussian residual is a Haar frame in the orthogonal complement times Bartlett.
% This constructs the coordinates of the same observed sample used by ER3.
K=sample_signal(s,g,rho); Y=zeros(s.d,s.n);
for k=1:ceil(s.d/4096)
    ids=(1+(k-1)*4096):min(k*4096,s.d);
    [L,G]=spatial_block(s,k);
    Y(ids,:)=L*(offset+K)+G*Tproj;
end
end
