function [Tproj,offset]=replay_factors(s)
H=zeros(size(s.Z)); GG=zeros(s.n);
for k=1:ceil(s.d/4096)
    [L,G]=spatial_block(s,k); H=H+L'*G; GG=GG+G'*G;
end
V=GG-H'*H; Tproj=chol((V+V')/2)\s.B; offset=s.Z-H*Tproj;
end
