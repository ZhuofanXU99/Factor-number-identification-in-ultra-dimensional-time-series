function [K,F]=sample_signal(s,g,rho)
Rhalf=sqrt(1-rho)*eye(3)+(sqrt(1+2*rho)-sqrt(1-rho))/3*ones(3);
F=Rhalf*s.F;
K=s.coords(:,3*g-2:3*g)*(s.w.*F);
end
