function [G,sigma2]=build_centered_gh(Q,d,H,h)
%BUILD_CENTERED_GH Centered-noise expectation correction, a separate adapter.
% E[Qc]=d*sigma^2*C_n. Cross-block expectation is B_h-11'/n.
% sigmahat^2=trace(Qc)/(d*(n-1)). This empirical adaptation is not a theorem.
n=size(Q,1); T=n-H; sigma2=trace(Q)/(d*(n-1));
assert(sigma2>0 && isfinite(sigma2),'era5exp:Variance','Nonpositive variance.');
C=Q(h+(1:T),1:T)/d; E=-ones(T)/n;
if h<T, E=E+diag(ones(T-h,1),h);end
G=sqrt(d/(2*T))/sigma2*(C+C'-sigma2*(E+E')); G=(G+G')/2;
end
