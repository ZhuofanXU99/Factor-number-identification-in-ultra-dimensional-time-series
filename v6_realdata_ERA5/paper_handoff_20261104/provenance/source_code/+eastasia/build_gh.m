function [G,sigma2]=build_gh(K,d,time,H,h,Q)
% Exact projected-noise mean for segment-aware temporal companion matrix.
[a,b]=eastasia.pairs(time,h,H);T=numel(a);n=size(K,1);sigma2=trace(K)/(d*(n-size(Q,2)));
E=double(b==a')-Q(b,:)*Q(a,:)';C=K(b,a)/d;
G=sqrt(d/(2*T))/sigma2*(C+C'-sigma2*(E+E'));G=(G+G')/2;
end
