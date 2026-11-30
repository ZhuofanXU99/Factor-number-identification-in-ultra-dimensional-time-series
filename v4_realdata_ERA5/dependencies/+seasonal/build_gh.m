function [G,sigma2]=build_gh(K,d,H,h,Q)
n=size(K,1);p=size(Q,2);T=n-H;sigma2=trace(K)/(d*(n-p));assert(sigma2>0&&isfinite(sigma2));
E=-Q(h+(1:T),:)*Q(1:T,:)';if h<T,E=E+diag(ones(T-h,1),h);end
C=K(h+(1:T),1:T)/d;G=sqrt(d/(2*T))/sigma2*(C+C'-sigma2*(E+E'));G=(G+G')/2;
end
