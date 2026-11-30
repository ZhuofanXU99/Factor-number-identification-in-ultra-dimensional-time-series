function W = wishart_gram(n,m)
%WISHART_GRAM Exact law of Z'*Z for m-by-n iid standard Gaussian Z.
% Bartlett lower triangle B has diag(B).^2 ~ chi-square(m-(0:n-1)).
% When m<n, construct the singular Wishart matrix directly.
validateattributes(n,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(m,{'numeric'},{'scalar','integer','nonnegative','finite'});
if m<n
    Z=randn(m,n); W=Z.'*Z;
else
    B=tril(randn(n,n),-1);
    B(1:n+1:end)=sqrt(2*loger.gamma_rand((m-(0:n-1))/2));
    W=B*B.';
end
W=(W+W.')/2;
end
