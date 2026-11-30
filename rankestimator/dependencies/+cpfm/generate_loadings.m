function [A,actualDelta] = generate_loadings(dims,r,delta)
%GENERATE_LOADINGS Section 5.2 QR recipe; delta equals coherence when r=2.
assert(r>=1 && r<=min(dims),'cpfm:Rank','Invalid simulation rank.');
assert(delta>=0 && delta<1,'cpfm:Delta','Require 0<=delta<1.');
K=numel(dims); A=cell(1,K); G=ones(r);
for k=1:K
    [Q,R]=qr(randn(dims(k),r),0); s=sign(diag(R)); s(s==0)=1;
    Q=bsxfun(@times,Q,s.'); A{k}=Q;
    if delta>0 && r>1
        rho=(delta/(r-1))^(1/K);
        for i=2:r, A{k}(:,i)=rho*Q(:,1)+sqrt(1-rho^2)*Q(:,i); end
    end
    G=G.*(A{k}.'*A{k});
end
actualDelta=norm(G-eye(r),2);
end
