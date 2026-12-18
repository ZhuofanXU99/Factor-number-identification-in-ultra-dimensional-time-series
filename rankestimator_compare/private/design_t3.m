function P=design_t3(z,rho)
% G5/G6. These population checks never use the sample or tune the estimator.
assert(ismember(z,[1 2]) && (rho==0 || (rho==.75 && z==1)))
P.rho=rho; P.caseId=1;
P.H=sqrt(1-rho)*eye(3)+(sqrt(1+2*rho)-sqrt(1-rho))/3*ones(3);
P.z=z; P.T=160*z; P.n=P.T+24; P.dim=z*[40 80 120]; P.d=prod(P.dim);
P.b=ceil(sqrt(P.dim)); P.V=prod(P.b); P.S=27; P.K=10;
P.h=sqrt(3)*[5;6;7]/sqrt(110);
P.C=chol(.4*eye(3)+.6*ones(3));
P.amp=12; P.delta=4.5*P.amp*sqrt(log(P.d)/P.n);
P.ridge=2.6*log(P.n)^.75/P.n^.125;
P.phi=[.65;-.35;.2]; P.theta=[2.4;2.2;2]; P.w2=sqrt(2*P.d/P.T)*P.theta;
for g=1:2
    A=eye(3); if g==2,A=P.C;end
    B=zeros(9,3);
    for i=1:3,B(:,i)=kron(A(:,i),A(:,i));end
    coeff=P.amp*(A'*P.h).^3/sqrt(P.V);
    W=diag(sqrt(P.w2))*P.H;
    G=W*((P.phi.^(1:P.K)).*(W'*coeff));
    if rho==0, G=P.w2.*coeff.*(P.phi.^(1:P.K)); end
    P.G(:,:,g)=G;
    M=zeros(9);
    for k=1:P.K,X=A*diag(G(:,k))*B';M=M+X'*X;end
    ev=sort(eig(M),'descend'); a=sqrt(ev(3)); b=sqrt(ev(1));
    Pi=b/a^2*sqrt(P.S*log(P.d)/P.n);
    lo=log1p(a^2*Pi); hi=log1p(a^2)^2/log1p(b^2);
    assert(ev(3)>0 && ev(4)<ev(3)*1e-10) % do not retune using these diagnostics
    if rho==0, assert(lo<P.ridge && P.ridge<hi); end
    assert(numel(unique(G(:,1)./G(:,2)))==3 && min(abs(G(:,2)))>0)
    P.audit(g,:)=[z,g+4,P.T,P.n,P.d,P.V,P.S,a,b,Pi,lo,P.ridge,hi,P.delta,...
        b*sqrt(P.w2(1)/P.n)/a^2, min(abs(G(:,2)))/a, P.amp^2+norm(W'*coeff)^2];
    P.eigs(:,g)=ev(1:3);
end
end
