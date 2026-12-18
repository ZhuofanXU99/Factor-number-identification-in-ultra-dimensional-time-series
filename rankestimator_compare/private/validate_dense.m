function out=validate_dense(Y,region,projection,P,H,fit,Q,er,edge)
% Independent dense centered covariance, direct mode unfolding and spectrum.
n=P.n; d=P.d; K=P.K;
x=sum(Y(:,region),2)*(P.amp/sqrt(numel(region)));
relXi=norm(x-projection)/norm(x);
Qd=Y*Y'; relQ=norm(Qd-Q,'fro')/norm(Q,'fro');
[er0,~]=er_estimator(Qd,d,P.T,24,edge,3,struct('rbar',8,'pairTol',.1));
assert(er0.rHat==er.rHat && er0.stopLag==er.stopLag)
C=zeros(d,K); x=x-mean(x); centered=Y-mean(Y,1);
for k=1:K
    C(:,k)=centered(k+1:end,:)'*x(1:end-k)/(n-k);
end
Ct=C;Ct(abs(C)<P.delta)=0; C0=zeros(d,K); C0(sub2ind(size(C0),H(:,1),H(:,2)))=H(:,3);
err=max(abs(Ct(:)-C0(:)));assert(isequal(Ct~=0,C0~=0));
terr=0;S=reshape(Ct,[P.dim,K]);
for m=1:3
    rest=setdiff(1:3,m);
    J=reshape(permute(S,[m,4,rest]),P.dim(m)*K,[]);
    R=J(:,any(J~=0,1)); lam=zeros(floor(min(P.dim)/2)+1,1);
    if ~isempty(R)
        t=sort(eig(R'*R),'descend'); j=min(numel(t),numel(lam));lam(1:j)=max(0,t(1:j));
    end
    rr=(log(1+lam(2:end))+P.ridge)./(log(1+lam(1:end-1))+P.ridge);
    [~,wh]=min(rr);assert(wh==fit.modes(m));
    terr=max(terr,max(abs(rr-fit.ratios(:,m))));
end
out=[relXi,relQ,err,terr];assert(all(out<1e-9))
end
