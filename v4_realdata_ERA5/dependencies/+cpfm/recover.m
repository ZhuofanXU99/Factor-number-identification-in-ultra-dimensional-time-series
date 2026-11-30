function out = recover(X,A,B,wantSignal)
%RECOVER Algorithm 2 outputs: scores=w*f, RMS weights, normalized factors, signal.
if nargin<4, wantSignal=true; end
D=cpfm.prepare(X); scores=cpfm.basis(B).'*D.vec;
w=sqrt(mean(scores.^2,2)); factors=zeros(size(scores));
ok=w>0; factors(ok,:)=bsxfun(@rdivide,scores(ok,:),w(ok));
out=struct('scores',scores,'weights',w,'factors',factors,'signal',[]);
if wantSignal, out.signal=reshape(cpfm.basis(A)*scores,[D.dims,D.T]); end
end
