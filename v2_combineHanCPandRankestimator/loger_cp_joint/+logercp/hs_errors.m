function loss = hs_errors(A,scores,truth,h)
%HS_ERRORS Eq (31) per-frame HS, Eq (30) population covariance HS and lag HS.
% Han factors have Var(f)=1/(1-phi^2); UHD factors have unit population variance.
H=logercp.cp_gram(A,A); G=logercp.cp_gram(truth.A,truth.A);
C=logercp.cp_gram(A,truth.A); S=truth.scores; n=size(S,2);
assert(size(scores,2)==n && size(scores,1)==size(H,1));
a=sum(scores.*(H*scores),1); b=sum(S.*(G*S),1); cross=sum(scores.*(C*S),1);
frame2=nonnegative(a+b-2*cross,a+b+2*abs(cross));
wh=mean(scores.^2,2); wt=truth.weights.^2.*truth.factorVariance;
cov2=quadratic(wh,wt,H.^2,G.^2,C.^2);
lh=mean(scores(:,1:n-h).*scores(:,1+h:n),2);
lt=wt.*truth.phi.^h;
lag2=quadratic(lh,lt,H.^2,G.^2,C.^2);
truthSignal=sqrt(mean(b)); truthCov=sqrt(max(0,wt.'*(G.^2)*wt));
loss=struct('signalHS',sqrt(mean(frame2)),'signalHSMean',mean(sqrt(frame2)), ...
    'signalHSRel',sqrt(mean(frame2))/truthSignal, ...
    'covHS',sqrt(cov2),'covHSRel',sqrt(cov2)/truthCov,'lagHS',sqrt(lag2), ...
    'angle',1,'angleMatched',NaN,'angleLabelled',NaN);
if size(A{1},2)==truth.r
    [loss.angleMatched,~,loss.angleLabelled]=cpfm.loading_error(A,truth.A);
    loss.angle=loss.angleMatched;
end
end
function value=quadratic(x,y,H,G,C)
a=x.'*H*x; b=y.'*G*y; t=x.'*C*y;
value=nonnegative(a+b-2*t,abs(a)+abs(b)+2*abs(t));
end
function x=nonnegative(x,scale)
assert(all(x>=-1e-10*max(1,scale)),'logercp:HSCancellation','Substantial negative squared loss.');
x=max(x,0);
end
