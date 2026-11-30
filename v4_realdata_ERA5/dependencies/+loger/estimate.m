function [out,path,sp] = estimate(Y,T,H,cT,opts)
%ESTIMATE Strong-factor count from d-by-(T+H) zero-mean observations.
% For tensor data use Y=reshape(X,prod(dims),T+H), first mode fastest.
if nargin<5, opts=loger.options(); end
validateattributes(Y,{'numeric'},{'real','finite','2d','nonempty'});
if size(Y,2)~=T+H, error('loger:DataSize','Y must have T+H columns.'); end
Y=double(Y);
[out,path,sp] = loger.estimate_gram(Y.'*Y,size(Y,1),T,H,cT,opts);
end
