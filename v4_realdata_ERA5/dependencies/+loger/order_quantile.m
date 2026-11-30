function [q,k,bound] = order_quantile(M,alpha)
%ORDER_QUANTILE Exchangeability quantile, without interpolation or clamping.
validateattributes(M,{'numeric'},{'vector','nonempty','real','finite','nonnegative'});
validateattributes(alpha,{'numeric'},{'scalar','real','finite','>',0,'<',1});
B = numel(M); k = ceil((B+1)*(1-alpha));
if k>B, error('loger:TooFewCalibration','Increase B: ceil((B+1)*(1-alpha)) must be <= B.'); end
ordered = sort(double(M(:))); q = ordered(k); bound = (B+1-k)/(B+1);
end
