function [m,ratios,L] = count_branch(edgeValues,cT,rbar)
%COUNT_BRANCH Zero gate, ridge ratios, and the smallest exact minimizer.
validateattributes(cT,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(rbar,{'numeric'},{'scalar','integer','positive'});
validateattributes(edgeValues,{'numeric'},{'vector','real','finite'});
edgeValues = double(edgeValues(:));
if numel(edgeValues)<rbar+1 || any(diff(edgeValues)>0)
    error('loger:EdgeOrder','Need rbar+1 edge values in descending order.');
end
L = loger.log_scores(edgeValues(1:rbar+1));
ratios = (L(2:end)+cT)./(L(1:end-1)+cT);
if L(1)<=cT, m=0; else, [~,m]=min(ratios); end
end
