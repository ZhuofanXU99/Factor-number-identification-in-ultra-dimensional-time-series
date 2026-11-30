function L = log_scores(edgeValues)
%LOG_SCORES Natural logarithm of max(1, edgeValues/2), without abs().
validateattributes(edgeValues,{'numeric'},{'real','finite'});
L = log1p(max(double(edgeValues)/2-1,0));
end
